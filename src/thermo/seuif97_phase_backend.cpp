#include "pts/thermo/seuif97_phase_backend.hpp"

#include <seuif97.h>

#include <algorithm>
#include <array>
#include <bit>
#include <cstdint>
#include <cmath>
#include <limits>
#include <stdexcept>
#include <string>
#include <utility>

namespace pts::thermo {
namespace {

constexpr double pascal_to_megapascal = 1.0e-6;
constexpr double joule_to_kilojoule = 1.0e-3;
constexpr double kilojoule_to_joule = 1000.0;
constexpr double kelvin_offset = 273.15;
constexpr double region_three_saturation_minimum_pressure_pa =
    16.5291642526e6;
// SEUIF97's p-h inversion can return the opposite p-T region near the
// saturation line, especially at condenser vacuum. The one-sided saturation
// tangent is formed with max(1e-4 * h_sat, 100 J/kg); use that same distance
// as the stable-side boundary band so its linear state reconnects to the
// native p-h state at the secant sample instead of switching at an unrelated
// fixed distance.

constexpr int output_temperature = 1;
constexpr int output_density = 2;
constexpr int output_enthalpy = 4;
constexpr int output_entropy = 5;
constexpr int output_cp = 8;
constexpr int output_region = 16;
constexpr int output_dynamic_viscosity = 24;
constexpr int output_thermal_conductivity = 26;
constexpr int output_surface_tension = 29;

// Numerical Jacobians and coupled equipment blocks repeatedly request the
// exact same p-h and saturation states within one solver thread.  SEUIF97
// property evaluation is deterministic, so a small thread-local exact cache
// removes that duplicate work without introducing shared mutable state or
// changing any interpolation/rounding behavior.  A bounded set-associative
// cache keeps memory and lookup cost fixed for real-time execution.
template <typename Key, typename Value, std::size_t SetCount,
          std::size_t Ways>
class ThreadLocalExactCache {
public:
    template <typename Equal>
    [[nodiscard]] const Value* find(
        const std::size_t set,
        const Key& key,
        Equal&& equal) const noexcept {
        const std::size_t begin = set * Ways;
        for (std::size_t way = 0U; way < Ways; ++way) {
            const Entry& entry = entries_[begin + way];
            if (entry.valid && equal(entry.key, key)) {
                return &entry.value;
            }
        }
        return nullptr;
    }

    void insert(const std::size_t set, Key key, Value value) noexcept {
        const std::size_t way = next_way_[set];
        entries_[set * Ways + way] = Entry{
            .valid = true,
            .key = std::move(key),
            .value = std::move(value),
        };
        next_way_[set] = (way + 1U) % Ways;
    }

private:
    struct Entry {
        bool valid{};
        Key key{};
        Value value{};
    };

    std::array<Entry, SetCount * Ways> entries_{};
    std::array<std::size_t, SetCount> next_way_{};
};

[[nodiscard]] std::uint64_t exact_double_bits(const double value) noexcept {
    return std::bit_cast<std::uint64_t>(value);
}

[[nodiscard]] std::uint64_t mix_cache_bits(std::uint64_t value) noexcept {
    value ^= value >> 30U;
    value *= 0xbf58476d1ce4e5b9ULL;
    value ^= value >> 27U;
    value *= 0x94d049bb133111ebULL;
    return value ^ (value >> 31U);
}

[[nodiscard]] std::size_t phase_cache_set(
    const PhaseStatePoint point) noexcept {
    const std::uint64_t phase_bits =
        static_cast<std::uint64_t>(point.phase) * 0x9e3779b97f4a7c15ULL;
    const std::uint64_t combined = phase_bits ^
        mix_cache_bits(exact_double_bits(point.pressure_pa)) ^
        std::rotl(
            mix_cache_bits(exact_double_bits(point.specific_enthalpy_j_kg)),
            23);
    return static_cast<std::size_t>(combined & 15U);
}

[[nodiscard]] bool same_phase_point(
    const PhaseStatePoint left,
    const PhaseStatePoint right) noexcept {
    return left.phase == right.phase &&
        exact_double_bits(left.pressure_pa) ==
            exact_double_bits(right.pressure_pa) &&
        exact_double_bits(left.specific_enthalpy_j_kg) ==
            exact_double_bits(right.specific_enthalpy_j_kg);
}

[[nodiscard]] std::size_t saturation_cache_set(
    const double pressure_pa) noexcept {
    return static_cast<std::size_t>(
        mix_cache_bits(exact_double_bits(pressure_pa)) & 7U);
}

using PhaseStateCache =
    ThreadLocalExactCache<PhaseStatePoint, PhaseState, 16U, 4U>;
using SaturationStateCache =
    ThreadLocalExactCache<double, SaturationState, 8U, 4U>;

thread_local PhaseStateCache phase_state_cache;
thread_local SaturationStateCache saturation_state_cache;

struct RawState {
    int region{};
    double temperature_k{};
    double density_kg_m3{};
    double dynamic_viscosity_pa_s{};
    double thermal_conductivity_w_m_k{};
    double specific_heat_cp_j_kg_k{};
};

void require_finite_positive(const double value, const char* const name) {
    if (!std::isfinite(value) || value <= 0.0) {
        throw std::runtime_error(std::string("SEUIF97 returned invalid ") + name);
    }
}

void validate_pressure(const double pressure_pa) {
    if (!std::isfinite(pressure_pa) ||
        pressure_pa < first_release_minimum_pressure_pa ||
        pressure_pa > first_release_maximum_pressure_pa) {
        throw std::out_of_range("pressure is outside the supported 0.001-22 MPa domain");
    }
}

RawState raw_ph(
    const Phase phase,
    const double pressure_pa,
    const double enthalpy_j_kg) {
    const double p = pressure_pa * pascal_to_megapascal;
    const double h = enthalpy_j_kg * joule_to_kilojoule;
    // SEUIF97 uses separate backward T(p,h) polynomials in Region 2b and 2c.
    // Their approximation errors are small in absolute terms, but the two
    // values are not sufficiently continuous at the subregion boundary for a
    // Newton Jacobian assembled from p-h states.  Correct the backward value
    // once against the forward p-T enthalpy relation.  One Newton correction
    // removes the boundary jump while adding only two p-T evaluations to the
    // fixed-cycle property path.
    double temperature_c = ph(p, h, output_temperature);
    const auto correction_at = [&](const double trial_temperature_c) {
        const double backward_enthalpy =
            pt(p, trial_temperature_c, output_enthalpy);
        const double backward_cp = pt(p, trial_temperature_c, output_cp);
        if (!std::isfinite(backward_enthalpy) ||
            !std::isfinite(backward_cp) ||
            backward_cp <= 0.0) {
            return std::numeric_limits<double>::quiet_NaN();
        }
        return (h - backward_enthalpy) / backward_cp;
    };
    double temperature_correction = correction_at(temperature_c);
    if (!std::isfinite(temperature_correction) ||
        std::abs(temperature_correction) > 5.0) {
        // At condenser vacuum the backward p-h polynomial can round a stable
        // state within a few hundred J/kg of saturation onto the opposite
        // side of Tsat. A forward p-T lookup at that rounded temperature then
        // selects the wrong phase and reports an apparent temperature
        // correction of hundreds of kelvin. Retry once from a point just
        // inside the caller-selected stable branch; the subsequent Newton
        // correction still solves the forward p-T enthalpy relation.
        constexpr double branch_temperature_guard_c = 1.0e-6;
        const double saturation_temperature_c =
            px(p, phase == Phase::liquid ? 0.0 : 1.0, output_temperature);
        temperature_c = saturation_temperature_c +
            (phase == Phase::liquid
                ? -branch_temperature_guard_c
                : branch_temperature_guard_c);
        temperature_correction = correction_at(temperature_c);
    }
    if (!std::isfinite(temperature_correction) ||
        std::abs(temperature_correction) > 5.0) {
        throw std::runtime_error(
            "SEUIF97 p-h backward temperature correction is invalid");
    }
    temperature_c += temperature_correction;
    const double region_value = pt(p, temperature_c, output_region);
    RawState result{
        .region = static_cast<int>(std::lround(region_value)),
        .temperature_k = temperature_c + kelvin_offset,
        .density_kg_m3 = pt(p, temperature_c, output_density),
        .dynamic_viscosity_pa_s = pt(p, temperature_c, output_dynamic_viscosity),
        .thermal_conductivity_w_m_k = pt(p, temperature_c, output_thermal_conductivity),
        .specific_heat_cp_j_kg_k =
            pt(p, temperature_c, output_cp) * kilojoule_to_joule,
    };
    if (!std::isfinite(region_value) || result.region < 1 || result.region > 5) {
        throw std::runtime_error("SEUIF97 could not resolve the p-h region");
    }
    require_finite_positive(result.temperature_k, "temperature");
    require_finite_positive(result.density_kg_m3, "density");
    require_finite_positive(result.dynamic_viscosity_pa_s, "dynamic viscosity");
    require_finite_positive(result.thermal_conductivity_w_m_k, "thermal conductivity");
    require_finite_positive(result.specific_heat_cp_j_kg_k, "specific heat");
    return result;
}

RawState raw_saturation(const double pressure_pa, const Phase phase) {
    const double p = pressure_pa * pascal_to_megapascal;
    const double quality = phase == Phase::liquid ? 0.0 : 1.0;
    RawState result{
        .region = pressure_pa >= region_three_saturation_minimum_pressure_pa
            ? 3
            : (phase == Phase::liquid ? 1 : 2),
        .temperature_k = px(p, quality, output_temperature) + kelvin_offset,
        .density_kg_m3 = px(p, quality, output_density),
        .dynamic_viscosity_pa_s = px(p, quality, output_dynamic_viscosity),
        .thermal_conductivity_w_m_k = px(p, quality, output_thermal_conductivity),
        .specific_heat_cp_j_kg_k = px(p, quality, output_cp) * kilojoule_to_joule,
    };
    require_finite_positive(result.temperature_k, "saturation temperature");
    require_finite_positive(result.density_kg_m3, "saturation density");
    require_finite_positive(result.dynamic_viscosity_pa_s, "saturation viscosity");
    require_finite_positive(result.thermal_conductivity_w_m_k, "saturation conductivity");
    require_finite_positive(result.specific_heat_cp_j_kg_k, "saturation heat capacity");
    return result;
}

double saturation_enthalpy(const double pressure_pa, const Phase phase) {
    const double quality = phase == Phase::liquid ? 0.0 : 1.0;
    const double value = px(
        pressure_pa * pascal_to_megapascal, quality, output_enthalpy) *
        kilojoule_to_joule;
    require_finite_positive(value, "saturation enthalpy");
    return value;
}

bool is_stable(const Phase phase, const double h, const double h_sat) {
    return phase == Phase::liquid ? h <= h_sat : h >= h_sat;
}

bool expected_region(const Phase phase, const int region) {
    // Above 16.529 MPa both dense-liquid and dense-vapor states are described
    // by IF97 Region 3.  The selected p-h branch and saturation enthalpy, not
    // the region number alone, distinguish the two phases in that range.
    return phase == Phase::liquid
        ? (region == 1 || region == 3)
        : (region == 2 || region == 3 || region == 5);
}

double raw_component(const RawState& state, const std::size_t component) {
    switch (component) {
    case 0:
        return state.temperature_k;
    case 1:
        return state.density_kg_m3;
    case 2:
        return state.dynamic_viscosity_pa_s;
    case 3:
        return state.thermal_conductivity_w_m_k;
    case 4:
        return state.specific_heat_cp_j_kg_k;
    default:
        throw std::logic_error("unknown raw property component");
    }
}

struct ExtendedValue {
    RawState state;
    std::array<double, 5> d_component_d_h{};
};

ExtendedValue metastable_value(
    const Phase phase,
    const double pressure_pa,
    const double enthalpy_j_kg) {
    const double h_sat = saturation_enthalpy(pressure_pa, phase);
    // A 1 J/kg secant is dominated by the p-h inversion tolerance in the
    // deep-vacuum range. A 100 J/kg minimum remains small relative to the
    // 50 kJ/kg extension band while producing a stable boundary tangent.
    const double derivative_step = std::max(1.0e-4 * std::abs(h_sat), 100.0);
    const double stable_h = phase == Phase::liquid
        ? h_sat - derivative_step
        : h_sat + derivative_step;
    const RawState boundary = raw_saturation(pressure_pa, phase);
    const RawState inside = raw_ph(phase, pressure_pa, stable_h);
    const double signed_step = stable_h - h_sat;

    ExtendedValue result{.state = boundary};
    for (std::size_t component = 0; component < result.d_component_d_h.size(); ++component) {
        const double slope =
            (raw_component(inside, component) - raw_component(boundary, component)) /
            signed_step;
        result.d_component_d_h[component] = slope;
    }
    const double delta_h = enthalpy_j_kg - h_sat;
    result.state.temperature_k += result.d_component_d_h[0] * delta_h;
    result.state.density_kg_m3 += result.d_component_d_h[1] * delta_h;
    result.state.dynamic_viscosity_pa_s += result.d_component_d_h[2] * delta_h;
    return result;
}

void validate_phase_temperature(const Phase phase, const double temperature_k) {
    const double maximum = phase == Phase::liquid
        ? water_critical_temperature_k
        : 1073.15;
    if (temperature_k < 273.15 || temperature_k > maximum) {
        throw std::out_of_range("phase temperature is outside the frozen validation domain");
    }
}

double steam_isentropic_enthalpy_drop(
    const double inlet_pressure_pa,
    const double inlet_enthalpy_j_kg,
    const double outlet_pressure_pa) {
    validate_pressure(inlet_pressure_pa);
    validate_pressure(outlet_pressure_pa);
    if (!std::isfinite(inlet_enthalpy_j_kg) ||
        inlet_enthalpy_j_kg <= 0.0 ||
        inlet_pressure_pa <= outlet_pressure_pa) {
        throw std::invalid_argument(
            "vapor expansion requires a positive-enthalpy pressure drop");
    }
    // Do not route the expansion through p-T. At the saturation boundary the
    // same pressure and temperature describe both saturated liquid and vapor,
    // and the underlying p-T dispatcher can select the liquid branch. The
    // turbine inlet is defined by p-h, so preserve that branch by obtaining the
    // inlet entropy directly from p-h and the isentropic outlet enthalpy from
    // p-s.
    const double inlet_entropy_kj_kg_k = ph(
        inlet_pressure_pa * pascal_to_megapascal,
        inlet_enthalpy_j_kg * joule_to_kilojoule,
        output_entropy);
    const double outlet_enthalpy_j_kg = ps(
        outlet_pressure_pa * pascal_to_megapascal,
        inlet_entropy_kj_kg_k,
        output_enthalpy) * kilojoule_to_joule;
    const double value = inlet_enthalpy_j_kg - outlet_enthalpy_j_kg;
    if (!std::isfinite(value) || value <= 0.0) {
        throw std::out_of_range(
            "SEUIF97 could not resolve the vapor isentropic expansion");
    }
    return value;
}

}  // namespace

std::string_view Seuif97PhaseBackend::id() const noexcept {
    return "seuif97_c_1_2_2_phase_ph";
}

SaturationState Seuif97PhaseBackend::evaluate_saturation(const double pressure_pa) const {
    validate_pressure(pressure_pa);
    const std::size_t cache_set = saturation_cache_set(pressure_pa);
    if (const SaturationState* cached = saturation_state_cache.find(
            cache_set, pressure_pa,
            [](const double left, const double right) noexcept {
                return exact_double_bits(left) == exact_double_bits(right);
            }); cached != nullptr) {
        return *cached;
    }
    const double p = pressure_pa * pascal_to_megapascal;
    const RawState liquid = raw_saturation(pressure_pa, Phase::liquid);
    const RawState vapor = raw_saturation(pressure_pa, Phase::vapor);
    const double surface_tension = px(p, 0.0, output_surface_tension);
    require_finite_positive(surface_tension, "surface tension");
    const double dp = std::max(1.0e-6 * pressure_pa, 10.0);
    const double lower_pressure = pressure_pa - dp;
    const double upper_pressure = pressure_pa + dp;
    const double lower_surface_tension =
        px(lower_pressure * pascal_to_megapascal, 0.0, output_surface_tension);
    const double upper_surface_tension =
        px(upper_pressure * pascal_to_megapascal, 0.0, output_surface_tension);
    SaturationState result{
        .pressure_pa = pressure_pa,
        .temperature_k = liquid.temperature_k,
        .liquid_enthalpy_j_kg = saturation_enthalpy(pressure_pa, Phase::liquid),
        .vapor_enthalpy_j_kg = saturation_enthalpy(pressure_pa, Phase::vapor),
        .liquid_density_kg_m3 = liquid.density_kg_m3,
        .vapor_density_kg_m3 = vapor.density_kg_m3,
        .surface_tension_n_m = surface_tension,
        .d_liquid_enthalpy_d_pressure =
            (saturation_enthalpy(upper_pressure, Phase::liquid) -
             saturation_enthalpy(lower_pressure, Phase::liquid)) /
            (2.0 * dp),
        .d_vapor_enthalpy_d_pressure =
            (saturation_enthalpy(upper_pressure, Phase::vapor) -
             saturation_enthalpy(lower_pressure, Phase::vapor)) /
            (2.0 * dp),
        .d_surface_tension_d_pressure =
            (upper_surface_tension - lower_surface_tension) / (2.0 * dp),
        .d_temperature_d_pressure =
            (px(upper_pressure * pascal_to_megapascal, 0.0, output_temperature) -
             px(lower_pressure * pascal_to_megapascal, 0.0, output_temperature)) /
            (2.0 * dp),
    };
    saturation_state_cache.insert(cache_set, pressure_pa, result);
    return result;
}

PhaseState Seuif97PhaseBackend::evaluate(const PhaseStatePoint point) const {
    validate_pressure(point.pressure_pa);
    if (!std::isfinite(point.specific_enthalpy_j_kg) ||
        point.specific_enthalpy_j_kg <= 0.0) {
        throw std::invalid_argument("phase enthalpy must be finite and positive");
    }
    const std::size_t cache_set = phase_cache_set(point);
    if (const PhaseState* cached = phase_state_cache.find(
            cache_set, point, same_phase_point); cached != nullptr) {
        return *cached;
    }

    const double h_sat = saturation_enthalpy(point.pressure_pa, point.phase);
    const bool stable = is_stable(point.phase, point.specific_enthalpy_j_kg, h_sat);
    const double branch_violation = point.phase == Phase::liquid
        ? point.specific_enthalpy_j_kg - h_sat
        : h_sat - point.specific_enthalpy_j_kg;
    const double saturation_boundary_width = std::max(
        seuif97_saturation_boundary_relative_tolerance *
            std::abs(h_sat),
        seuif97_saturation_boundary_tolerance_j_kg);
    const bool at_saturation_boundary =
        std::abs(point.specific_enthalpy_j_kg - h_sat) <=
        saturation_boundary_width;
    if (!stable && branch_violation > seuif97_metastable_band_j_kg) {
        throw std::out_of_range("p-h state is outside the selected phase branch");
    }

    RawState center;
    PhasePropertyStatus status = PhasePropertyStatus::ok;
    std::array<double, 5> metastable_h_derivatives{};
    // Keep stable states on the native SEUIF97 branch. Only the very narrow
    // saturation constraint neighborhood shares the boundary tangent with
    // metastable Newton trial states; extending that treatment across the
    // full 50 kJ/kg band changes ordinary network and phase-change trajectories.
    if (stable && !at_saturation_boundary) {
        center = raw_ph(
            point.phase,
            point.pressure_pa,
            point.specific_enthalpy_j_kg);
        if (!expected_region(point.phase, center.region)) {
            throw std::out_of_range("SEUIF97 region does not match the selected phase branch");
        }
    } else {
        const ExtendedValue extended =
            metastable_value(point.phase, point.pressure_pa, point.specific_enthalpy_j_kg);
        center = extended.state;
        metastable_h_derivatives = extended.d_component_d_h;
        status = stable ? PhasePropertyStatus::derivative_one_sided
                        : PhasePropertyStatus::metastable_linearized;
    }
    validate_phase_temperature(point.phase, center.temperature_k);

    const double dp = std::max(1.0e-6 * point.pressure_pa, 10.0);
    const double dh = std::max(1.0e-6 * std::abs(point.specific_enthalpy_j_kg), 1.0);
    std::array<double, 5> d_dp{};
    std::array<double, 5> d_dh{};

    if (!stable || at_saturation_boundary) {
        const ExtendedValue lower = metastable_value(
            point.phase, point.pressure_pa - dp, point.specific_enthalpy_j_kg);
        const ExtendedValue upper = metastable_value(
            point.phase, point.pressure_pa + dp, point.specific_enthalpy_j_kg);
        for (std::size_t component = 0; component < d_dp.size(); ++component) {
            d_dp[component] =
                (raw_component(upper.state, component) -
                 raw_component(lower.state, component)) /
                (2.0 * dp);
            d_dh[component] = metastable_h_derivatives[component];
        }
    } else {
        const auto same_branch = [&](const double p, const double h) {
            const double local_h_sat = saturation_enthalpy(p, point.phase);
            if (!is_stable(point.phase, h, local_h_sat)) {
                return false;
            }
            const double local_boundary_width = std::max(
                seuif97_saturation_boundary_relative_tolerance *
                    std::abs(local_h_sat),
                seuif97_saturation_boundary_tolerance_j_kg);
            if (std::abs(h - local_h_sat) <= local_boundary_width) {
                return false;
            }
            return expected_region(point.phase, raw_ph(point.phase, p, h).region);
        };
        const bool central_p =
            same_branch(point.pressure_pa - dp, point.specific_enthalpy_j_kg) &&
            same_branch(point.pressure_pa + dp, point.specific_enthalpy_j_kg);
        const bool central_h =
            same_branch(point.pressure_pa, point.specific_enthalpy_j_kg - dh) &&
            same_branch(point.pressure_pa, point.specific_enthalpy_j_kg + dh);
        if (!central_p || !central_h) {
            status = PhasePropertyStatus::derivative_one_sided;
        }

        const double p0 = central_p ? point.pressure_pa - dp : point.pressure_pa;
        const double p1 = central_p ? point.pressure_pa + dp
                                    : point.pressure_pa +
                (same_branch(point.pressure_pa + dp, point.specific_enthalpy_j_kg) ? dp : -dp);
        const RawState p_lower = central_p
            ? raw_ph(point.phase, p0, point.specific_enthalpy_j_kg)
            : center;
        const RawState p_upper =
            raw_ph(point.phase, p1, point.specific_enthalpy_j_kg);

        const double h0 = central_h ? point.specific_enthalpy_j_kg - dh
                                    : point.specific_enthalpy_j_kg;
        const double h1 = central_h ? point.specific_enthalpy_j_kg + dh
                                    : point.specific_enthalpy_j_kg +
                (same_branch(point.pressure_pa, point.specific_enthalpy_j_kg + dh) ? dh : -dh);
        const RawState h_lower = central_h
            ? raw_ph(point.phase, point.pressure_pa, h0)
            : center;
        const RawState h_upper =
            raw_ph(point.phase, point.pressure_pa, h1);

        for (std::size_t component = 0; component < d_dp.size(); ++component) {
            d_dp[component] =
                (raw_component(p_upper, component) - raw_component(p_lower, component)) /
                (p1 - p0);
            d_dh[component] =
                (raw_component(h_upper, component) - raw_component(h_lower, component)) /
                (h1 - h0);
        }
    }

    const double rho = center.density_kg_m3;
    const double p = point.pressure_pa;
    const double h = point.specific_enthalpy_j_kg;
    const double e = h - p / rho;
    PhaseState result{
        .status = status,
        .region = center.region,
        .temperature_k = center.temperature_k,
        .density_kg_m3 = rho,
        .specific_internal_energy_j_kg = e,
        .dynamic_viscosity_pa_s = center.dynamic_viscosity_pa_s,
        .thermal_conductivity_w_m_k = center.thermal_conductivity_w_m_k,
        .specific_heat_cp_j_kg_k = center.specific_heat_cp_j_kg_k,
        .d_density_d_pressure = d_dp[1],
        .d_density_d_enthalpy = d_dh[1],
        .d_internal_energy_d_pressure = -1.0 / rho + p * d_dp[1] / (rho * rho),
        .d_internal_energy_d_enthalpy = 1.0 + p * d_dh[1] / (rho * rho),
        .d_temperature_d_pressure = d_dp[0],
        .d_temperature_d_enthalpy = d_dh[0],
        .d_viscosity_d_pressure = d_dp[2],
        .d_viscosity_d_enthalpy = d_dh[2],
        .d_conductivity_d_pressure = d_dp[3],
        .d_conductivity_d_enthalpy = d_dh[3],
        .d_specific_heat_cp_d_pressure = d_dp[4],
        .d_specific_heat_cp_d_enthalpy = d_dh[4],
    };
    phase_state_cache.insert(cache_set, point, result);
    return result;
}

VaporIsentropicExpansion
Seuif97PhaseBackend::evaluate_vapor_isentropic_expansion(
    const double inlet_pressure_pa,
    const double inlet_enthalpy_j_kg,
    const double outlet_pressure_pa) const {
    static_cast<void>(evaluate({
        Phase::vapor, inlet_pressure_pa, inlet_enthalpy_j_kg}));
    return evaluate_steam_isentropic_expansion(
        inlet_pressure_pa, inlet_enthalpy_j_kg, outlet_pressure_pa);
}

VaporIsentropicExpansion
Seuif97PhaseBackend::evaluate_steam_isentropic_expansion(
    const double inlet_pressure_pa,
    const double inlet_enthalpy_j_kg,
    const double outlet_pressure_pa) const {
    const double center = steam_isentropic_enthalpy_drop(
        inlet_pressure_pa, inlet_enthalpy_j_kg, outlet_pressure_pa);
    const double pressure_gap = inlet_pressure_pa - outlet_pressure_pa;
    const double inlet_dp = std::min(
        std::max(1.0e-6 * inlet_pressure_pa, 10.0),
        0.2 * pressure_gap);
    const double outlet_dp = std::min(
        std::max(1.0e-6 * outlet_pressure_pa, 10.0),
        0.2 * pressure_gap);
    const double dh = std::max(
        1.0e-5 * std::abs(inlet_enthalpy_j_kg), 100.0);
    const auto drop = [&](const double inlet_p,
                          const double inlet_h,
                          const double outlet_p) {
        return steam_isentropic_enthalpy_drop(
            inlet_p, inlet_h, outlet_p);
    };
    return {
        .enthalpy_drop_j_kg = center,
        .d_enthalpy_drop_d_inlet_pressure =
            (drop(inlet_pressure_pa + inlet_dp, inlet_enthalpy_j_kg,
                  outlet_pressure_pa) -
             drop(inlet_pressure_pa - inlet_dp, inlet_enthalpy_j_kg,
                  outlet_pressure_pa)) /
            (2.0 * inlet_dp),
        .d_enthalpy_drop_d_inlet_enthalpy =
            (drop(inlet_pressure_pa, inlet_enthalpy_j_kg + dh,
                  outlet_pressure_pa) -
             drop(inlet_pressure_pa, inlet_enthalpy_j_kg - dh,
                  outlet_pressure_pa)) /
            (2.0 * dh),
        .d_enthalpy_drop_d_outlet_pressure =
            (drop(inlet_pressure_pa, inlet_enthalpy_j_kg,
                  outlet_pressure_pa + outlet_dp) -
             drop(inlet_pressure_pa, inlet_enthalpy_j_kg,
                  outlet_pressure_pa - outlet_dp)) /
            (2.0 * outlet_dp),
    };
}

}  // namespace pts::thermo
