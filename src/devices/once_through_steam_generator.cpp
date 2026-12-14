#include "pts/devices/once_through_steam_generator.hpp"

#include "pts/physics/homogeneous_flow.hpp"
#include "pts/thermo/phase_property_access.hpp"

#include <algorithm>
#include <array>
#include <cmath>
#include <limits>
#include <numeric>
#include <optional>
#include <stdexcept>
#include <string>
#include <utility>

namespace pts::devices {
namespace {

constexpr double gravity_m_s2 = 9.80665;

constexpr std::size_t primary_inlet_pressure = 0U;
constexpr std::size_t primary_inlet_enthalpy = 1U;
constexpr std::size_t primary_outlet_pressure = 2U;
constexpr std::size_t feedwater_inlet_pressure = 3U;
constexpr std::size_t feedwater_inlet_enthalpy = 4U;
constexpr std::size_t steam_outlet_pressure = 5U;

std::size_t primary_flow_offset() { return 0U; }
std::size_t secondary_flow_offset(const std::size_t face) {
    return 1U + face;
}
std::size_t secondary_pressure_offset(
    const std::size_t segments, const std::size_t segment) {
    return segments + 2U + segment;
}
std::size_t secondary_enthalpy_offset(
    const std::size_t segments, const std::size_t segment) {
    return 2U * segments + 2U + segment;
}
std::size_t primary_enthalpy_offset(
    const std::size_t segments, const std::size_t segment) {
    return 3U * segments + 2U + segment;
}
std::size_t wall_temperature_offset(
    const std::size_t segments, const std::size_t segment) {
    return 4U * segments + 2U + segment;
}

std::size_t device_value(
    const OnceThroughSteamGeneratorParameters& p, const std::size_t offset) {
    return p.first_device_value + offset;
}
std::size_t coordinate_from_offset(const std::size_t offset) {
    return once_through_steam_generator_external_coordinate_count + offset;
}
std::size_t primary_flow_coordinate() {
    return coordinate_from_offset(primary_flow_offset());
}
std::size_t secondary_flow_coordinate(const std::size_t face) {
    return coordinate_from_offset(secondary_flow_offset(face));
}
std::size_t secondary_pressure_coordinate(
    const std::size_t segments, const std::size_t segment) {
    return coordinate_from_offset(secondary_pressure_offset(segments, segment));
}
std::size_t secondary_enthalpy_coordinate(
    const std::size_t segments, const std::size_t segment) {
    return coordinate_from_offset(secondary_enthalpy_offset(segments, segment));
}
std::size_t primary_enthalpy_coordinate(
    const std::size_t segments, const std::size_t segment) {
    return coordinate_from_offset(primary_enthalpy_offset(segments, segment));
}
std::size_t wall_temperature_coordinate(
    const std::size_t segments, const std::size_t segment) {
    return coordinate_from_offset(wall_temperature_offset(segments, segment));
}

std::size_t face_momentum_row(const std::size_t face) { return 1U + face; }
std::size_t secondary_mass_row(
    const std::size_t segments, const std::size_t segment) {
    return segments + 2U + segment;
}
std::size_t secondary_energy_row(
    const std::size_t segments, const std::size_t segment) {
    return 2U * segments + 2U + segment;
}
std::size_t primary_energy_row(
    const std::size_t segments, const std::size_t segment) {
    return 3U * segments + 2U + segment;
}
std::size_t wall_energy_row(
    const std::size_t segments, const std::size_t segment) {
    return 4U * segments + 2U + segment;
}

bool same_endpoint(
    const TwoPhaseFluidEndpoint& left,
    const TwoPhaseFluidEndpoint& right) {
    return left.component_id == right.component_id && left.port_id == right.port_id;
}

void validate_endpoint(
    const TwoPhaseFluidEndpoint& endpoint,
    const solver::FluidPhaseCapability required,
    const char* const name) {
    if (endpoint.component_id.empty() ||
        endpoint.fluid_medium != solver::FluidMedium::water_steam ||
        !solver::fluid_phase_is_supported(
            endpoint.fluid_phase_capability, required) ||
        !std::isfinite(endpoint.elevation_m)) {
        throw std::invalid_argument(
            std::string("once-through steam-generator ") + name +
            " endpoint is not water/steam phase-compatible");
    }
}

void validate_parameters(
    const OnceThroughSteamGeneratorParameters& p,
    const bool prepare_phase_reference = true) {
    validate_endpoint(
        p.primary_in, solver::FluidPhaseCapability::liquid, "primary-inlet");
    validate_endpoint(
        p.primary_out, solver::FluidPhaseCapability::liquid, "primary-outlet");
    validate_endpoint(
        p.feedwater_in, solver::FluidPhaseCapability::liquid, "feedwater-inlet");
    validate_endpoint(
        p.steam_out, solver::FluidPhaseCapability::liquid_vapor, "steam-outlet");
    const std::array<const TwoPhaseFluidEndpoint*, 4U> endpoints{
        &p.primary_in, &p.primary_out, &p.feedwater_in, &p.steam_out};
    for (std::size_t left = 0U; left < endpoints.size(); ++left) {
        for (std::size_t right = left + 1U; right < endpoints.size(); ++right) {
            if (same_endpoint(*endpoints[left], *endpoints[right])) {
                throw std::invalid_argument(
                    "once-through steam-generator endpoints must be distinct");
            }
        }
    }
    const auto positive_finite = [](const double value) {
        return std::isfinite(value) && value > 0.0;
    };
    if (p.segment_count == 0U ||
        p.segment_count > maximum_once_through_steam_generator_segments ||
        !positive_finite(p.primary_side_conductance_w_k) ||
        !positive_finite(p.secondary_side_conductance_w_k) ||
        !positive_finite(p.tube_wall_heat_capacity_j_k) ||
        !positive_finite(p.secondary_heated_volume_m3) ||
        !positive_finite(p.secondary_flow_length_m) ||
        !positive_finite(p.secondary_hydraulic_diameter_m) ||
        !positive_finite(p.secondary_flow_area_m2) ||
        !std::isfinite(p.secondary_absolute_roughness_m) ||
        p.secondary_absolute_roughness_m < 0.0 ||
        !std::isfinite(p.secondary_local_loss_coefficient) ||
        p.secondary_local_loss_coefficient < 0.0 ||
        !positive_finite(p.secondary_flow_inertia_pa_s2_kg) ||
        !positive_finite(p.design_primary_mass_flow_kg_s) ||
        !positive_finite(p.design_secondary_mass_flow_kg_s) ||
        !positive_finite(p.design_primary_pressure_drop_pa) ||
        !positive_finite(p.maximum_primary_mass_flow_kg_s) ||
        !positive_finite(p.maximum_secondary_mass_flow_kg_s) ||
        p.maximum_primary_mass_flow_kg_s < p.design_primary_mass_flow_kg_s ||
        p.maximum_secondary_mass_flow_kg_s < p.design_secondary_mass_flow_kg_s ||
        !std::isfinite(p.minimum_external_liquid_mass_fraction) ||
        p.minimum_external_liquid_mass_fraction < 0.9 ||
        p.minimum_external_liquid_mass_fraction > 1.0 ||
        !positive_finite(p.minimum_secondary_pressure_pa) ||
        !positive_finite(p.maximum_secondary_pressure_pa) ||
        p.minimum_secondary_pressure_pa >= p.maximum_secondary_pressure_pa ||
        p.minimum_secondary_pressure_pa < thermo::first_release_minimum_pressure_pa ||
        p.maximum_secondary_pressure_pa > thermo::first_release_maximum_pressure_pa ||
        !positive_finite(p.minimum_secondary_enthalpy_j_kg) ||
        !positive_finite(p.maximum_secondary_enthalpy_j_kg) ||
        p.minimum_secondary_enthalpy_j_kg >=
            p.maximum_secondary_enthalpy_j_kg ||
        !std::isfinite(p.minimum_wall_temperature_k) ||
        !std::isfinite(p.maximum_wall_temperature_k) ||
        !std::isfinite(p.nominal_wall_temperature_k) ||
        p.minimum_wall_temperature_k >= p.maximum_wall_temperature_k ||
        p.nominal_wall_temperature_k < p.minimum_wall_temperature_k ||
        p.nominal_wall_temperature_k > p.maximum_wall_temperature_k) {
        throw std::invalid_argument(
            "once-through steam-generator parameters are outside their domain");
    }
    if (p.heat_transfer_geometry.has_value()) {
        validate_two_side_heat_transfer_geometry(
            *p.heat_transfer_geometry,
            p.primary_side_conductance_w_k,
            p.secondary_side_conductance_w_k);
    }
    if (p.secondary_boiling_correlation.has_value()) {
        const auto properties = p.primary_in.phase_property_backend != nullptr
            ? p.primary_in.phase_property_backend
            : thermo::default_water_steam_phase_property_backend();
        if (prepare_phase_reference) {
            physics::validate_phase_change_heat_transfer_parameters(
                *p.secondary_boiling_correlation, *properties);
        }
        if (p.secondary_boiling_correlation->model != physics::
                PhaseChangeHeatTransferModel::rohsenow_nucleate_boiling) {
            throw std::invalid_argument(
                "once-through steam-generator secondary side requires a "
                "nucleate-boiling correlation");
        }
    }
}

std::array<std::size_t, 4U> endpoint_rows(
    const TwoPhaseFluidEndpoint& endpoint,
    const solver::DofLayout& layout) {
    std::array<std::size_t, 4U> rows{};
    for (std::size_t index = 0U; index < rows.size(); ++index) {
        rows[index] = endpoint.kind == TwoPhaseFluidEndpointKind::network_node
            ? layout.node_row(
                  endpoint.node_index, static_cast<solver::NodeEquation>(index))
            : layout.device_row(endpoint.device_equation_indices[index]);
    }
    return rows;
}

std::size_t endpoint_pressure_column(
    const TwoPhaseFluidEndpoint& endpoint,
    const solver::DofLayout& layout) {
    return endpoint.kind == TwoPhaseFluidEndpointKind::network_node
        ? layout.node_dof(endpoint.node_index, solver::NodeVariable::pressure)
        : layout.device_dof(endpoint.device_value_indices[0]);
}

std::size_t endpoint_liquid_enthalpy_column(
    const TwoPhaseFluidEndpoint& endpoint,
    const solver::DofLayout& layout) {
    return endpoint.kind == TwoPhaseFluidEndpointKind::network_node
        ? layout.node_dof(
              endpoint.node_index, solver::NodeVariable::liquid_enthalpy)
        : layout.device_dof(endpoint.device_value_indices[3]);
}

double liquid_mass_fraction(
    const core::NodeState& state,
    const thermo::PhasePropertyBackend& properties) {
    const double vapor_density = properties.evaluate({
        thermo::Phase::vapor, state.pressure_pa,
        state.vapor_enthalpy_j_kg}).density_kg_m3;
    const double liquid_density = properties.evaluate({
        thermo::Phase::liquid, state.pressure_pa,
        state.liquid_enthalpy_j_kg}).density_kg_m3;
    const double vapor_mass = state.void_fraction * vapor_density;
    const double liquid_mass = (1.0 - state.void_fraction) * liquid_density;
    return liquid_mass / (vapor_mass + liquid_mass);
}

struct EquilibriumCellState {
    double pressure_pa{};
    double enthalpy_j_kg{};
    double temperature_k{};
    double density_kg_m3{};
    double dynamic_viscosity_pa_s{};
    double mass_kg{};
    double internal_energy_j{};
    double vapor_mass_fraction{};
    double void_fraction{};
    double vapor_enthalpy_j_kg{};
    double liquid_enthalpy_j_kg{};
    double d_temperature_d_pressure{};
    double d_temperature_d_enthalpy{};
    double d_density_d_pressure{};
    double d_density_d_enthalpy{};
    double d_viscosity_d_pressure{};
    double d_viscosity_d_enthalpy{};
    double d_mass_d_pressure{};
    double d_mass_d_enthalpy{};
    double d_energy_d_pressure{};
    double d_energy_d_enthalpy{};
    double d_quality_d_pressure{};
    double d_quality_d_enthalpy{};
    double d_void_fraction_d_pressure{};
    double d_void_fraction_d_enthalpy{};
    double d_vapor_enthalpy_d_pressure{};
    double d_vapor_enthalpy_d_enthalpy{};
    double d_liquid_enthalpy_d_pressure{};
    double d_liquid_enthalpy_d_enthalpy{};
};

EquilibriumCellState evaluate_equilibrium_cell(
    const thermo::PhasePropertyBackend& properties,
    const double pressure_pa,
    const double enthalpy_j_kg,
    const double volume_m3) {
    if (!std::isfinite(pressure_pa) || !std::isfinite(enthalpy_j_kg) ||
        !std::isfinite(volume_m3) || volume_m3 < 0.0) {
        throw std::invalid_argument(
            "once-through steam-generator cell state is invalid");
    }
    const thermo::SaturationState saturation =
        properties.evaluate_saturation(pressure_pa);
    EquilibriumCellState value{
        .pressure_pa = pressure_pa,
        .enthalpy_j_kg = enthalpy_j_kg,
    };
    if (enthalpy_j_kg <= saturation.liquid_enthalpy_j_kg) {
        const thermo::PhaseState liquid = properties.evaluate({
            thermo::Phase::liquid, pressure_pa, enthalpy_j_kg});
        value.temperature_k = liquid.temperature_k;
        value.density_kg_m3 = liquid.density_kg_m3;
        value.dynamic_viscosity_pa_s = liquid.dynamic_viscosity_pa_s;
        value.vapor_mass_fraction = 0.0;
        value.void_fraction = 0.0;
        value.vapor_enthalpy_j_kg = saturation.vapor_enthalpy_j_kg;
        value.liquid_enthalpy_j_kg = enthalpy_j_kg;
        value.d_temperature_d_pressure = liquid.d_temperature_d_pressure;
        value.d_temperature_d_enthalpy = liquid.d_temperature_d_enthalpy;
        value.d_density_d_pressure = liquid.d_density_d_pressure;
        value.d_density_d_enthalpy = liquid.d_density_d_enthalpy;
        value.d_viscosity_d_pressure = liquid.d_viscosity_d_pressure;
        value.d_viscosity_d_enthalpy = liquid.d_viscosity_d_enthalpy;
        value.d_vapor_enthalpy_d_pressure =
            saturation.d_vapor_enthalpy_d_pressure;
        value.d_liquid_enthalpy_d_enthalpy = 1.0;
    } else if (enthalpy_j_kg >= saturation.vapor_enthalpy_j_kg) {
        const thermo::PhaseState vapor = properties.evaluate({
            thermo::Phase::vapor, pressure_pa, enthalpy_j_kg});
        value.temperature_k = vapor.temperature_k;
        value.density_kg_m3 = vapor.density_kg_m3;
        value.dynamic_viscosity_pa_s = vapor.dynamic_viscosity_pa_s;
        value.vapor_mass_fraction = 1.0;
        value.void_fraction = 1.0;
        value.vapor_enthalpy_j_kg = enthalpy_j_kg;
        value.liquid_enthalpy_j_kg = saturation.liquid_enthalpy_j_kg;
        value.d_temperature_d_pressure = vapor.d_temperature_d_pressure;
        value.d_temperature_d_enthalpy = vapor.d_temperature_d_enthalpy;
        value.d_density_d_pressure = vapor.d_density_d_pressure;
        value.d_density_d_enthalpy = vapor.d_density_d_enthalpy;
        value.d_viscosity_d_pressure = vapor.d_viscosity_d_pressure;
        value.d_viscosity_d_enthalpy = vapor.d_viscosity_d_enthalpy;
        value.d_vapor_enthalpy_d_enthalpy = 1.0;
        value.d_liquid_enthalpy_d_pressure =
            saturation.d_liquid_enthalpy_d_pressure;
    } else {
        const double latent_heat = saturation.vapor_enthalpy_j_kg -
            saturation.liquid_enthalpy_j_kg;
        const double quality =
            (enthalpy_j_kg - saturation.liquid_enthalpy_j_kg) / latent_heat;
        const double d_latent_heat_d_pressure =
            saturation.d_vapor_enthalpy_d_pressure -
            saturation.d_liquid_enthalpy_d_pressure;
        const double d_quality_d_pressure =
            (-saturation.d_liquid_enthalpy_d_pressure * latent_heat -
             (enthalpy_j_kg - saturation.liquid_enthalpy_j_kg) *
                 d_latent_heat_d_pressure) /
            (latent_heat * latent_heat);
        const double d_quality_d_enthalpy = 1.0 / latent_heat;

        const double pressure_step = std::max(10.0, pressure_pa * 1.0e-6);
        const double lower_pressure = std::max(
            thermo::first_release_minimum_pressure_pa,
            pressure_pa - pressure_step);
        const double upper_pressure = std::min(
            thermo::first_release_maximum_pressure_pa,
            pressure_pa + pressure_step);
        const thermo::SaturationState lower =
            properties.evaluate_saturation(lower_pressure);
        const thermo::SaturationState upper =
            properties.evaluate_saturation(upper_pressure);
        const double inverse_pressure_span =
            1.0 / (upper_pressure - lower_pressure);
        const double d_temperature_d_pressure =
            (upper.temperature_k - lower.temperature_k) *
            inverse_pressure_span;
        const double d_liquid_density_d_pressure =
            (upper.liquid_density_kg_m3 - lower.liquid_density_kg_m3) *
            inverse_pressure_span;
        const double d_vapor_density_d_pressure =
            (upper.vapor_density_kg_m3 - lower.vapor_density_kg_m3) *
            inverse_pressure_span;
        const thermo::PhaseState saturated_liquid = properties.evaluate({
            thermo::Phase::liquid, pressure_pa,
            saturation.liquid_enthalpy_j_kg});
        const thermo::PhaseState saturated_vapor = properties.evaluate({
            thermo::Phase::vapor, pressure_pa,
            saturation.vapor_enthalpy_j_kg});
        const double d_liquid_viscosity_d_pressure =
            saturated_liquid.d_viscosity_d_pressure +
            saturated_liquid.d_viscosity_d_enthalpy *
                saturation.d_liquid_enthalpy_d_pressure;
        const double d_vapor_viscosity_d_pressure =
            saturated_vapor.d_viscosity_d_pressure +
            saturated_vapor.d_viscosity_d_enthalpy *
                saturation.d_vapor_enthalpy_d_pressure;

        const double liquid_specific_volume =
            1.0 / saturation.liquid_density_kg_m3;
        const double vapor_specific_volume =
            1.0 / saturation.vapor_density_kg_m3;
        const double specific_volume =
            (1.0 - quality) * liquid_specific_volume +
            quality * vapor_specific_volume;
        const double d_liquid_specific_volume_d_pressure =
            -d_liquid_density_d_pressure /
            (saturation.liquid_density_kg_m3 *
             saturation.liquid_density_kg_m3);
        const double d_vapor_specific_volume_d_pressure =
            -d_vapor_density_d_pressure /
            (saturation.vapor_density_kg_m3 *
             saturation.vapor_density_kg_m3);
        const double d_specific_volume_d_pressure =
            (1.0 - quality) * d_liquid_specific_volume_d_pressure +
            quality * d_vapor_specific_volume_d_pressure +
            d_quality_d_pressure *
                (vapor_specific_volume - liquid_specific_volume);
        const double d_specific_volume_d_enthalpy =
            d_quality_d_enthalpy *
            (vapor_specific_volume - liquid_specific_volume);
        const double density = 1.0 / specific_volume;

        const double log_liquid_viscosity =
            std::log(saturated_liquid.dynamic_viscosity_pa_s);
        const double log_vapor_viscosity =
            std::log(saturated_vapor.dynamic_viscosity_pa_s);
        const double log_viscosity =
            (1.0 - quality) * log_liquid_viscosity +
            quality * log_vapor_viscosity;
        const double viscosity = std::exp(log_viscosity);
        const double d_log_viscosity_d_pressure =
            (1.0 - quality) * d_liquid_viscosity_d_pressure /
                saturated_liquid.dynamic_viscosity_pa_s +
            quality * d_vapor_viscosity_d_pressure /
                saturated_vapor.dynamic_viscosity_pa_s +
            d_quality_d_pressure *
                (log_vapor_viscosity - log_liquid_viscosity);
        const double d_log_viscosity_d_enthalpy =
            d_quality_d_enthalpy *
            (log_vapor_viscosity - log_liquid_viscosity);

        const double vapor_volume_per_mass = quality * vapor_specific_volume;
        const double void_fraction = vapor_volume_per_mass / specific_volume;
        const double d_vapor_volume_per_mass_d_pressure =
            d_quality_d_pressure * vapor_specific_volume +
            quality * d_vapor_specific_volume_d_pressure;
        const double d_vapor_volume_per_mass_d_enthalpy =
            d_quality_d_enthalpy * vapor_specific_volume;

        value.temperature_k = saturation.temperature_k;
        value.density_kg_m3 = density;
        value.dynamic_viscosity_pa_s = viscosity;
        value.vapor_mass_fraction = quality;
        value.void_fraction = void_fraction;
        value.vapor_enthalpy_j_kg = saturation.vapor_enthalpy_j_kg;
        value.liquid_enthalpy_j_kg = saturation.liquid_enthalpy_j_kg;
        value.d_temperature_d_pressure = d_temperature_d_pressure;
        value.d_density_d_pressure =
            -density * density * d_specific_volume_d_pressure;
        value.d_density_d_enthalpy =
            -density * density * d_specific_volume_d_enthalpy;
        value.d_viscosity_d_pressure =
            viscosity * d_log_viscosity_d_pressure;
        value.d_viscosity_d_enthalpy =
            viscosity * d_log_viscosity_d_enthalpy;
        value.d_quality_d_pressure = d_quality_d_pressure;
        value.d_quality_d_enthalpy = d_quality_d_enthalpy;
        value.d_void_fraction_d_pressure =
            (d_vapor_volume_per_mass_d_pressure * specific_volume -
             vapor_volume_per_mass * d_specific_volume_d_pressure) /
            (specific_volume * specific_volume);
        value.d_void_fraction_d_enthalpy =
            (d_vapor_volume_per_mass_d_enthalpy * specific_volume -
             vapor_volume_per_mass * d_specific_volume_d_enthalpy) /
            (specific_volume * specific_volume);
        value.d_vapor_enthalpy_d_pressure =
            saturation.d_vapor_enthalpy_d_pressure;
        value.d_liquid_enthalpy_d_pressure =
            saturation.d_liquid_enthalpy_d_pressure;
    }
    value.mass_kg = value.density_kg_m3 * volume_m3;
    value.internal_energy_j =
        value.mass_kg * enthalpy_j_kg - pressure_pa * volume_m3;
    value.d_mass_d_pressure = value.d_density_d_pressure * volume_m3;
    value.d_mass_d_enthalpy = value.d_density_d_enthalpy * volume_m3;
    value.d_energy_d_pressure =
        enthalpy_j_kg * value.d_mass_d_pressure - volume_m3;
    value.d_energy_d_enthalpy =
        value.mass_kg + enthalpy_j_kg * value.d_mass_d_enthalpy;
    return value;
}

void add_jacobian(
    OnceThroughSteamGeneratorEvaluation& value,
    const std::size_t row,
    const std::size_t column,
    const double derivative) {
    value.jacobian[
        row * maximum_once_through_steam_generator_coordinates + column] +=
        derivative;
}

void add_phase_heat_breakdown(
    OnceThroughSteamGeneratorEvaluation& value,
    const thermo::SaturationState& saturation,
    const double inlet_enthalpy,
    const double outlet_enthalpy,
    const double heat_w) {
    const double span = outlet_enthalpy - inlet_enthalpy;
    if (!(heat_w > 0.0) || !(span > 0.0)) {
        const double average = 0.5 * (inlet_enthalpy + outlet_enthalpy);
        if (average <= saturation.liquid_enthalpy_j_kg) {
            value.feedwater_preheat_heat_w += heat_w;
        } else if (average >= saturation.vapor_enthalpy_j_kg) {
            value.superheater_heat_w += heat_w;
        } else {
            value.evaporation_heat_w += heat_w;
        }
        return;
    }
    const auto overlap = [&](const double lower, const double upper) {
        return std::max(
            0.0, std::min(outlet_enthalpy, upper) -
                std::max(inlet_enthalpy, lower));
    };
    const double feedwater_preheat_span = overlap(
        -std::numeric_limits<double>::infinity(),
        saturation.liquid_enthalpy_j_kg);
    const double evaporation_span = overlap(
        saturation.liquid_enthalpy_j_kg,
        saturation.vapor_enthalpy_j_kg);
    const double superheater_span = overlap(
        saturation.vapor_enthalpy_j_kg,
        std::numeric_limits<double>::infinity());
    value.feedwater_preheat_heat_w +=
        heat_w * feedwater_preheat_span / span;
    value.evaporation_heat_w += heat_w * evaporation_span / span;
    value.superheater_heat_w += heat_w * superheater_span / span;
}

class CompiledOnceThroughSteamGeneratorBlock final
    : public solver::CompiledEquationBlock {
public:
    CompiledOnceThroughSteamGeneratorBlock(
        OnceThroughSteamGeneratorParameters parameters,
        solver::EquationBlockDescriptor descriptor,
        const solver::EquationBlockLocation location,
        const solver::CscPattern& pattern)
        : parameters_(std::move(parameters)),
          descriptor_(std::move(descriptor)),
          location_(location),
          properties_(parameters_.primary_in.phase_property_backend) {
        if (properties_ == nullptr) {
            properties_ = thermo::default_water_steam_phase_property_backend();
        }
        if (parameters_.secondary_boiling_correlation.has_value()) {
            secondary_boiling_reference_ =
                physics::prepare_phase_change_heat_transfer_reference(
                    *parameters_.secondary_boiling_correlation,
                    *properties_);
        }
        if (parameters_.first_device_value != location_.device_value_begin) {
            throw std::logic_error(
                "once-through steam-generator coordinates are misaligned");
        }
        equation_count_ = descriptor_.equation_count;
        coordinate_count_ =
            once_through_steam_generator_external_coordinate_count +
            descriptor_.variables.size();
        const solver::DofLayout& layout = pattern.layout();
        columns_[primary_inlet_pressure] =
            endpoint_pressure_column(parameters_.primary_in, layout);
        columns_[primary_inlet_enthalpy] =
            endpoint_liquid_enthalpy_column(parameters_.primary_in, layout);
        columns_[primary_outlet_pressure] =
            endpoint_pressure_column(parameters_.primary_out, layout);
        columns_[feedwater_inlet_pressure] =
            endpoint_pressure_column(parameters_.feedwater_in, layout);
        columns_[feedwater_inlet_enthalpy] =
            endpoint_liquid_enthalpy_column(parameters_.feedwater_in, layout);
        columns_[steam_outlet_pressure] =
            endpoint_pressure_column(parameters_.steam_out, layout);
        for (std::size_t coordinate =
                 once_through_steam_generator_external_coordinate_count;
             coordinate < coordinate_count_; ++coordinate) {
            columns_[coordinate] = location_.global_variable_begin +
                coordinate -
                once_through_steam_generator_external_coordinate_count;
        }
        for (std::size_t row = 0U; row < equation_count_; ++row) {
            for (std::size_t column = 0U; column < coordinate_count_; ++column) {
                local_slots_[
                    row * maximum_once_through_steam_generator_coordinates +
                    column] = required_slot(
                        pattern, location_.global_equation_begin + row,
                        columns_[column]);
            }
        }
        const std::array<TwoPhaseFluidEndpoint, 4U> endpoints{
            parameters_.primary_in, parameters_.primary_out,
            parameters_.feedwater_in, parameters_.steam_out};
        for (std::size_t endpoint = 0U; endpoint < endpoints.size(); ++endpoint) {
            endpoint_rows_[endpoint] = endpoint_rows(endpoints[endpoint], layout);
            for (std::size_t row = 0U; row < 4U; ++row) {
                for (std::size_t column = 0U; column < coordinate_count_; ++column) {
                    endpoint_slots_[
                        (endpoint * 4U + row) *
                            maximum_once_through_steam_generator_coordinates +
                        column] = required_slot(
                            pattern, endpoint_rows_[endpoint][row],
                            columns_[column]);
                }
            }
        }
    }

    [[nodiscard]] const solver::EquationBlockDescriptor& descriptor()
        const noexcept override { return descriptor_; }
    [[nodiscard]] solver::EquationBlockLocation location()
        const noexcept override { return location_; }

    void initialize_inputs(
        const core::ModelState& initial,
        const std::span<double> inputs) const override {
        if (!inputs.empty()) {
            throw std::invalid_argument(
                "once-through steam generator does not accept scalar inputs");
        }
        static_cast<void>(evaluate_once_through_steam_generator(
            parameters_, initial, initial, 0.02,
            secondary_boiling_reference_.has_value()
                ? &*secondary_boiling_reference_
                : nullptr));
    }

    [[nodiscard]] bool input_is_valid(
        const std::size_t, const double) const noexcept override { return false; }

    void update_scales(
        const core::ModelState&,
        const double step_s,
        const std::span<double> row_scales,
        const std::span<double> column_scales) const override {
        if (!std::isfinite(step_s) || step_s <= 0.0 ||
            row_scales.size() < location_.global_equation_begin + equation_count_ ||
            column_scales.size() < location_.global_variable_begin +
                descriptor_.variables.size()) {
            throw std::invalid_argument(
                "once-through steam-generator scale context is invalid");
        }
        const std::size_t segments = parameters_.segment_count;
        const double pressure_scale = std::max(
            parameters_.design_primary_pressure_drop_pa,
            parameters_.maximum_secondary_pressure_pa -
                parameters_.minimum_secondary_pressure_pa);
        const double mass_scale = parameters_.maximum_secondary_mass_flow_kg_s;
        const double power_scale = std::max({
            1.0,
            parameters_.maximum_primary_mass_flow_kg_s * 2.0e6,
            parameters_.maximum_secondary_mass_flow_kg_s * 4.0e6,
            parameters_.tube_wall_heat_capacity_j_k *
                parameters_.nominal_wall_temperature_k / step_s});
        row_scales[location_.global_equation_begin] =
            parameters_.design_primary_pressure_drop_pa;
        for (std::size_t face = 0U; face <= segments; ++face) {
            row_scales[location_.global_equation_begin +
                face_momentum_row(face)] = pressure_scale;
        }
        for (std::size_t segment = 0U; segment < segments; ++segment) {
            row_scales[location_.global_equation_begin +
                secondary_mass_row(segments, segment)] = mass_scale;
            row_scales[location_.global_equation_begin +
                secondary_energy_row(segments, segment)] = power_scale;
            row_scales[location_.global_equation_begin +
                primary_energy_row(segments, segment)] = power_scale;
            row_scales[location_.global_equation_begin +
                wall_energy_row(segments, segment)] = power_scale;
        }
        for (std::size_t variable = 0U;
             variable < descriptor_.variables.size(); ++variable) {
            column_scales[location_.global_variable_begin + variable] =
                descriptor_.variables[variable].nominal_scale;
        }
    }

    void accumulate_flow_local_loss(
        const core::ModelState&, const std::span<double>) const override {}

    void assemble(
        const solver::EquationBlockAssemblyContext& context,
        solver::SparseSystem& system) const override {
        if (!context.inputs.empty()) {
            throw std::invalid_argument(
                "once-through steam generator received unexpected inputs");
        }
        const OnceThroughSteamGeneratorEvaluation value = [&]() {
            if (validated_step_evaluation_.has_value()) {
                auto retained = std::move(*validated_step_evaluation_);
                validated_step_evaluation_.reset();
                return retained;
            }
            return evaluate_once_through_steam_generator(
                parameters_, context.previous, context.candidate,
                context.step_s,
                secondary_boiling_reference_.has_value()
                    ? &*secondary_boiling_reference_
                    : nullptr);
        }();
        for (std::size_t row = 0U; row < equation_count_; ++row) {
            system.add_residual(
                location_.global_equation_begin + row, value.residuals[row]);
            for (std::size_t column = 0U; column < coordinate_count_; ++column) {
                system.add_jacobian(
                    local_slots_[
                        row * maximum_once_through_steam_generator_coordinates +
                        column],
                    value.jacobian[
                        row * maximum_once_through_steam_generator_coordinates +
                        column]);
            }
        }

        std::array<std::array<double, 4U>, 4U> residuals{};
        std::array<double,
            16U * maximum_once_through_steam_generator_coordinates>
            derivatives{};
        const auto add_endpoint_derivative = [&] (
            const std::size_t endpoint,
            const std::size_t row,
            const std::size_t column,
            const double derivative) {
            derivatives[
                (endpoint * 4U + row) *
                    maximum_once_through_steam_generator_coordinates +
                column] += derivative;
        };

        const double primary_flow = value.primary_mass_flow_kg_s;
        residuals[0U][1U] += primary_flow;
        residuals[0U][3U] +=
            primary_flow * value.primary_inlet_enthalpy_j_kg;
        add_endpoint_derivative(0U, 1U, primary_flow_coordinate(), 1.0);
        add_endpoint_derivative(
            0U, 3U, primary_flow_coordinate(),
            value.primary_inlet_enthalpy_j_kg);
        add_endpoint_derivative(
            0U, 3U, primary_inlet_enthalpy, primary_flow);

        residuals[1U][1U] -= primary_flow;
        residuals[1U][3U] -=
            primary_flow * value.primary_outlet_enthalpy_j_kg;
        add_endpoint_derivative(1U, 1U, primary_flow_coordinate(), -1.0);
        add_endpoint_derivative(
            1U, 3U, primary_flow_coordinate(),
            -value.primary_outlet_enthalpy_j_kg);
        add_endpoint_derivative(
            1U, 3U,
            primary_enthalpy_coordinate(
                parameters_.segment_count, parameters_.segment_count - 1U),
            -primary_flow);

        const double feedwater_flow = value.feedwater_mass_flow_kg_s;
        residuals[2U][1U] += feedwater_flow;
        residuals[2U][3U] += feedwater_flow * value.feedwater_enthalpy_j_kg;
        add_endpoint_derivative(2U, 1U, secondary_flow_coordinate(0U), 1.0);
        add_endpoint_derivative(
            2U, 3U, secondary_flow_coordinate(0U),
            value.feedwater_enthalpy_j_kg);
        add_endpoint_derivative(
            2U, 3U, feedwater_inlet_enthalpy, feedwater_flow);

        const std::size_t last_face = parameters_.segment_count;
        const double steam_flow = value.steam_mass_flow_kg_s;
        const double quality = value.steam_vapor_mass_fraction;
        const double vapor_h = value.steam_vapor_enthalpy_j_kg;
        const double liquid_h = value.steam_liquid_enthalpy_j_kg;
        residuals[3U][0U] -= steam_flow * quality;
        residuals[3U][1U] -= steam_flow * (1.0 - quality);
        residuals[3U][2U] -= steam_flow * quality * vapor_h;
        residuals[3U][3U] -= steam_flow * (1.0 - quality) * liquid_h;
        for (std::size_t column = 0U; column < coordinate_count_; ++column) {
            const double dm = column == secondary_flow_coordinate(last_face)
                ? 1.0
                : 0.0;
            const double dx =
                value.steam_vapor_mass_fraction_derivatives[column];
            const double dh_v =
                value.steam_vapor_enthalpy_derivatives[column];
            const double dh_l =
                value.steam_liquid_enthalpy_derivatives[column];
            add_endpoint_derivative(
                3U, 0U, column,
                -(dm * quality + steam_flow * dx));
            add_endpoint_derivative(
                3U, 1U, column,
                -(dm * (1.0 - quality) - steam_flow * dx));
            add_endpoint_derivative(
                3U, 2U, column,
                -(dm * quality * vapor_h + steam_flow * dx * vapor_h +
                  steam_flow * quality * dh_v));
            add_endpoint_derivative(
                3U, 3U, column,
                -(dm * (1.0 - quality) * liquid_h -
                  steam_flow * dx * liquid_h +
                  steam_flow * (1.0 - quality) * dh_l));
        }

        for (std::size_t endpoint = 0U; endpoint < 4U; ++endpoint) {
            for (std::size_t row = 0U; row < 4U; ++row) {
                system.add_residual(endpoint_rows_[endpoint][row],
                    residuals[endpoint][row]);
                for (std::size_t column = 0U;
                     column < coordinate_count_; ++column) {
                    system.add_jacobian(
                        endpoint_slots_[
                            (endpoint * 4U + row) *
                                maximum_once_through_steam_generator_coordinates +
                            column],
                        derivatives[
                            (endpoint * 4U + row) *
                                maximum_once_through_steam_generator_coordinates +
                            column]);
                }
            }
        }
    }

    [[nodiscard]] bool state_is_valid(
        const core::ModelState& candidate) const noexcept override {
        try {
            const auto value = evaluate_once_through_steam_generator(
                parameters_,
                validation_previous_ != nullptr
                    ? *validation_previous_
                    : candidate,
                candidate,
                validation_previous_ != nullptr ? validation_step_s_ : 0.02,
                secondary_boiling_reference_.has_value()
                    ? &*secondary_boiling_reference_
                    : nullptr);
            const core::NodeState primary_in =
                two_phase_fluid_endpoint_state(parameters_.primary_in, candidate);
            const core::NodeState primary_out =
                two_phase_fluid_endpoint_state(parameters_.primary_out, candidate);
            const core::NodeState feedwater =
                two_phase_fluid_endpoint_state(parameters_.feedwater_in, candidate);
            if (primary_in.pressure_pa <= primary_out.pressure_pa ||
                liquid_mass_fraction(primary_in, *properties_) <
                    parameters_.minimum_external_liquid_mass_fraction ||
                liquid_mass_fraction(primary_out, *properties_) <
                    parameters_.minimum_external_liquid_mass_fraction ||
                liquid_mass_fraction(feedwater, *properties_) <
                    parameters_.minimum_external_liquid_mass_fraction ||
                value.primary_mass_flow_kg_s < 0.0 ||
                value.primary_mass_flow_kg_s >
                    parameters_.maximum_primary_mass_flow_kg_s ||
                value.minimum_wall_temperature_k <
                    parameters_.minimum_wall_temperature_k ||
                value.maximum_wall_temperature_k >
                    parameters_.maximum_wall_temperature_k) {
                return false;
            }
            for (std::size_t face = 0U;
                 face <= parameters_.segment_count; ++face) {
                if (!std::isfinite(value.secondary_face_mass_flow_kg_s[face]) ||
                    value.secondary_face_mass_flow_kg_s[face] < 0.0 ||
                    value.secondary_face_mass_flow_kg_s[face] >
                        parameters_.maximum_secondary_mass_flow_kg_s) {
                    return false;
                }
            }
            for (std::size_t segment = 0U;
                 segment < parameters_.segment_count; ++segment) {
                if (value.secondary_segment_pressure_pa[segment] <
                        parameters_.minimum_secondary_pressure_pa ||
                    value.secondary_segment_pressure_pa[segment] >
                        parameters_.maximum_secondary_pressure_pa ||
                    value.secondary_segment_enthalpy_j_kg[segment] <
                        parameters_.minimum_secondary_enthalpy_j_kg ||
                    value.secondary_segment_enthalpy_j_kg[segment] >
                        parameters_.maximum_secondary_enthalpy_j_kg ||
                    value.secondary_segment_working_fluid_mass_kg[segment] <=
                        0.0 ||
                    value.secondary_segment_vapor_mass_fraction[segment] < 0.0 ||
                    value.secondary_segment_vapor_mass_fraction[segment] > 1.0 ||
                    value.secondary_segment_void_fraction[segment] < 0.0 ||
                    value.secondary_segment_void_fraction[segment] > 1.0) {
                    return false;
                }
            }
            if (retain_validated_step_evaluation_) {
                validated_step_evaluation_ = value;
            }
            return true;
        } catch (...) {
            return false;
        }
    }

    [[nodiscard]] bool state_is_valid_for_step(
        const core::ModelState& previous,
        const core::ModelState& candidate,
        const double step_s) const noexcept override {
        discard_step_validation_cache();
        validation_previous_ = &previous;
        validation_step_s_ = step_s;
        retain_validated_step_evaluation_ = true;
        const bool valid = state_is_valid(candidate);
        validation_previous_ = nullptr;
        retain_validated_step_evaluation_ = false;
        if (!valid) {
            validated_step_evaluation_.reset();
        }
        return valid;
    }

    void discard_step_validation_cache() const noexcept override {
        validated_step_evaluation_.reset();
        validation_previous_ = nullptr;
        retain_validated_step_evaluation_ = false;
    }

private:
    static std::size_t required_slot(
        const solver::CscPattern& pattern,
        const std::size_t row,
        const std::size_t column) {
        const std::optional<std::size_t> slot = pattern.find_slot(row, column);
        if (!slot.has_value()) {
            throw std::logic_error(
                "once-through steam-generator sparse entry was not declared");
        }
        return *slot;
    }

    OnceThroughSteamGeneratorParameters parameters_;
    solver::EquationBlockDescriptor descriptor_;
    solver::EquationBlockLocation location_;
    std::size_t equation_count_{};
    std::size_t coordinate_count_{};
    std::array<std::size_t,
        maximum_once_through_steam_generator_coordinates> columns_{};
    std::array<std::size_t,
        maximum_once_through_steam_generator_equations *
            maximum_once_through_steam_generator_coordinates>
        local_slots_{};
    std::array<std::array<std::size_t, 4U>, 4U> endpoint_rows_{};
    std::array<std::size_t,
        16U * maximum_once_through_steam_generator_coordinates>
        endpoint_slots_{};
    std::shared_ptr<const thermo::PhasePropertyBackend> properties_;
    std::optional<physics::PhaseChangeHeatTransferReference>
        secondary_boiling_reference_;
    mutable std::optional<OnceThroughSteamGeneratorEvaluation>
        validated_step_evaluation_;
    mutable const core::ModelState* validation_previous_{};
    mutable double validation_step_s_{};
    mutable bool retain_validated_step_evaluation_{};
};

}  // namespace

OnceThroughSteamGeneratorEvaluation evaluate_once_through_steam_generator(
    const OnceThroughSteamGeneratorParameters& p,
    const core::ModelState& previous,
    const core::ModelState& candidate,
    const double step_s,
    const physics::PhaseChangeHeatTransferReference*
        secondary_boiling_reference) {
    validate_parameters(p, secondary_boiling_reference == nullptr);
    const std::size_t segments = p.segment_count;
    const std::size_t equation_count = 5U * segments + 2U;
    const std::size_t required_values = p.first_device_value + equation_count;
    if (!std::isfinite(step_s) || step_s <= 0.0 ||
        previous.device_values.size() < required_values ||
        candidate.device_values.size() < required_values) {
        throw std::invalid_argument(
            "once-through steam-generator evaluation context is invalid");
    }

    const auto properties = p.primary_in.phase_property_backend != nullptr
        ? p.primary_in.phase_property_backend
        : thermo::default_water_steam_phase_property_backend();
    std::optional<physics::PhaseChangeHeatTransferReference>
        local_secondary_boiling_reference;
    if (p.secondary_boiling_correlation.has_value() &&
        secondary_boiling_reference == nullptr) {
        local_secondary_boiling_reference =
            physics::prepare_phase_change_heat_transfer_reference(
                *p.secondary_boiling_correlation, *properties);
        secondary_boiling_reference =
            &*local_secondary_boiling_reference;
    }
    const core::NodeState primary_in =
        two_phase_fluid_endpoint_state(p.primary_in, candidate);
    const core::NodeState primary_out =
        two_phase_fluid_endpoint_state(p.primary_out, candidate);
    const core::NodeState feedwater_in =
        two_phase_fluid_endpoint_state(p.feedwater_in, candidate);
    const core::NodeState steam_out =
        two_phase_fluid_endpoint_state(p.steam_out, candidate);

    OnceThroughSteamGeneratorEvaluation value;
    value.segment_count = segments;
    value.equation_count = equation_count;
    value.coordinate_count =
        once_through_steam_generator_external_coordinate_count + equation_count;
    value.primary_mass_flow_kg_s = candidate.device_values[
        device_value(p, primary_flow_offset())];
    value.feedwater_mass_flow_kg_s = candidate.device_values[
        device_value(p, secondary_flow_offset(0U))];
    value.steam_mass_flow_kg_s = candidate.device_values[
        device_value(p, secondary_flow_offset(segments))];
    value.primary_pressure_drop_pa =
        primary_in.pressure_pa - primary_out.pressure_pa;
    value.secondary_pressure_drop_pa =
        feedwater_in.pressure_pa - steam_out.pressure_pa;
    value.primary_inlet_enthalpy_j_kg = primary_in.liquid_enthalpy_j_kg;
    value.feedwater_enthalpy_j_kg = feedwater_in.liquid_enthalpy_j_kg;
    value.primary_inlet_temperature_k = properties->evaluate({
        thermo::Phase::liquid, primary_in.pressure_pa,
        value.primary_inlet_enthalpy_j_kg}).temperature_k;
    value.feedwater_temperature_k = properties->evaluate({
        thermo::Phase::liquid, feedwater_in.pressure_pa,
        value.feedwater_enthalpy_j_kg}).temperature_k;
    value.minimum_wall_temperature_k = std::numeric_limits<double>::infinity();
    value.maximum_wall_temperature_k = -std::numeric_limits<double>::infinity();
    value.minimum_secondary_heat_transfer_multiplier =
        std::numeric_limits<double>::infinity();
    value.maximum_secondary_heat_transfer_multiplier =
        -std::numeric_limits<double>::infinity();

    std::array<EquilibriumCellState,
        maximum_once_through_steam_generator_segments> cells{};
    std::array<EquilibriumCellState,
        maximum_once_through_steam_generator_segments> previous_cells{};
    const double cell_volume =
        p.secondary_heated_volume_m3 / static_cast<double>(segments);
    for (std::size_t segment = 0U; segment < segments; ++segment) {
        const double pressure = candidate.device_values[
            device_value(p, secondary_pressure_offset(segments, segment))];
        const double enthalpy = candidate.device_values[
            device_value(p, secondary_enthalpy_offset(segments, segment))];
        const double previous_pressure = previous.device_values[
            device_value(p, secondary_pressure_offset(segments, segment))];
        const double previous_enthalpy = previous.device_values[
            device_value(p, secondary_enthalpy_offset(segments, segment))];
        cells[segment] = evaluate_equilibrium_cell(
            *properties, pressure, enthalpy, cell_volume);
        previous_cells[segment] = evaluate_equilibrium_cell(
            *properties, previous_pressure, previous_enthalpy, cell_volume);
        value.secondary_segment_pressure_pa[segment] = pressure;
        value.secondary_segment_enthalpy_j_kg[segment] = enthalpy;
        value.secondary_segment_temperature_k[segment] =
            cells[segment].temperature_k;
        value.secondary_segment_vapor_mass_fraction[segment] =
            cells[segment].vapor_mass_fraction;
        value.secondary_segment_void_fraction[segment] =
            cells[segment].void_fraction;
        value.secondary_segment_working_fluid_mass_kg[segment] =
            cells[segment].mass_kg;
        value.primary_segment_outlet_enthalpy_j_kg[segment] =
            candidate.device_values[
                device_value(p, primary_enthalpy_offset(segments, segment))];
        value.wall_temperature_k[segment] = candidate.device_values[
            device_value(p, wall_temperature_offset(segments, segment))];
        value.minimum_wall_temperature_k = std::min(
            value.minimum_wall_temperature_k,
            value.wall_temperature_k[segment]);
        value.maximum_wall_temperature_k = std::max(
            value.maximum_wall_temperature_k,
            value.wall_temperature_k[segment]);
    }
    for (std::size_t face = 0U; face <= segments; ++face) {
        value.secondary_face_mass_flow_kg_s[face] =
            candidate.device_values[
                device_value(p, secondary_flow_offset(face))];
    }

    value.primary_outlet_enthalpy_j_kg =
        value.primary_segment_outlet_enthalpy_j_kg[segments - 1U];
    value.primary_outlet_temperature_k = properties->evaluate({
        thermo::Phase::liquid, primary_out.pressure_pa,
        value.primary_outlet_enthalpy_j_kg}).temperature_k;
    const EquilibriumCellState& outlet_cell = cells[segments - 1U];
    value.steam_enthalpy_j_kg = outlet_cell.enthalpy_j_kg;
    value.steam_temperature_k = outlet_cell.temperature_k;
    value.steam_vapor_mass_fraction = outlet_cell.vapor_mass_fraction;
    value.steam_void_fraction = outlet_cell.void_fraction;
    value.steam_vapor_enthalpy_j_kg = outlet_cell.vapor_enthalpy_j_kg;
    value.steam_liquid_enthalpy_j_kg = outlet_cell.liquid_enthalpy_j_kg;
    const std::size_t outlet_pressure_coordinate =
        secondary_pressure_coordinate(segments, segments - 1U);
    const std::size_t outlet_enthalpy_coordinate =
        secondary_enthalpy_coordinate(segments, segments - 1U);
    value.steam_vapor_mass_fraction_derivatives[outlet_pressure_coordinate] =
        outlet_cell.d_quality_d_pressure;
    value.steam_vapor_mass_fraction_derivatives[outlet_enthalpy_coordinate] =
        outlet_cell.d_quality_d_enthalpy;
    value.steam_vapor_enthalpy_derivatives[outlet_pressure_coordinate] =
        outlet_cell.d_vapor_enthalpy_d_pressure;
    value.steam_vapor_enthalpy_derivatives[outlet_enthalpy_coordinate] =
        outlet_cell.d_vapor_enthalpy_d_enthalpy;
    value.steam_liquid_enthalpy_derivatives[outlet_pressure_coordinate] =
        outlet_cell.d_liquid_enthalpy_d_pressure;
    value.steam_liquid_enthalpy_derivatives[outlet_enthalpy_coordinate] =
        outlet_cell.d_liquid_enthalpy_d_enthalpy;

    value.residuals[0U] = value.primary_pressure_drop_pa -
        p.design_primary_pressure_drop_pa * std::pow(
            value.primary_mass_flow_kg_s /
                p.design_primary_mass_flow_kg_s,
            2.0);
    add_jacobian(value, 0U, primary_inlet_pressure, 1.0);
    add_jacobian(value, 0U, primary_outlet_pressure, -1.0);
    add_jacobian(
        value, 0U, primary_flow_coordinate(),
        -2.0 * p.design_primary_pressure_drop_pa *
            value.primary_mass_flow_kg_s /
            (p.design_primary_mass_flow_kg_s *
             p.design_primary_mass_flow_kg_s));

    const double primary_average_pressure =
        0.5 * (primary_in.pressure_pa + primary_out.pressure_pa);
    const HeatTransferSurfaceEvaluation primary_surface =
        p.heat_transfer_geometry.has_value()
        ? evaluate_heat_transfer_surface(
              p.primary_side_conductance_w_k, segments, 1.0,
              p.heat_transfer_geometry->first_side_area_m2,
              p.heat_transfer_geometry
                  ->first_side_fouling_resistance_m2_k_w,
              0.5 * p.heat_transfer_geometry->wall_thermal_resistance_k_w)
        : HeatTransferSurfaceEvaluation{
              .effective_segment_conductance_w_k =
                  p.primary_side_conductance_w_k /
                  static_cast<double>(segments)};
    const double primary_segment_conductance =
        primary_surface.effective_segment_conductance_w_k;
    value.primary_effective_conductance_w_k =
        primary_segment_conductance * static_cast<double>(segments);
    value.primary_average_heat_transfer_coefficient_w_m2_k =
        primary_surface.film_heat_transfer_coefficient_w_m2_k;
    const double wall_segment_capacity =
        p.tube_wall_heat_capacity_j_k / static_cast<double>(segments);
    std::array<thermo::PhaseState,
        maximum_once_through_steam_generator_segments> primary_bulk{};
    std::array<double, maximum_once_through_steam_generator_segments>
        d_secondary_heat_d_pressure{};
    std::array<double, maximum_once_through_steam_generator_segments>
        d_secondary_heat_d_enthalpy{};
    std::array<double, maximum_once_through_steam_generator_segments>
        d_secondary_heat_d_wall_temperature{};

    for (std::size_t primary_segment = 0U;
         primary_segment < segments; ++primary_segment) {
        const double h_in = primary_segment == 0U
            ? primary_in.liquid_enthalpy_j_kg
            : value.primary_segment_outlet_enthalpy_j_kg[
                  primary_segment - 1U];
        const double h_out =
            value.primary_segment_outlet_enthalpy_j_kg[primary_segment];
        primary_bulk[primary_segment] = properties->evaluate({
            thermo::Phase::liquid, primary_average_pressure,
            0.5 * (h_in + h_out)});
        const double wall_temperature =
            value.wall_temperature_k[primary_segment];
        value.primary_segment_heat_w[primary_segment] =
            primary_segment_conductance *
            (primary_bulk[primary_segment].temperature_k - wall_temperature);
        value.primary_to_wall_heat_w +=
            value.primary_segment_heat_w[primary_segment];

        const std::size_t row =
            primary_energy_row(segments, primary_segment);
        const std::size_t h_in_coordinate = primary_segment == 0U
            ? primary_inlet_enthalpy
            : primary_enthalpy_coordinate(segments, primary_segment - 1U);
        const std::size_t h_out_coordinate =
            primary_enthalpy_coordinate(segments, primary_segment);
        value.residuals[row] = value.primary_mass_flow_kg_s *
            (h_out - h_in) +
            value.primary_segment_heat_w[primary_segment];
        add_jacobian(
            value, row, primary_inlet_pressure,
            0.5 * primary_segment_conductance *
                primary_bulk[primary_segment].d_temperature_d_pressure);
        add_jacobian(
            value, row, primary_outlet_pressure,
            0.5 * primary_segment_conductance *
                primary_bulk[primary_segment].d_temperature_d_pressure);
        add_jacobian(
            value, row, h_in_coordinate,
            -value.primary_mass_flow_kg_s +
                0.5 * primary_segment_conductance *
                    primary_bulk[primary_segment].d_temperature_d_enthalpy);
        add_jacobian(
            value, row, h_out_coordinate,
            value.primary_mass_flow_kg_s +
                0.5 * primary_segment_conductance *
                    primary_bulk[primary_segment].d_temperature_d_enthalpy);
        add_jacobian(
            value, row, primary_flow_coordinate(), h_out - h_in);
        add_jacobian(
            value, row,
            wall_temperature_coordinate(segments, primary_segment),
            -primary_segment_conductance);
    }

    for (std::size_t secondary_segment = 0U;
         secondary_segment < segments; ++secondary_segment) {
        const std::size_t wall_segment =
            p.flow_arrangement ==
                    OnceThroughSteamGeneratorFlowArrangement::co_current
            ? secondary_segment
            : segments - 1U - secondary_segment;
        const double wall_temperature =
            value.wall_temperature_k[wall_segment];
        const double quality =
            cells[secondary_segment].vapor_mass_fraction;
        const double phase_weight =
            16.0 * quality * quality *
            (1.0 - quality) * (1.0 - quality);
        const double d_phase_weight_d_quality =
            32.0 * quality * (1.0 - quality) * (1.0 - 2.0 * quality);
        double multiplier = 1.0;
        double d_multiplier_d_pressure = 0.0;
        double d_multiplier_d_enthalpy = 0.0;
        double d_multiplier_d_wall_temperature = 0.0;
        if (p.secondary_boiling_correlation.has_value() &&
            phase_weight > 0.0) {
            const physics::PhaseChangeHeatTransferEvaluation correlation =
                physics::evaluate_phase_change_heat_transfer(
                    *p.secondary_boiling_correlation,
                    *secondary_boiling_reference, *properties,
                    cells[secondary_segment].pressure_pa,
                    wall_temperature);
            multiplier = 1.0 + phase_weight *
                (correlation.conductance_multiplier - 1.0);
            d_multiplier_d_pressure =
                d_phase_weight_d_quality *
                    cells[secondary_segment].d_quality_d_pressure *
                    (correlation.conductance_multiplier - 1.0) +
                phase_weight * correlation.d_multiplier_d_pressure;
            d_multiplier_d_enthalpy =
                d_phase_weight_d_quality *
                cells[secondary_segment].d_quality_d_enthalpy *
                (correlation.conductance_multiplier - 1.0);
            d_multiplier_d_wall_temperature =
                phase_weight * correlation.d_multiplier_d_wall_temperature;
        }
        const HeatTransferSurfaceEvaluation secondary_surface =
            p.heat_transfer_geometry.has_value()
            ? evaluate_heat_transfer_surface(
                  p.secondary_side_conductance_w_k, segments, multiplier,
                  p.heat_transfer_geometry->second_side_area_m2,
                  p.heat_transfer_geometry
                      ->second_side_fouling_resistance_m2_k_w,
                  0.5 *
                      p.heat_transfer_geometry->wall_thermal_resistance_k_w)
            : HeatTransferSurfaceEvaluation{
                  .effective_segment_conductance_w_k =
                      p.secondary_side_conductance_w_k * multiplier /
                      static_cast<double>(segments),
                  .d_conductance_d_multiplier_w_k =
                      p.secondary_side_conductance_w_k /
                      static_cast<double>(segments)};
        const double effective_secondary_conductance =
            secondary_surface.effective_segment_conductance_w_k;
        const double temperature_difference = wall_temperature -
            cells[secondary_segment].temperature_k;
        value.secondary_segment_heat_w[secondary_segment] =
            effective_secondary_conductance * temperature_difference;
        value.secondary_segment_heat_transfer_multiplier[secondary_segment] =
            multiplier;
        value.secondary_effective_conductance_w_k +=
            effective_secondary_conductance;
        value.secondary_average_heat_transfer_coefficient_w_m2_k +=
            secondary_surface.film_heat_transfer_coefficient_w_m2_k /
            static_cast<double>(segments);
        value.overall_effective_conductance_w_k +=
            segment_overall_conductance_w_k(
                primary_segment_conductance,
                effective_secondary_conductance);
        value.minimum_secondary_heat_transfer_multiplier = std::min(
            value.minimum_secondary_heat_transfer_multiplier, multiplier);
        value.maximum_secondary_heat_transfer_multiplier = std::max(
            value.maximum_secondary_heat_transfer_multiplier, multiplier);
        d_secondary_heat_d_pressure[secondary_segment] =
            secondary_surface.d_conductance_d_multiplier_w_k *
                d_multiplier_d_pressure * temperature_difference -
            effective_secondary_conductance *
                cells[secondary_segment].d_temperature_d_pressure;
        d_secondary_heat_d_enthalpy[secondary_segment] =
            secondary_surface.d_conductance_d_multiplier_w_k *
                d_multiplier_d_enthalpy * temperature_difference -
            effective_secondary_conductance *
                cells[secondary_segment].d_temperature_d_enthalpy;
        d_secondary_heat_d_wall_temperature[secondary_segment] =
            secondary_surface.d_conductance_d_multiplier_w_k *
                d_multiplier_d_wall_temperature * temperature_difference +
            effective_secondary_conductance;
        value.wall_to_secondary_heat_w +=
            value.secondary_segment_heat_w[secondary_segment];
        const double inlet_enthalpy = secondary_segment == 0U
            ? feedwater_in.liquid_enthalpy_j_kg
            : cells[secondary_segment - 1U].enthalpy_j_kg;
        add_phase_heat_breakdown(
            value,
            properties->evaluate_saturation(cells[secondary_segment].pressure_pa),
            inlet_enthalpy, cells[secondary_segment].enthalpy_j_kg,
            value.secondary_segment_heat_w[secondary_segment]);

        const double flow_in =
            value.secondary_face_mass_flow_kg_s[secondary_segment];
        const double flow_out =
            value.secondary_face_mass_flow_kg_s[secondary_segment + 1U];
        const std::size_t mass_row =
            secondary_mass_row(segments, secondary_segment);
        value.residuals[mass_row] =
            (cells[secondary_segment].mass_kg -
             previous_cells[secondary_segment].mass_kg) /
                step_s -
            flow_in + flow_out;
        value.secondary_mass_balance_residual_kg_s +=
            value.residuals[mass_row];
        add_jacobian(
            value, mass_row,
            secondary_pressure_coordinate(segments, secondary_segment),
            cells[secondary_segment].d_mass_d_pressure / step_s);
        add_jacobian(
            value, mass_row,
            secondary_enthalpy_coordinate(segments, secondary_segment),
            cells[secondary_segment].d_mass_d_enthalpy / step_s);
        add_jacobian(
            value, mass_row, secondary_flow_coordinate(secondary_segment),
            -1.0);
        add_jacobian(
            value, mass_row,
            secondary_flow_coordinate(secondary_segment + 1U), 1.0);

        const std::size_t energy_row =
            secondary_energy_row(segments, secondary_segment);
        value.residuals[energy_row] =
            (cells[secondary_segment].internal_energy_j -
             previous_cells[secondary_segment].internal_energy_j) /
                step_s -
            flow_in * inlet_enthalpy +
            flow_out * cells[secondary_segment].enthalpy_j_kg -
            value.secondary_segment_heat_w[secondary_segment];
        value.secondary_energy_balance_residual_w +=
            value.residuals[energy_row];
        add_jacobian(
            value, energy_row,
            secondary_pressure_coordinate(segments, secondary_segment),
            cells[secondary_segment].d_energy_d_pressure / step_s -
                d_secondary_heat_d_pressure[secondary_segment]);
        add_jacobian(
            value, energy_row,
            secondary_enthalpy_coordinate(segments, secondary_segment),
            cells[secondary_segment].d_energy_d_enthalpy / step_s + flow_out -
                d_secondary_heat_d_enthalpy[secondary_segment]);
        add_jacobian(
            value, energy_row,
            secondary_flow_coordinate(secondary_segment), -inlet_enthalpy);
        add_jacobian(
            value, energy_row,
            secondary_flow_coordinate(secondary_segment + 1U),
            cells[secondary_segment].enthalpy_j_kg);
        if (secondary_segment == 0U) {
            add_jacobian(
                value, energy_row, feedwater_inlet_enthalpy, -flow_in);
        } else {
            add_jacobian(
                value, energy_row,
                secondary_enthalpy_coordinate(
                    segments, secondary_segment - 1U),
                -flow_in);
        }
        add_jacobian(
            value, energy_row,
            wall_temperature_coordinate(segments, wall_segment),
            -d_secondary_heat_d_wall_temperature[secondary_segment]);
    }

    for (std::size_t wall_segment = 0U;
         wall_segment < segments; ++wall_segment) {
        const std::size_t secondary_segment =
            p.flow_arrangement ==
                    OnceThroughSteamGeneratorFlowArrangement::co_current
            ? wall_segment
            : segments - 1U - wall_segment;
        const double wall_temperature = value.wall_temperature_k[wall_segment];
        const double previous_wall_temperature = previous.device_values[
            device_value(p, wall_temperature_offset(segments, wall_segment))];
        const std::size_t row = wall_energy_row(segments, wall_segment);
        value.residuals[row] = wall_segment_capacity *
            (wall_temperature - previous_wall_temperature) / step_s -
            value.primary_segment_heat_w[wall_segment] +
            value.secondary_segment_heat_w[secondary_segment];
        const std::size_t primary_h_in_coordinate = wall_segment == 0U
            ? primary_inlet_enthalpy
            : primary_enthalpy_coordinate(segments, wall_segment - 1U);
        const std::size_t primary_h_out_coordinate =
            primary_enthalpy_coordinate(segments, wall_segment);
        add_jacobian(
            value, row, primary_inlet_pressure,
            -0.5 * primary_segment_conductance *
                primary_bulk[wall_segment].d_temperature_d_pressure);
        add_jacobian(
            value, row, primary_outlet_pressure,
            -0.5 * primary_segment_conductance *
                primary_bulk[wall_segment].d_temperature_d_pressure);
        add_jacobian(
            value, row, primary_h_in_coordinate,
            -0.5 * primary_segment_conductance *
                primary_bulk[wall_segment].d_temperature_d_enthalpy);
        add_jacobian(
            value, row, primary_h_out_coordinate,
            -0.5 * primary_segment_conductance *
                primary_bulk[wall_segment].d_temperature_d_enthalpy);
        add_jacobian(
            value, row,
            secondary_pressure_coordinate(segments, secondary_segment),
            d_secondary_heat_d_pressure[secondary_segment]);
        add_jacobian(
            value, row,
            secondary_enthalpy_coordinate(segments, secondary_segment),
            d_secondary_heat_d_enthalpy[secondary_segment]);
        add_jacobian(
            value, row,
            wall_temperature_coordinate(segments, wall_segment),
            wall_segment_capacity / step_s + primary_segment_conductance +
                d_secondary_heat_d_wall_temperature[secondary_segment]);
        value.wall_energy_storage_rate_w += wall_segment_capacity *
            (wall_temperature - previous_wall_temperature) / step_s;
    }

    const EquilibriumCellState feedwater_cell = evaluate_equilibrium_cell(
        *properties, feedwater_in.pressure_pa,
        feedwater_in.liquid_enthalpy_j_kg, 0.0);
    const double face_length =
        p.secondary_flow_length_m / static_cast<double>(segments + 1U);
    const double face_local_loss =
        p.secondary_local_loss_coefficient /
        static_cast<double>(segments + 1U);
    const double face_inertia =
        p.secondary_flow_inertia_pa_s2_kg /
        static_cast<double>(segments + 1U);
    const double face_elevation_change =
        (p.steam_out.elevation_m - p.feedwater_in.elevation_m) /
        static_cast<double>(segments + 1U);
    const physics::FlowPathGeometry face_geometry{
        .length_m = face_length,
        .hydraulic_diameter_m = p.secondary_hydraulic_diameter_m,
        .area_m2 = p.secondary_flow_area_m2,
        .roughness_m = p.secondary_absolute_roughness_m,
        .local_loss_coefficient = face_local_loss,
        .design_mass_flux_kg_m2_s =
            p.design_secondary_mass_flow_kg_s / p.secondary_flow_area_m2,
        .axial_gravity_m_s2 = 0.0,
    };
    for (std::size_t face = 0U; face <= segments; ++face) {
        std::array<double,
            maximum_once_through_steam_generator_coordinates> d_density{};
        std::array<double,
            maximum_once_through_steam_generator_coordinates> d_viscosity{};
        double density{};
        double viscosity{};
        double upstream_pressure{};
        double downstream_pressure{};
        std::size_t upstream_pressure_coordinate{};
        std::size_t downstream_pressure_coordinate{};
        if (face == 0U) {
            density = 0.5 *
                (feedwater_cell.density_kg_m3 + cells[0U].density_kg_m3);
            viscosity = std::sqrt(
                feedwater_cell.dynamic_viscosity_pa_s *
                cells[0U].dynamic_viscosity_pa_s);
            upstream_pressure = feedwater_in.pressure_pa;
            downstream_pressure = cells[0U].pressure_pa;
            upstream_pressure_coordinate = feedwater_inlet_pressure;
            downstream_pressure_coordinate =
                secondary_pressure_coordinate(segments, 0U);
            d_density[feedwater_inlet_pressure] =
                0.5 * feedwater_cell.d_density_d_pressure;
            d_density[feedwater_inlet_enthalpy] =
                0.5 * feedwater_cell.d_density_d_enthalpy;
            d_density[secondary_pressure_coordinate(segments, 0U)] =
                0.5 * cells[0U].d_density_d_pressure;
            d_density[secondary_enthalpy_coordinate(segments, 0U)] =
                0.5 * cells[0U].d_density_d_enthalpy;
            d_viscosity[feedwater_inlet_pressure] =
                0.5 * viscosity *
                feedwater_cell.d_viscosity_d_pressure /
                feedwater_cell.dynamic_viscosity_pa_s;
            d_viscosity[feedwater_inlet_enthalpy] =
                0.5 * viscosity *
                feedwater_cell.d_viscosity_d_enthalpy /
                feedwater_cell.dynamic_viscosity_pa_s;
            d_viscosity[secondary_pressure_coordinate(segments, 0U)] =
                0.5 * viscosity * cells[0U].d_viscosity_d_pressure /
                cells[0U].dynamic_viscosity_pa_s;
            d_viscosity[secondary_enthalpy_coordinate(segments, 0U)] =
                0.5 * viscosity * cells[0U].d_viscosity_d_enthalpy /
                cells[0U].dynamic_viscosity_pa_s;
        } else if (face == segments) {
            density = cells[segments - 1U].density_kg_m3;
            viscosity = cells[segments - 1U].dynamic_viscosity_pa_s;
            upstream_pressure = cells[segments - 1U].pressure_pa;
            downstream_pressure = steam_out.pressure_pa;
            upstream_pressure_coordinate =
                secondary_pressure_coordinate(segments, segments - 1U);
            downstream_pressure_coordinate = steam_outlet_pressure;
            d_density[upstream_pressure_coordinate] =
                cells[segments - 1U].d_density_d_pressure;
            d_density[secondary_enthalpy_coordinate(
                segments, segments - 1U)] =
                cells[segments - 1U].d_density_d_enthalpy;
            d_viscosity[upstream_pressure_coordinate] =
                cells[segments - 1U].d_viscosity_d_pressure;
            d_viscosity[secondary_enthalpy_coordinate(
                segments, segments - 1U)] =
                cells[segments - 1U].d_viscosity_d_enthalpy;
        } else {
            const std::size_t left = face - 1U;
            const std::size_t right = face;
            density = 0.5 *
                (cells[left].density_kg_m3 + cells[right].density_kg_m3);
            viscosity = std::sqrt(
                cells[left].dynamic_viscosity_pa_s *
                cells[right].dynamic_viscosity_pa_s);
            upstream_pressure = cells[left].pressure_pa;
            downstream_pressure = cells[right].pressure_pa;
            upstream_pressure_coordinate =
                secondary_pressure_coordinate(segments, left);
            downstream_pressure_coordinate =
                secondary_pressure_coordinate(segments, right);
            for (const std::size_t segment : {left, right}) {
                d_density[secondary_pressure_coordinate(segments, segment)] =
                    0.5 * cells[segment].d_density_d_pressure;
                d_density[secondary_enthalpy_coordinate(segments, segment)] =
                    0.5 * cells[segment].d_density_d_enthalpy;
                d_viscosity[secondary_pressure_coordinate(segments, segment)] =
                    0.5 * viscosity * cells[segment].d_viscosity_d_pressure /
                    cells[segment].dynamic_viscosity_pa_s;
                d_viscosity[secondary_enthalpy_coordinate(segments, segment)] =
                    0.5 * viscosity * cells[segment].d_viscosity_d_enthalpy /
                    cells[segment].dynamic_viscosity_pa_s;
            }
        }
        const double flow = value.secondary_face_mass_flow_kg_s[face];
        const double previous_flow = previous.device_values[
            device_value(p, secondary_flow_offset(face))];
        const physics::DarcyWeisbachResistanceEvaluation resistance =
            physics::evaluate_darcy_weisbach_resistance(
                face_geometry, density, viscosity, flow);
        const double gravity_pressure =
            density * gravity_m_s2 * face_elevation_change;
        value.secondary_face_pressure_loss_pa[face] =
            resistance.pressure_loss_pa;
        const std::size_t row = face_momentum_row(face);
        value.residuals[row] =
            face_inertia * (flow - previous_flow) / step_s -
            (upstream_pressure - downstream_pressure) +
            resistance.pressure_loss_pa + gravity_pressure;
        add_jacobian(value, row, upstream_pressure_coordinate, -1.0);
        add_jacobian(value, row, downstream_pressure_coordinate, 1.0);
        add_jacobian(
            value, row, secondary_flow_coordinate(face),
            face_inertia / step_s + resistance.d_pressure_loss_d_mass_flow);
        for (std::size_t coordinate = 0U;
             coordinate < value.coordinate_count; ++coordinate) {
            add_jacobian(
                value, row, coordinate,
                (resistance.d_pressure_loss_d_density +
                 gravity_m_s2 * face_elevation_change) *
                    d_density[coordinate] +
                resistance.d_pressure_loss_d_dynamic_viscosity *
                    d_viscosity[coordinate]);
        }
    }

    value.heat_balance_residual_w = value.primary_to_wall_heat_w -
        value.wall_to_secondary_heat_w - value.wall_energy_storage_rate_w;
    return value;
}

OnceThroughSteamGeneratorEquationBlockDefinition::
    OnceThroughSteamGeneratorEquationBlockDefinition(
        OnceThroughSteamGeneratorParameters parameters)
    : parameters_(std::move(parameters)) {
    validate_parameters(parameters_);
    const std::size_t segments = parameters_.segment_count;
    descriptor_.type_id = "once_through_steam_generator_v1";
    descriptor_.equation_count = 5U * segments + 2U;
    descriptor_.variables.reserve(descriptor_.equation_count);
    descriptor_.variables.push_back({
        .id = "primary_mass_flow_kg_s",
        .kind = solver::EquationVariableKind::algebraic,
        .nominal_scale = parameters_.design_primary_mass_flow_kg_s,
        .minimum = 0.0,
        .maximum = parameters_.maximum_primary_mass_flow_kg_s,
        .snapshot_required = true,
        .unit = "kg/s"});
    for (std::size_t face = 0U; face <= segments; ++face) {
        descriptor_.variables.push_back({
            .id = "secondary_face_" + std::to_string(face + 1U) +
                "_mass_flow_kg_s",
            .kind = solver::EquationVariableKind::differential,
            .nominal_scale = parameters_.design_secondary_mass_flow_kg_s,
            .minimum = 0.0,
            .maximum = parameters_.maximum_secondary_mass_flow_kg_s,
            .snapshot_required = true,
            .unit = "kg/s"});
    }
    for (std::size_t segment = 0U; segment < segments; ++segment) {
        descriptor_.variables.push_back({
            .id = "secondary_segment_" + std::to_string(segment + 1U) +
                "_pressure_pa",
            .kind = solver::EquationVariableKind::differential,
            .nominal_scale = 1.0e6,
            .minimum = parameters_.minimum_secondary_pressure_pa,
            .maximum = parameters_.maximum_secondary_pressure_pa,
            .snapshot_required = true,
            .unit = "Pa"});
    }
    for (std::size_t segment = 0U; segment < segments; ++segment) {
        descriptor_.variables.push_back({
            .id = "secondary_segment_" + std::to_string(segment + 1U) +
                "_enthalpy_j_kg",
            .kind = solver::EquationVariableKind::differential,
            .nominal_scale = 2.0e6,
            .minimum = parameters_.minimum_secondary_enthalpy_j_kg,
            .maximum = parameters_.maximum_secondary_enthalpy_j_kg,
            .snapshot_required = true,
            .unit = "J/kg"});
    }
    for (std::size_t segment = 0U; segment < segments; ++segment) {
        descriptor_.variables.push_back({
            .id = "primary_segment_" + std::to_string(segment + 1U) +
                "_outlet_enthalpy_j_kg",
            .kind = solver::EquationVariableKind::algebraic,
            .nominal_scale = 1.5e6,
            .minimum = 1.0e4,
            .maximum = 3.0e6,
            .snapshot_required = true,
            .unit = "J/kg"});
    }
    for (std::size_t segment = 0U; segment < segments; ++segment) {
        descriptor_.variables.push_back({
            .id = "tube_wall_segment_" + std::to_string(segment + 1U) +
                "_temperature_k",
            .kind = solver::EquationVariableKind::differential,
            .nominal_scale = parameters_.nominal_wall_temperature_k,
            .minimum = parameters_.minimum_wall_temperature_k,
            .maximum = parameters_.maximum_wall_temperature_k,
            .snapshot_required = true,
            .unit = "K"});
    }
    descriptor_.equation_ids.push_back("primary_pressure_drop");
    for (std::size_t face = 0U; face <= segments; ++face) {
        descriptor_.equation_ids.push_back(
            "secondary_face_" + std::to_string(face + 1U) +
            "_momentum_balance");
    }
    for (std::size_t segment = 0U; segment < segments; ++segment) {
        descriptor_.equation_ids.push_back(
            "secondary_segment_" + std::to_string(segment + 1U) +
            "_mass_balance");
    }
    for (std::size_t segment = 0U; segment < segments; ++segment) {
        descriptor_.equation_ids.push_back(
            "secondary_segment_" + std::to_string(segment + 1U) +
            "_energy_balance");
    }
    for (std::size_t segment = 0U; segment < segments; ++segment) {
        descriptor_.equation_ids.push_back(
            "primary_segment_" + std::to_string(segment + 1U) +
            "_energy_balance");
    }
    for (std::size_t segment = 0U; segment < segments; ++segment) {
        descriptor_.equation_ids.push_back(
            "tube_wall_segment_" + std::to_string(segment + 1U) +
            "_energy_balance");
    }
    descriptor_.control_measurements = {
        {
            .id = "steam_outlet_temperature_k",
            .minimum = 273.15,
            .maximum = 1073.15,
            .unit = "K",
        },
        {
            .id = "steam_outlet_vapor_mass_fraction",
            .minimum = 0.0,
            .maximum = 1.0,
            .unit = "1",
        },
        {
            .id = "feedwater_mass_flow_kg_s",
            .minimum = 0.0,
            .maximum = parameters_.maximum_secondary_mass_flow_kg_s,
            .unit = "kg/s",
        },
        {
            .id = "steam_mass_flow_kg_s",
            .minimum = 0.0,
            .maximum = parameters_.maximum_secondary_mass_flow_kg_s,
            .unit = "kg/s",
        },
    };
    solver::EquationBlockInternalSolvePartition partition;
    partition.variable_indices.resize(descriptor_.variables.size());
    partition.equation_indices.resize(descriptor_.equation_count);
    std::iota(
        partition.variable_indices.begin(), partition.variable_indices.end(), 0U);
    std::iota(
        partition.equation_indices.begin(), partition.equation_indices.end(), 0U);
    partition.static_condensation_trial_enabled = true;
    descriptor_.internal_solve_partition = std::move(partition);
}

const solver::EquationBlockDescriptor&
OnceThroughSteamGeneratorEquationBlockDefinition::descriptor()
    const noexcept {
    return descriptor_;
}

double OnceThroughSteamGeneratorEquationBlockDefinition::control_measurement(
    const std::size_t measurement_index,
    const core::ModelState& committed) const {
    const auto value = evaluate_once_through_steam_generator(
        parameters_, committed, committed, 0.02);
    switch (measurement_index) {
    case 0U:
        return value.steam_temperature_k;
    case 1U:
        return value.steam_vapor_mass_fraction;
    case 2U:
        return value.feedwater_mass_flow_kg_s;
    case 3U:
        return value.steam_mass_flow_kg_s;
    default:
        throw std::out_of_range(
            "once-through steam-generator control measurement index is invalid");
    }
}

void OnceThroughSteamGeneratorEquationBlockDefinition::append_sparsity(
    const solver::EquationBlockLocation location,
    const solver::DofLayout& layout,
    std::vector<solver::SparseEntry>& entries) const {
    const std::size_t coordinate_count =
        once_through_steam_generator_external_coordinate_count +
        descriptor_.variables.size();
    std::array<std::size_t,
        maximum_once_through_steam_generator_coordinates> columns{};
    columns[primary_inlet_pressure] =
        endpoint_pressure_column(parameters_.primary_in, layout);
    columns[primary_inlet_enthalpy] =
        endpoint_liquid_enthalpy_column(parameters_.primary_in, layout);
    columns[primary_outlet_pressure] =
        endpoint_pressure_column(parameters_.primary_out, layout);
    columns[feedwater_inlet_pressure] =
        endpoint_pressure_column(parameters_.feedwater_in, layout);
    columns[feedwater_inlet_enthalpy] =
        endpoint_liquid_enthalpy_column(parameters_.feedwater_in, layout);
    columns[steam_outlet_pressure] =
        endpoint_pressure_column(parameters_.steam_out, layout);
    for (std::size_t coordinate =
             once_through_steam_generator_external_coordinate_count;
         coordinate < coordinate_count; ++coordinate) {
        columns[coordinate] = location.global_variable_begin + coordinate -
            once_through_steam_generator_external_coordinate_count;
    }
    for (std::size_t row = 0U; row < descriptor_.equation_count; ++row) {
        for (std::size_t column = 0U; column < coordinate_count; ++column) {
            entries.push_back({
                location.global_equation_begin + row, columns[column]});
        }
    }
    const std::array<TwoPhaseFluidEndpoint, 4U> endpoints{
        parameters_.primary_in, parameters_.primary_out,
        parameters_.feedwater_in, parameters_.steam_out};
    for (const TwoPhaseFluidEndpoint& endpoint : endpoints) {
        const auto rows = endpoint_rows(endpoint, layout);
        for (const std::size_t row : rows) {
            for (std::size_t column = 0U; column < coordinate_count; ++column) {
                entries.push_back({row, columns[column]});
            }
        }
    }
}

std::unique_ptr<solver::CompiledEquationBlock>
OnceThroughSteamGeneratorEquationBlockDefinition::compile(
    const solver::EquationBlockLocation location,
    const solver::CscPattern& pattern) const {
    return std::make_unique<CompiledOnceThroughSteamGeneratorBlock>(
        parameters_, descriptor_, location, pattern);
}

std::shared_ptr<const solver::EquationBlockDefinition>
make_once_through_steam_generator_equation_block(
    OnceThroughSteamGeneratorParameters parameters) {
    return std::make_shared<OnceThroughSteamGeneratorEquationBlockDefinition>(
        std::move(parameters));
}

}  // namespace pts::devices
