#include "pts/thermo/seuif97_backend.hpp"

#include <seuif97.h>

#include <algorithm>
#include <array>
#include <cmath>
#include <optional>
#include <stdexcept>
#include <string>

namespace pts::thermo {
namespace {

constexpr double pascal_to_megapascal = 1.0e-6;
constexpr double kelvin_to_celsius_offset = 273.15;
constexpr double joule_to_kilojoule = 1.0e-3;
constexpr double kilojoule_to_joule = 1000.0;

constexpr int output_temperature = 1;
constexpr int output_density = 2;
constexpr int output_specific_volume = 3;
constexpr int output_specific_enthalpy = 4;
constexpr int output_specific_entropy = 5;
constexpr int output_specific_internal_energy = 7;
constexpr int output_specific_heat_cp = 8;
constexpr int output_speed_of_sound = 10;
constexpr int output_region = 16;
constexpr int output_joule_thomson_coefficient = 23;
constexpr int output_dynamic_viscosity = 24;
constexpr int output_thermal_conductivity = 26;

constexpr std::array supported_input_pairs{
    PropertyInputPair::pressure_temperature,
    PropertyInputPair::pressure_specific_enthalpy,
};

constexpr std::array supported_quantities{
    PropertyQuantity::pressure,
    PropertyQuantity::temperature,
    PropertyQuantity::density,
    PropertyQuantity::specific_volume,
    PropertyQuantity::specific_enthalpy,
    PropertyQuantity::specific_entropy,
    PropertyQuantity::specific_internal_energy,
    PropertyQuantity::specific_heat_cp,
    PropertyQuantity::speed_of_sound,
    PropertyQuantity::dynamic_viscosity,
    PropertyQuantity::thermal_conductivity,
    PropertyQuantity::prandtl_number,
    PropertyQuantity::region,
};

constexpr PropertyBackendCapabilities seuif97_capabilities{
    .backend_id = "seuif97_c_1_2_2",
    .medium_id = "water_steam",
    .input_pairs = supported_input_pairs,
    .quantities = supported_quantities,
    .validity_envelope = {
        .minimum_pressure_pa = 611.212677444,
        .maximum_pressure_pa = 100.0e6,
        .minimum_temperature_k = 273.15,
        .maximum_temperature_k = 2273.15,
        .minimum_specific_enthalpy_j_kg = 0.0,
        .maximum_specific_enthalpy_j_kg = 7.37699e6,
        .rectangular = false,
    },
};

void require_finite_positive(const double value, const char* const name) {
    if (!std::isfinite(value) || value <= 0.0) {
        throw std::runtime_error(
            std::string("SEUIF97 returned invalid ") + name);
    }
}

template <typename NativeEvaluator>
PropertyResult evaluate_native_state(
    const double pressure_pa,
    NativeEvaluator&& evaluate_native) {
    const double region_value = evaluate_native(output_region);
    PropertyResult result{
        .region = static_cast<int>(std::lround(region_value)),
        .pressure_pa = pressure_pa,
        .temperature_k =
            evaluate_native(output_temperature) + kelvin_to_celsius_offset,
        .density_kg_m3 = evaluate_native(output_density),
        .specific_volume_m3_kg =
            evaluate_native(output_specific_volume),
        .specific_enthalpy_j_kg =
            evaluate_native(output_specific_enthalpy) * kilojoule_to_joule,
        .specific_entropy_j_kg_k =
            evaluate_native(output_specific_entropy) * kilojoule_to_joule,
        .specific_internal_energy_j_kg =
            evaluate_native(output_specific_internal_energy) *
            kilojoule_to_joule,
        .specific_heat_cp_j_kg_k =
            evaluate_native(output_specific_heat_cp) * kilojoule_to_joule,
        .speed_of_sound_m_s = evaluate_native(output_speed_of_sound),
        .dynamic_viscosity_pa_s =
            evaluate_native(output_dynamic_viscosity),
        .thermal_conductivity_w_m_k =
            evaluate_native(output_thermal_conductivity),
    };
    result.prandtl_number =
        result.specific_heat_cp_j_kg_k * result.dynamic_viscosity_pa_s /
        result.thermal_conductivity_w_m_k;
    if (!std::isfinite(region_value) || result.region < 1 || result.region > 5) {
        throw std::out_of_range("SEUIF97 state is outside the supported domain");
    }
    require_finite_positive(result.pressure_pa, "pressure");
    require_finite_positive(result.temperature_k, "temperature");
    require_finite_positive(result.density_kg_m3, "density");
    require_finite_positive(result.specific_volume_m3_kg, "specific volume");
    if (!std::isfinite(result.specific_enthalpy_j_kg) ||
        !std::isfinite(result.specific_entropy_j_kg_k) ||
        !std::isfinite(result.specific_internal_energy_j_kg)) {
        throw std::runtime_error(
            "SEUIF97 returned invalid specific energy or entropy");
    }
    require_finite_positive(result.specific_heat_cp_j_kg_k, "specific heat");
    require_finite_positive(result.speed_of_sound_m_s, "speed of sound");
    require_finite_positive(result.dynamic_viscosity_pa_s, "dynamic viscosity");
    require_finite_positive(
        result.thermal_conductivity_w_m_k, "thermal conductivity");
    require_finite_positive(result.prandtl_number, "Prandtl number");
    return result;
}

struct DerivativeCoordinateStates {
    double coordinate{};
    double lower{};
    double upper{};
    std::optional<PropertyResult> lower_state;
    std::optional<PropertyResult> upper_state;
};

struct PressureEnthalpyDerivativeStencil {
    PropertyResult center;
    DerivativeCoordinateStates pressure;
    DerivativeCoordinateStates enthalpy;
};

PressureEnthalpyDerivativeStencil make_derivative_stencil(
    const Seuif97Backend& backend,
    const PressureEnthalpyPoint point) {
    const auto& envelope = backend.capabilities().validity_envelope;
    const auto coordinate_states = [&](const bool pressure_coordinate,
                                       const double coordinate,
                                       const double minimum,
                                       const double maximum) {
        const double step = std::max(std::abs(coordinate) * 1.0e-6, 1.0e-3);
        DerivativeCoordinateStates value{
            .coordinate = coordinate,
            .lower = std::max(minimum, coordinate - step),
            .upper = std::min(maximum, coordinate + step),
        };
        if (value.lower < coordinate) {
            try {
                value.lower_state = pressure_coordinate
                    ? backend.evaluate(PressureEnthalpyPoint{
                          value.lower, point.specific_enthalpy_j_kg})
                    : backend.evaluate(PressureEnthalpyPoint{
                          point.pressure_pa, value.lower});
            } catch (const std::exception&) {
            }
        }
        if (value.upper > coordinate) {
            try {
                value.upper_state = pressure_coordinate
                    ? backend.evaluate(PressureEnthalpyPoint{
                          value.upper, point.specific_enthalpy_j_kg})
                    : backend.evaluate(PressureEnthalpyPoint{
                          point.pressure_pa, value.upper});
            } catch (const std::exception&) {
            }
        }
        return value;
    };
    return {
        .center = backend.evaluate(point),
        .pressure = coordinate_states(
            true,
            point.pressure_pa,
            envelope.minimum_pressure_pa,
            envelope.maximum_pressure_pa),
        .enthalpy = coordinate_states(
            false,
            point.specific_enthalpy_j_kg,
            envelope.minimum_specific_enthalpy_j_kg,
            envelope.maximum_specific_enthalpy_j_kg),
    };
}

double stencil_derivative(
    const DerivativeCoordinateStates& states,
    const PropertyResult& center,
    const auto value_of) {
    if (states.lower_state.has_value() && states.upper_state.has_value()) {
        return (value_of(*states.upper_state) -
                value_of(*states.lower_state)) /
            (states.upper - states.lower);
    }
    if (states.upper_state.has_value()) {
        return (value_of(*states.upper_state) - value_of(center)) /
            (states.upper - states.coordinate);
    }
    if (states.lower_state.has_value()) {
        return (value_of(center) - value_of(*states.lower_state)) /
            (states.coordinate - states.lower);
    }
    throw std::out_of_range(
        "SEUIF97 cannot evaluate a local pressure-enthalpy derivative");
}

std::array<double, 2U> temperature_derivatives(
    const PressureEnthalpyPoint point,
    const PropertyResult& center) {
    const double pressure_mpa = point.pressure_pa * pascal_to_megapascal;
    const double enthalpy_kj_kg =
        point.specific_enthalpy_j_kg * joule_to_kilojoule;
    const std::array result{
        ph(
            pressure_mpa,
            enthalpy_kj_kg,
            output_joule_thomson_coefficient) * pascal_to_megapascal,
        1.0 / center.specific_heat_cp_j_kg_k,
    };
    if (!std::isfinite(result[0U]) || !std::isfinite(result[1U]) ||
        result[1U] <= 0.0) {
        throw std::runtime_error(
            "SEUIF97 returned invalid pressure-enthalpy temperature "
            "derivatives");
    }
    return result;
}

}  // namespace

std::string_view Seuif97Backend::id() const noexcept {
    return seuif97_capabilities.backend_id;
}

const PropertyBackendCapabilities& Seuif97Backend::capabilities()
    const noexcept {
    return seuif97_backend_capabilities();
}

const PropertyBackendCapabilities& seuif97_backend_capabilities() noexcept {
    return seuif97_capabilities;
}

PropertyResult Seuif97Backend::evaluate(const PressureTemperaturePoint point) const {
    if (!std::isfinite(point.pressure_pa) || !std::isfinite(point.temperature_k) ||
        point.pressure_pa <= 0.0 || point.temperature_k <= 0.0) {
        throw std::invalid_argument("SEUIF97 requires finite positive SI inputs");
    }

    const double pressure_mpa = point.pressure_pa * pascal_to_megapascal;
    const double temperature_c =
        point.temperature_k - kelvin_to_celsius_offset;
    return evaluate_native_state(
        point.pressure_pa,
        [pressure_mpa, temperature_c](const int output) {
            return pt(pressure_mpa, temperature_c, output);
        });
}

PropertyResult Seuif97Backend::evaluate(const PressureEnthalpyPoint point) const {
    if (!std::isfinite(point.pressure_pa) ||
        !std::isfinite(point.specific_enthalpy_j_kg) ||
        point.pressure_pa <= 0.0 || point.specific_enthalpy_j_kg <= 0.0) {
        throw std::invalid_argument("SEUIF97 requires finite positive SI inputs");
    }

    const double pressure_mpa = point.pressure_pa * pascal_to_megapascal;
    const double enthalpy_kj_kg =
        point.specific_enthalpy_j_kg * joule_to_kilojoule;
    return evaluate_native_state(
        point.pressure_pa,
        [pressure_mpa, enthalpy_kj_kg](const int output) {
            return ph(pressure_mpa, enthalpy_kj_kg, output);
        });
}

PressureEnthalpyPropertyDerivatives
Seuif97Backend::evaluate_with_derivatives(
    const PressureEnthalpyPoint point) const {
    const PressureEnthalpyDerivativeStencil stencil =
        make_derivative_stencil(*this, point);
    const auto temperature = temperature_derivatives(point, stencil.center);
    const auto density = [](const PropertyResult& state) {
        return state.density_kg_m3;
    };
    const auto internal_energy = [](const PropertyResult& state) {
        return state.specific_internal_energy_j_kg;
    };
    const auto entropy = [](const PropertyResult& state) {
        return state.specific_entropy_j_kg_k;
    };
    return {
        .state = stencil.center,
        .d_temperature_d_pressure_at_enthalpy = temperature[0U],
        .d_temperature_d_enthalpy_at_pressure = temperature[1U],
        .d_density_d_pressure_at_enthalpy = stencil_derivative(
            stencil.pressure, stencil.center, density),
        .d_density_d_enthalpy_at_pressure = stencil_derivative(
            stencil.enthalpy, stencil.center, density),
        .d_internal_energy_d_pressure_at_enthalpy = stencil_derivative(
            stencil.pressure, stencil.center, internal_energy),
        .d_internal_energy_d_enthalpy_at_pressure = stencil_derivative(
            stencil.enthalpy, stencil.center, internal_energy),
        .d_entropy_d_pressure_at_enthalpy = stencil_derivative(
            stencil.pressure, stencil.center, entropy),
        .d_entropy_d_enthalpy_at_pressure = stencil_derivative(
            stencil.enthalpy, stencil.center, entropy),
    };
}

PressureEnthalpyTemperatureDerivatives
Seuif97Backend::evaluate_temperature_with_derivatives(
    const PressureEnthalpyPoint point) const {
    if (!std::isfinite(point.pressure_pa) ||
        !std::isfinite(point.specific_enthalpy_j_kg) ||
        point.pressure_pa <= 0.0 || point.specific_enthalpy_j_kg <= 0.0) {
        throw std::invalid_argument(
            "SEUIF97 requires finite positive SI inputs");
    }

    const double pressure_mpa = point.pressure_pa * pascal_to_megapascal;
    const double enthalpy_kj_kg =
        point.specific_enthalpy_j_kg * joule_to_kilojoule;
    const double region_value = ph(
        pressure_mpa, enthalpy_kj_kg, output_region);
    const int region = static_cast<int>(std::lround(region_value));
    if (!std::isfinite(region_value) || region < 1 || region > 5) {
        throw std::out_of_range(
            "SEUIF97 state is outside the supported domain");
    }

    const double temperature_k = ph(
        pressure_mpa, enthalpy_kj_kg, output_temperature) +
        kelvin_to_celsius_offset;
    const double specific_heat_cp_j_kg_k = ph(
        pressure_mpa, enthalpy_kj_kg, output_specific_heat_cp) *
        kilojoule_to_joule;
    // SEUIF97 exposes the Joule-Thomson coefficient directly, and the
    // thermodynamic identity (dT/dh)_p = 1/cp supplies the other derivative.
    // Querying these scalars avoids constructing four neighboring complete
    // states for callers that need only T(p,h) and its two derivatives.
    const double d_temperature_d_pressure_at_enthalpy = ph(
        pressure_mpa,
        enthalpy_kj_kg,
        output_joule_thomson_coefficient) * pascal_to_megapascal;
    const double d_temperature_d_enthalpy_at_pressure =
        1.0 / specific_heat_cp_j_kg_k;

    require_finite_positive(temperature_k, "temperature");
    require_finite_positive(
        specific_heat_cp_j_kg_k, "specific heat");
    if (!std::isfinite(d_temperature_d_pressure_at_enthalpy) ||
        !std::isfinite(d_temperature_d_enthalpy_at_pressure) ||
        d_temperature_d_enthalpy_at_pressure <= 0.0) {
        throw std::runtime_error(
            "SEUIF97 returned invalid pressure-enthalpy temperature "
            "derivatives");
    }
    return {
        .temperature_k = temperature_k,
        .d_temperature_d_pressure_at_enthalpy =
            d_temperature_d_pressure_at_enthalpy,
        .d_temperature_d_enthalpy_at_pressure =
            d_temperature_d_enthalpy_at_pressure,
    };
}

PressureEnthalpyTransportDerivatives
Seuif97Backend::evaluate_transport_with_derivatives(
    const PressureEnthalpyPoint point) const {
    if (!std::isfinite(point.pressure_pa) ||
        !std::isfinite(point.specific_enthalpy_j_kg) ||
        point.pressure_pa <= 0.0 || point.specific_enthalpy_j_kg <= 0.0) {
        throw std::invalid_argument(
            "SEUIF97 requires finite positive SI inputs");
    }

    struct NativeTransportState {
        int region{};
        double dynamic_viscosity_pa_s{};
        double thermal_conductivity_w_m_k{};
        double specific_heat_cp_j_kg_k{};
    };
    const auto evaluate_transport = [](
        const PressureEnthalpyPoint sample) {
        const double pressure_mpa =
            sample.pressure_pa * pascal_to_megapascal;
        const double enthalpy_kj_kg =
            sample.specific_enthalpy_j_kg * joule_to_kilojoule;
        const double region_value = ph(
            pressure_mpa, enthalpy_kj_kg, output_region);
        const int region = static_cast<int>(std::lround(region_value));
        if (!std::isfinite(region_value) || region < 1 || region > 5) {
            throw std::out_of_range(
                "SEUIF97 state is outside the supported domain");
        }
        NativeTransportState value{
            .region = region,
            .dynamic_viscosity_pa_s = ph(
                pressure_mpa,
                enthalpy_kj_kg,
                output_dynamic_viscosity),
            .thermal_conductivity_w_m_k = ph(
                pressure_mpa,
                enthalpy_kj_kg,
                output_thermal_conductivity),
            .specific_heat_cp_j_kg_k = ph(
                pressure_mpa,
                enthalpy_kj_kg,
                output_specific_heat_cp) * kilojoule_to_joule,
        };
        require_finite_positive(
            value.dynamic_viscosity_pa_s, "dynamic viscosity");
        require_finite_positive(
            value.thermal_conductivity_w_m_k, "thermal conductivity");
        require_finite_positive(
            value.specific_heat_cp_j_kg_k, "specific heat");
        return value;
    };

    struct TransportCoordinateStates {
        double coordinate{};
        double lower{};
        double upper{};
        std::optional<NativeTransportState> lower_state;
        std::optional<NativeTransportState> upper_state;
    };
    const auto coordinate_states = [&] (
        const bool pressure_coordinate,
        const double coordinate,
        const double minimum,
        const double maximum) {
        const double step = std::max(
            std::abs(coordinate) * 1.0e-6, 1.0e-3);
        TransportCoordinateStates value{
            .coordinate = coordinate,
            .lower = std::max(minimum, coordinate - step),
            .upper = std::min(maximum, coordinate + step),
        };
        if (value.lower < coordinate) {
            try {
                value.lower_state = evaluate_transport(
                    pressure_coordinate
                        ? PressureEnthalpyPoint{
                              value.lower,
                              point.specific_enthalpy_j_kg}
                        : PressureEnthalpyPoint{
                              point.pressure_pa,
                              value.lower});
            } catch (const std::exception&) {
            }
        }
        if (value.upper > coordinate) {
            try {
                value.upper_state = evaluate_transport(
                    pressure_coordinate
                        ? PressureEnthalpyPoint{
                              value.upper,
                              point.specific_enthalpy_j_kg}
                        : PressureEnthalpyPoint{
                              point.pressure_pa,
                              value.upper});
            } catch (const std::exception&) {
            }
        }
        return value;
    };
    const auto derivative = [](
        const TransportCoordinateStates& states,
        const NativeTransportState& center,
        const auto value_of) {
        if (states.lower_state.has_value() &&
            states.upper_state.has_value()) {
            return (value_of(*states.upper_state) -
                    value_of(*states.lower_state)) /
                (states.upper - states.lower);
        }
        if (states.upper_state.has_value()) {
            return (value_of(*states.upper_state) - value_of(center)) /
                (states.upper - states.coordinate);
        }
        if (states.lower_state.has_value()) {
            return (value_of(center) - value_of(*states.lower_state)) /
                (states.coordinate - states.lower);
        }
        throw std::out_of_range(
            "SEUIF97 cannot evaluate a local pressure-enthalpy transport "
            "derivative");
    };

    const NativeTransportState center = evaluate_transport(point);
    const auto& envelope = capabilities().validity_envelope;
    const TransportCoordinateStates pressure_states = coordinate_states(
        true,
        point.pressure_pa,
        envelope.minimum_pressure_pa,
        envelope.maximum_pressure_pa);
    const TransportCoordinateStates enthalpy_states = coordinate_states(
        false,
        point.specific_enthalpy_j_kg,
        envelope.minimum_specific_enthalpy_j_kg,
        envelope.maximum_specific_enthalpy_j_kg);

    const double pressure_mpa = point.pressure_pa * pascal_to_megapascal;
    const double enthalpy_kj_kg =
        point.specific_enthalpy_j_kg * joule_to_kilojoule;
    const double temperature_k = ph(
        pressure_mpa, enthalpy_kj_kg, output_temperature) +
        kelvin_to_celsius_offset;
    const double d_temperature_d_pressure_at_enthalpy = ph(
        pressure_mpa,
        enthalpy_kj_kg,
        output_joule_thomson_coefficient) * pascal_to_megapascal;
    const double d_temperature_d_enthalpy_at_pressure =
        1.0 / center.specific_heat_cp_j_kg_k;
    require_finite_positive(temperature_k, "temperature");
    if (!std::isfinite(d_temperature_d_pressure_at_enthalpy) ||
        !std::isfinite(d_temperature_d_enthalpy_at_pressure) ||
        d_temperature_d_enthalpy_at_pressure <= 0.0) {
        throw std::runtime_error(
            "SEUIF97 returned invalid pressure-enthalpy temperature "
            "derivatives");
    }

    const auto viscosity = [](const NativeTransportState& state) {
        return state.dynamic_viscosity_pa_s;
    };
    const auto conductivity = [](const NativeTransportState& state) {
        return state.thermal_conductivity_w_m_k;
    };
    const auto specific_heat = [](const NativeTransportState& state) {
        return state.specific_heat_cp_j_kg_k;
    };
    PropertyResult state{
        .region = center.region,
        .pressure_pa = point.pressure_pa,
        .temperature_k = temperature_k,
        .specific_enthalpy_j_kg = point.specific_enthalpy_j_kg,
        .specific_heat_cp_j_kg_k = center.specific_heat_cp_j_kg_k,
        .dynamic_viscosity_pa_s = center.dynamic_viscosity_pa_s,
        .thermal_conductivity_w_m_k = center.thermal_conductivity_w_m_k,
    };
    state.prandtl_number =
        state.specific_heat_cp_j_kg_k * state.dynamic_viscosity_pa_s /
        state.thermal_conductivity_w_m_k;
    return {
        .state = state,
        .d_temperature_d_pressure_at_enthalpy =
            d_temperature_d_pressure_at_enthalpy,
        .d_temperature_d_enthalpy_at_pressure =
            d_temperature_d_enthalpy_at_pressure,
        .d_viscosity_d_pressure_at_enthalpy = derivative(
            pressure_states, center, viscosity),
        .d_viscosity_d_enthalpy_at_pressure = derivative(
            enthalpy_states, center, viscosity),
        .d_conductivity_d_pressure_at_enthalpy = derivative(
            pressure_states, center, conductivity),
        .d_conductivity_d_enthalpy_at_pressure = derivative(
            enthalpy_states, center, conductivity),
        .d_specific_heat_cp_d_pressure_at_enthalpy = derivative(
            pressure_states, center, specific_heat),
        .d_specific_heat_cp_d_enthalpy_at_pressure = derivative(
            enthalpy_states, center, specific_heat),
    };
}

}  // namespace pts::thermo
