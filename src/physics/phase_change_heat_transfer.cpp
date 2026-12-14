#include "pts/physics/phase_change_heat_transfer.hpp"

#include <algorithm>
#include <array>
#include <cmath>
#include <optional>
#include <stdexcept>

namespace pts::physics {
namespace {

constexpr std::size_t pressure_derivative = 0U;
constexpr std::size_t wall_temperature_derivative = 1U;

struct Dual {
    double value{};
    std::array<double, 2U> derivative{};
};

Dual constant(const double value) {
    return {.value = value};
}

Dual operator+(const Dual& left, const Dual& right) {
    Dual result{.value = left.value + right.value};
    for (std::size_t index = 0U; index < result.derivative.size(); ++index) {
        result.derivative[index] =
            left.derivative[index] + right.derivative[index];
    }
    return result;
}

Dual operator-(const Dual& left, const Dual& right) {
    Dual result{.value = left.value - right.value};
    for (std::size_t index = 0U; index < result.derivative.size(); ++index) {
        result.derivative[index] =
            left.derivative[index] - right.derivative[index];
    }
    return result;
}

Dual operator*(const Dual& left, const Dual& right) {
    Dual result{.value = left.value * right.value};
    for (std::size_t index = 0U; index < result.derivative.size(); ++index) {
        result.derivative[index] =
            left.derivative[index] * right.value +
            left.value * right.derivative[index];
    }
    return result;
}

Dual operator/(const Dual& left, const Dual& right) {
    Dual result{.value = left.value / right.value};
    const double denominator = right.value * right.value;
    for (std::size_t index = 0U; index < result.derivative.size(); ++index) {
        result.derivative[index] =
            (left.derivative[index] * right.value -
             left.value * right.derivative[index]) /
            denominator;
    }
    return result;
}

Dual power(const Dual& value, const double exponent) {
    Dual result{.value = std::pow(value.value, exponent)};
    const double scale = exponent *
        std::pow(value.value, exponent - 1.0);
    for (std::size_t index = 0U; index < result.derivative.size(); ++index) {
        result.derivative[index] = scale * value.derivative[index];
    }
    return result;
}

Dual square_root(const Dual& value) {
    return power(value, 0.5);
}

bool positive_finite(const double value) {
    return std::isfinite(value) && value > 0.0;
}

struct SaturatedTransportState {
    Dual saturation_temperature;
    Dual liquid_density;
    Dual vapor_density;
    Dual liquid_viscosity;
    Dual liquid_conductivity;
    Dual liquid_specific_heat;
    Dual latent_heat;
    Dual surface_tension;
};

Dual pressure_dual(const double value, const double derivative) {
    Dual result{.value = value};
    result.derivative[pressure_derivative] = derivative;
    return result;
}

SaturatedTransportState evaluate_saturated_transport(
    const thermo::PhasePropertyBackend& properties,
    const double pressure_pa,
    const bool include_derivatives) {
    const thermo::SaturationState saturation =
        properties.evaluate_saturation(pressure_pa);
    const thermo::PhaseState liquid = properties.evaluate({
        thermo::Phase::liquid,
        pressure_pa,
        saturation.liquid_enthalpy_j_kg});
    const thermo::PhaseState vapor = properties.evaluate({
        thermo::Phase::vapor,
        pressure_pa,
        saturation.vapor_enthalpy_j_kg});
    const auto along_saturation = [&] (
        const double partial_pressure,
        const double partial_enthalpy,
        const double saturation_enthalpy_derivative) {
        return include_derivatives
            ? partial_pressure +
                  partial_enthalpy * saturation_enthalpy_derivative
            : 0.0;
    };
    const double d_liquid_density = along_saturation(
        liquid.d_density_d_pressure,
        liquid.d_density_d_enthalpy,
        saturation.d_liquid_enthalpy_d_pressure);
    const double d_vapor_density = along_saturation(
        vapor.d_density_d_pressure,
        vapor.d_density_d_enthalpy,
        saturation.d_vapor_enthalpy_d_pressure);
    const double d_liquid_viscosity = along_saturation(
        liquid.d_viscosity_d_pressure,
        liquid.d_viscosity_d_enthalpy,
        saturation.d_liquid_enthalpy_d_pressure);
    const double d_liquid_conductivity = along_saturation(
        liquid.d_conductivity_d_pressure,
        liquid.d_conductivity_d_enthalpy,
        saturation.d_liquid_enthalpy_d_pressure);
    const double d_liquid_specific_heat = along_saturation(
        liquid.d_specific_heat_cp_d_pressure,
        liquid.d_specific_heat_cp_d_enthalpy,
        saturation.d_liquid_enthalpy_d_pressure);
    const double d_saturation_temperature = along_saturation(
        liquid.d_temperature_d_pressure,
        liquid.d_temperature_d_enthalpy,
        saturation.d_liquid_enthalpy_d_pressure);
    const double latent_heat = saturation.vapor_enthalpy_j_kg -
        saturation.liquid_enthalpy_j_kg;
    const double d_latent_heat = include_derivatives
        ? saturation.d_vapor_enthalpy_d_pressure -
              saturation.d_liquid_enthalpy_d_pressure
        : 0.0;
    const double d_surface_tension = include_derivatives
        ? saturation.d_surface_tension_d_pressure
        : 0.0;
    if (!positive_finite(liquid.density_kg_m3) ||
        !positive_finite(vapor.density_kg_m3) ||
        liquid.density_kg_m3 <= vapor.density_kg_m3 ||
        !positive_finite(liquid.dynamic_viscosity_pa_s) ||
        !positive_finite(liquid.thermal_conductivity_w_m_k) ||
        !positive_finite(liquid.specific_heat_cp_j_kg_k) ||
        !positive_finite(latent_heat) ||
        !positive_finite(saturation.surface_tension_n_m) ||
        !positive_finite(saturation.temperature_k)) {
        throw std::invalid_argument(
            "phase-change heat-transfer saturation state is invalid");
    }
    return {
        .saturation_temperature = pressure_dual(
            saturation.temperature_k, d_saturation_temperature),
        .liquid_density = pressure_dual(
            liquid.density_kg_m3, d_liquid_density),
        .vapor_density = pressure_dual(
            vapor.density_kg_m3, d_vapor_density),
        .liquid_viscosity = pressure_dual(
            liquid.dynamic_viscosity_pa_s, d_liquid_viscosity),
        .liquid_conductivity = pressure_dual(
            liquid.thermal_conductivity_w_m_k, d_liquid_conductivity),
        .liquid_specific_heat = pressure_dual(
            liquid.specific_heat_cp_j_kg_k, d_liquid_specific_heat),
        .latent_heat = pressure_dual(latent_heat, d_latent_heat),
        .surface_tension = pressure_dual(
            saturation.surface_tension_n_m, d_surface_tension),
    };
}

Dual driving_temperature_difference(
    const PhaseChangeHeatTransferParameters& parameters,
    const SaturatedTransportState& state,
    const double wall_temperature_k,
    const bool include_derivatives,
    bool& limited) {
    Dual wall = constant(wall_temperature_k);
    if (include_derivatives) {
        wall.derivative[wall_temperature_derivative] = 1.0;
    }
    Dual difference = parameters.model ==
            PhaseChangeHeatTransferModel::nusselt_film_condensation
        ? state.saturation_temperature - wall
        : wall - state.saturation_temperature;
    limited = difference.value < parameters.minimum_temperature_difference_k;
    if (limited) {
        difference = constant(parameters.minimum_temperature_difference_k);
    }
    return difference;
}

struct CorrelationScale {
    Dual value;
    Dual prandtl;
    Dual temperature_difference;
    Dual saturation_temperature;
    Dual latent_heat;
    bool temperature_difference_limited{};
};

CorrelationScale evaluate_scale_from_state(
    const PhaseChangeHeatTransferParameters& parameters,
    const SaturatedTransportState& state,
    const double wall_temperature_k,
    const bool include_derivatives) {
    bool temperature_difference_limited = false;
    const Dual temperature_difference = driving_temperature_difference(
        parameters, state, wall_temperature_k, include_derivatives,
        temperature_difference_limited);
    const Dual density_difference =
        state.liquid_density - state.vapor_density;
    const Dual prandtl = state.liquid_specific_heat *
        state.liquid_viscosity / state.liquid_conductivity;
    Dual scale;
    if (parameters.model ==
        PhaseChangeHeatTransferModel::nusselt_film_condensation) {
        // Nusselt laminar-film condensation on a horizontal tube. Gravity,
        // geometry and the 0.725 coefficient cancel in the design-point ratio.
        scale = power(
            state.liquid_density * density_difference *
                power(state.liquid_conductivity, 3.0) * state.latent_heat /
                (state.liquid_viscosity * temperature_difference),
            0.25);
    } else {
        // Rohsenow nucleate-pool-boiling conductance q''/DeltaT. Surface-fluid
        // and gravity constants cancel in the design-point ratio.
        scale = state.liquid_viscosity * state.latent_heat *
            square_root(density_difference / state.surface_tension) *
            power(
                state.liquid_specific_heat * temperature_difference /
                    state.latent_heat,
                3.0) /
            (temperature_difference *
             power(prandtl, 3.0 * parameters.boiling_prandtl_exponent));
    }
    if (!positive_finite(scale.value) || !positive_finite(prandtl.value)) {
        throw std::invalid_argument(
            "phase-change heat-transfer correlation is outside its domain");
    }
    return {
        .value = scale,
        .prandtl = prandtl,
        .temperature_difference = temperature_difference,
        .saturation_temperature = state.saturation_temperature,
        .latent_heat = state.latent_heat,
        .temperature_difference_limited = temperature_difference_limited,
    };
}

CorrelationScale evaluate_scale(
    const PhaseChangeHeatTransferParameters& parameters,
    const thermo::PhasePropertyBackend& properties,
    const double pressure_pa,
    const double wall_temperature_k,
    const bool include_derivatives) {
    return evaluate_scale_from_state(
        parameters,
        evaluate_saturated_transport(properties, pressure_pa, include_derivatives),
        wall_temperature_k,
        include_derivatives);
}

PhaseChangeHeatTransferEvaluation evaluate_from_pressure_states(
    const PhaseChangeHeatTransferParameters& parameters,
    const PhaseChangeHeatTransferReference& reference,
    const SaturatedTransportState& actual_state,
    const SaturatedTransportState* const lower_state,
    const SaturatedTransportState* const upper_state,
    const double lower_pressure_pa,
    const double upper_pressure_pa,
    const double wall_temperature_k) {
    const CorrelationScale actual = evaluate_scale_from_state(
        parameters, actual_state, wall_temperature_k, true);
    Dual multiplier = actual.value / constant(reference.scale);
    bool multiplier_limited = false;
    if (multiplier.value < parameters.minimum_multiplier) {
        multiplier = constant(parameters.minimum_multiplier);
        multiplier_limited = true;
    } else if (multiplier.value > parameters.maximum_multiplier) {
        multiplier = constant(parameters.maximum_multiplier);
        multiplier_limited = true;
    }

    double d_multiplier_d_pressure = 0.0;
    if (!multiplier_limited && lower_state != nullptr && upper_state != nullptr &&
        upper_pressure_pa > lower_pressure_pa) {
        const auto bounded_multiplier = [&](
                                            const SaturatedTransportState& state) {
            const CorrelationScale scale = evaluate_scale_from_state(
                parameters, state, wall_temperature_k, false);
            return std::clamp(
                scale.value.value / reference.scale,
                parameters.minimum_multiplier,
                parameters.maximum_multiplier);
        };
        d_multiplier_d_pressure =
            (bounded_multiplier(*upper_state) - bounded_multiplier(*lower_state)) /
            (upper_pressure_pa - lower_pressure_pa);
    }
    return {
        .saturation_temperature_k = actual.saturation_temperature.value,
        .driving_temperature_difference_k =
            actual.temperature_difference.value,
        .latent_heat_j_kg = actual.latent_heat.value,
        .liquid_prandtl_number = actual.prandtl.value,
        .conductance_multiplier = multiplier.value,
        .d_multiplier_d_pressure = d_multiplier_d_pressure,
        .d_multiplier_d_wall_temperature =
            multiplier.derivative[wall_temperature_derivative],
        .temperature_difference_limited =
            actual.temperature_difference_limited,
        .multiplier_limited = multiplier_limited,
    };
}

void validate_basic(const PhaseChangeHeatTransferParameters& parameters) {
    if (!positive_finite(parameters.reference_pressure_pa) ||
        !positive_finite(parameters.reference_wall_temperature_k) ||
        !std::isfinite(parameters.boiling_prandtl_exponent) ||
        parameters.boiling_prandtl_exponent < 0.0 ||
        parameters.boiling_prandtl_exponent > 2.0 ||
        !positive_finite(parameters.minimum_temperature_difference_k) ||
        !positive_finite(parameters.minimum_multiplier) ||
        !positive_finite(parameters.maximum_multiplier) ||
        parameters.minimum_multiplier > parameters.maximum_multiplier) {
        throw std::invalid_argument(
            "phase-change heat-transfer parameters are invalid");
    }
}

}  // namespace

void validate_phase_change_heat_transfer_parameters(
    const PhaseChangeHeatTransferParameters& parameters,
    const thermo::PhasePropertyBackend& properties) {
    static_cast<void>(prepare_phase_change_heat_transfer_reference(
        parameters, properties));
}

PhaseChangeHeatTransferReference
prepare_phase_change_heat_transfer_reference(
    const PhaseChangeHeatTransferParameters& parameters,
    const thermo::PhasePropertyBackend& properties) {
    validate_basic(parameters);
    const CorrelationScale reference = evaluate_scale(
        parameters, properties, parameters.reference_pressure_pa,
        parameters.reference_wall_temperature_k, false);
    if (reference.temperature_difference_limited) {
        throw std::invalid_argument(
            "phase-change heat-transfer reference temperature difference "
            "must exceed the configured minimum");
    }
    return {.scale = reference.value.value};
}

PhaseChangeHeatTransferEvaluation evaluate_phase_change_heat_transfer(
    const PhaseChangeHeatTransferParameters& parameters,
    const thermo::PhasePropertyBackend& properties,
    const double pressure_pa,
    const double wall_temperature_k) {
    const PhaseChangeHeatTransferReference reference =
        prepare_phase_change_heat_transfer_reference(parameters, properties);
    return evaluate_phase_change_heat_transfer(
        parameters, reference, properties, pressure_pa, wall_temperature_k);
}

PhaseChangeHeatTransferEvaluation evaluate_phase_change_heat_transfer(
    const PhaseChangeHeatTransferParameters& parameters,
    const PhaseChangeHeatTransferReference& reference,
    const thermo::PhasePropertyBackend& properties,
    const double pressure_pa,
    const double wall_temperature_k) {
    std::array<double, 1U> wall_temperatures{wall_temperature_k};
    std::array<PhaseChangeHeatTransferEvaluation, 1U> evaluations{};
    evaluate_phase_change_heat_transfer_batch(
        parameters,
        reference,
        properties,
        pressure_pa,
        wall_temperatures,
        evaluations);
    return evaluations.front();
}

void evaluate_phase_change_heat_transfer_batch(
    const PhaseChangeHeatTransferParameters& parameters,
    const PhaseChangeHeatTransferReference& reference,
    const thermo::PhasePropertyBackend& properties,
    const double pressure_pa,
    const std::span<const double> wall_temperatures_k,
    const std::span<PhaseChangeHeatTransferEvaluation> evaluations) {
    validate_basic(parameters);
    if (!positive_finite(pressure_pa) || !positive_finite(reference.scale) ||
        wall_temperatures_k.size() != evaluations.size()) {
        throw std::invalid_argument(
            "phase-change heat-transfer state is invalid");
    }
    for (const double wall_temperature_k : wall_temperatures_k) {
        if (!positive_finite(wall_temperature_k)) {
            throw std::invalid_argument(
                "phase-change heat-transfer state is invalid");
        }
    }
    if (wall_temperatures_k.empty()) {
        return;
    }

    const SaturatedTransportState actual_state = evaluate_saturated_transport(
        properties, pressure_pa, true);
    const double pressure_step = std::max(10.0, pressure_pa * 1.0e-6);
    const double lower_pressure = std::max(
        thermo::first_release_minimum_pressure_pa,
        pressure_pa - pressure_step);
    const double upper_pressure = std::min(
        thermo::first_release_maximum_pressure_pa,
        pressure_pa + pressure_step);
    std::optional<SaturatedTransportState> lower_state;
    std::optional<SaturatedTransportState> upper_state;
    if (upper_pressure > lower_pressure) {
        lower_state = evaluate_saturated_transport(
            properties, lower_pressure, false);
        upper_state = evaluate_saturated_transport(
            properties, upper_pressure, false);
    }
    for (std::size_t index = 0U; index < wall_temperatures_k.size(); ++index) {
        evaluations[index] = evaluate_from_pressure_states(
            parameters,
            reference,
            actual_state,
            lower_state.has_value() ? &*lower_state : nullptr,
            upper_state.has_value() ? &*upper_state : nullptr,
            lower_pressure,
            upper_pressure,
            wall_temperatures_k[index]);
    }
}

}  // namespace pts::physics
