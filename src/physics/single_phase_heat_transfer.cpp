#include "pts/physics/single_phase_heat_transfer.hpp"

#include <algorithm>
#include <array>
#include <cmath>
#include <stdexcept>

namespace pts::physics {
namespace {

constexpr std::size_t mass_flow_derivative = 0U;
constexpr std::size_t pressure_derivative = 1U;
constexpr std::size_t enthalpy_derivative = 2U;

struct Dual {
    double value{};
    std::array<double, 3U> derivative{};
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

Dual logarithm(const Dual& value) {
    Dual result{.value = std::log(value.value)};
    for (std::size_t index = 0U; index < result.derivative.size(); ++index) {
        result.derivative[index] =
            value.derivative[index] / value.value;
    }
    return result;
}

Dual square_root(const Dual& value) {
    Dual result{.value = std::sqrt(value.value)};
    for (std::size_t index = 0U; index < result.derivative.size(); ++index) {
        result.derivative[index] =
            0.5 * value.derivative[index] / result.value;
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

bool positive_finite(const double value) {
    return std::isfinite(value) && value > 0.0;
}

void validate_transport(const SinglePhaseTransportState& state) {
    if (!positive_finite(state.dynamic_viscosity_pa_s) ||
        !positive_finite(state.thermal_conductivity_w_m_k) ||
        !positive_finite(state.specific_heat_cp_j_kg_k)) {
        throw std::invalid_argument(
            "single-phase heat-transfer transport state is invalid");
    }
}

Dual nusselt_number(const Dual& reynolds, const Dual& prandtl) {
    const Dual laminar = constant(3.66);
    if (reynolds.value <= 2300.0) {
        return laminar;
    }

    // Gnielinski forced-convection correlation for smooth internal flow.
    // It is blended with the fully developed laminar limit from Re=2300 to
    // Re=3000 to avoid a discontinuity in both residuals and the Jacobian.
    const Dual friction = constant(1.0) /
        power(constant(0.79) * logarithm(reynolds) - constant(1.64), 2.0);
    const Dual turbulent =
        (friction / constant(8.0)) *
        (reynolds - constant(1000.0)) * prandtl /
        (constant(1.0) + constant(12.7) *
             square_root(friction / constant(8.0)) *
             (power(prandtl, 2.0 / 3.0) - constant(1.0)));
    if (reynolds.value >= 3000.0) {
        return turbulent;
    }

    const Dual fraction =
        (reynolds - constant(2300.0)) / constant(700.0);
    const Dual blend = fraction * fraction *
        (constant(3.0) - constant(2.0) * fraction);
    return laminar + blend * (turbulent - laminar);
}

Dual make_transport_dual(
    const double value,
    const double d_pressure,
    const double d_enthalpy) {
    Dual result{.value = value};
    result.derivative[pressure_derivative] = d_pressure;
    result.derivative[enthalpy_derivative] = d_enthalpy;
    return result;
}

struct DimensionlessState {
    Dual reynolds;
    Dual prandtl;
    Dual nusselt;
    Dual convection_scale;
};

DimensionlessState evaluate_dimensionless(
    const double mass_flow_kg_s,
    const SinglePhaseTransportState& transport,
    const SinglePhaseForcedConvectionParameters& parameters,
    const bool include_derivatives) {
    Dual mass_flow{.value = mass_flow_kg_s};
    if (include_derivatives) {
        mass_flow.derivative[mass_flow_derivative] = 1.0;
    }
    const Dual viscosity = include_derivatives
        ? make_transport_dual(
              transport.dynamic_viscosity_pa_s,
              transport.d_viscosity_d_pressure_at_enthalpy,
              transport.d_viscosity_d_enthalpy_at_pressure)
        : constant(transport.dynamic_viscosity_pa_s);
    const Dual conductivity = include_derivatives
        ? make_transport_dual(
              transport.thermal_conductivity_w_m_k,
              transport.d_conductivity_d_pressure_at_enthalpy,
              transport.d_conductivity_d_enthalpy_at_pressure)
        : constant(transport.thermal_conductivity_w_m_k);
    const Dual specific_heat = include_derivatives
        ? make_transport_dual(
              transport.specific_heat_cp_j_kg_k,
              transport.d_specific_heat_cp_d_pressure_at_enthalpy,
              transport.d_specific_heat_cp_d_enthalpy_at_pressure)
        : constant(transport.specific_heat_cp_j_kg_k);

    const Dual reynolds = mass_flow *
        constant(parameters.hydraulic_diameter_m) /
        (constant(parameters.flow_area_m2) * viscosity);
    const Dual prandtl = specific_heat * viscosity / conductivity;
    const Dual nusselt = nusselt_number(reynolds, prandtl);
    return {
        .reynolds = reynolds,
        .prandtl = prandtl,
        .nusselt = nusselt,
        .convection_scale = nusselt * conductivity,
    };
}

}  // namespace

SinglePhaseForcedConvectionEvaluation
evaluate_single_phase_forced_convection(
    const SinglePhaseForcedConvectionParameters& parameters,
    const double mass_flow_kg_s,
    const SinglePhaseTransportState& current,
    const SinglePhaseTransportState& reference) {
    if (!positive_finite(parameters.design_mass_flow_kg_s) ||
        !positive_finite(parameters.flow_area_m2) ||
        !positive_finite(parameters.hydraulic_diameter_m) ||
        !positive_finite(parameters.minimum_multiplier) ||
        !positive_finite(parameters.maximum_multiplier) ||
        parameters.minimum_multiplier > parameters.maximum_multiplier ||
        !positive_finite(mass_flow_kg_s)) {
        throw std::invalid_argument(
            "single-phase forced-convection parameters are invalid");
    }
    validate_transport(current);
    validate_transport(reference);

    const DimensionlessState actual = evaluate_dimensionless(
        mass_flow_kg_s, current, parameters, true);
    const DimensionlessState design = evaluate_dimensionless(
        parameters.design_mass_flow_kg_s, reference, parameters, false);
    Dual multiplier =
        actual.convection_scale / design.convection_scale;
    bool limited = false;
    if (multiplier.value < parameters.minimum_multiplier) {
        multiplier = constant(parameters.minimum_multiplier);
        limited = true;
    } else if (multiplier.value > parameters.maximum_multiplier) {
        multiplier = constant(parameters.maximum_multiplier);
        limited = true;
    }
    return {
        .reynolds_number = actual.reynolds.value,
        .prandtl_number = actual.prandtl.value,
        .nusselt_number = actual.nusselt.value,
        .conductance_multiplier = multiplier.value,
        .d_multiplier_d_mass_flow =
            multiplier.derivative[mass_flow_derivative],
        .d_multiplier_d_pressure_at_enthalpy =
            multiplier.derivative[pressure_derivative],
        .d_multiplier_d_enthalpy_at_pressure =
            multiplier.derivative[enthalpy_derivative],
        .multiplier_limited = limited,
    };
}

}  // namespace pts::physics
