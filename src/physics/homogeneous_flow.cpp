#include "pts/physics/homogeneous_flow.hpp"

#include "pts/physics/flow_domain.hpp"

#include <algorithm>
#include <array>
#include <cmath>
#include <stdexcept>
#include <string>

namespace pts::physics {
namespace {

constexpr std::size_t derivative_count = 9;
constexpr double standard_gravity_m_s2 = 9.80665;

struct Dual {
    double value{};
    std::array<double, derivative_count> derivative{};
};

Dual constant(const double value) {
    return Dual{.value = value};
}

Dual variable(const double value, const std::size_t index) {
    Dual result{.value = value};
    result.derivative.at(index) = 1.0;
    return result;
}

Dual operator+(const Dual& left, const Dual& right) {
    Dual result{.value = left.value + right.value};
    for (std::size_t index = 0; index < derivative_count; ++index) {
        result.derivative[index] = left.derivative[index] + right.derivative[index];
    }
    return result;
}

Dual operator-(const Dual& left, const Dual& right) {
    Dual result{.value = left.value - right.value};
    for (std::size_t index = 0; index < derivative_count; ++index) {
        result.derivative[index] = left.derivative[index] - right.derivative[index];
    }
    return result;
}

Dual operator-(const Dual& value) {
    Dual result{.value = -value.value};
    for (std::size_t index = 0; index < derivative_count; ++index) {
        result.derivative[index] = -value.derivative[index];
    }
    return result;
}

Dual operator*(const Dual& left, const Dual& right) {
    Dual result{.value = left.value * right.value};
    for (std::size_t index = 0; index < derivative_count; ++index) {
        result.derivative[index] =
            left.derivative[index] * right.value + left.value * right.derivative[index];
    }
    return result;
}

Dual operator/(const Dual& left, const Dual& right) {
    if (right.value == 0.0) {
        throw std::domain_error("division by zero in homogeneous-flow closure");
    }
    Dual result{.value = left.value / right.value};
    const double denominator = right.value * right.value;
    for (std::size_t index = 0; index < derivative_count; ++index) {
        result.derivative[index] =
            (left.derivative[index] * right.value - left.value * right.derivative[index]) /
            denominator;
    }
    return result;
}

Dual exp(const Dual& operand) {
    Dual result{.value = std::exp(operand.value)};
    for (std::size_t index = 0; index < derivative_count; ++index) {
        result.derivative[index] = result.value * operand.derivative[index];
    }
    return result;
}

Dual log(const Dual& operand) {
    if (operand.value <= 0.0) {
        throw std::domain_error("logarithm domain error in homogeneous-flow closure");
    }
    Dual result{.value = std::log(operand.value)};
    for (std::size_t index = 0; index < derivative_count; ++index) {
        result.derivative[index] = operand.derivative[index] / operand.value;
    }
    return result;
}

Dual sqrt(const Dual& operand) {
    if (operand.value <= 0.0) {
        throw std::domain_error("square-root domain error in homogeneous-flow closure");
    }
    Dual result{.value = std::sqrt(operand.value)};
    for (std::size_t index = 0; index < derivative_count; ++index) {
        result.derivative[index] = operand.derivative[index] / (2.0 * result.value);
    }
    return result;
}

Dual pow(const Dual& operand, const double exponent) {
    if (operand.value <= 0.0) {
        const double rounded = std::round(exponent);
        if (std::abs(exponent - rounded) > 1.0e-14) {
            throw std::domain_error("power domain error in homogeneous-flow closure");
        }
    }
    Dual result{.value = std::pow(operand.value, exponent)};
    const double multiplier = exponent * std::pow(operand.value, exponent - 1.0);
    for (std::size_t index = 0; index < derivative_count; ++index) {
        result.derivative[index] = multiplier * operand.derivative[index];
    }
    return result;
}

Dual tanh(const Dual& operand) {
    Dual result{.value = std::tanh(operand.value)};
    const double multiplier = 1.0 - result.value * result.value;
    for (std::size_t index = 0; index < derivative_count; ++index) {
        result.derivative[index] = multiplier * operand.derivative[index];
    }
    return result;
}

Dual absolute(const Dual& operand) {
    if (operand.value > 0.0) {
        return operand;
    }
    if (operand.value < 0.0) {
        return -operand;
    }
    return constant(0.0);
}

Dual maximum(const Dual& operand, const double lower_bound) {
    return operand.value > lower_bound ? operand : constant(lower_bound);
}

Dual clamp(const Dual& operand, const double lower_bound, const double upper_bound) {
    if (operand.value <= lower_bound) {
        return constant(lower_bound);
    }
    if (operand.value >= upper_bound) {
        return constant(upper_bound);
    }
    return operand;
}

Dual smooth_step(const Dual& ratio) {
    if (ratio.value <= 0.0) {
        return constant(0.0);
    }
    if (ratio.value >= 1.0) {
        return constant(1.0);
    }
    return constant(3.0) * ratio * ratio - constant(2.0) * ratio * ratio * ratio;
}

Dual property_dual(
    const double value,
    const double d_pressure,
    const double d_enthalpy,
    const std::size_t pressure_index,
    const std::size_t enthalpy_index) {
    Dual result{.value = value};
    result.derivative[pressure_index] = d_pressure;
    result.derivative[enthalpy_index] = d_enthalpy;
    return result;
}

Dual pressure_property_dual(
    const double value,
    const double d_pressure,
    const std::size_t pressure_index) {
    Dual result{.value = value};
    result.derivative[pressure_index] = d_pressure;
    return result;
}

Dual interpolate(const Dual& weight, const Dual& left, const Dual& right) {
    return weight * left + (constant(1.0) - weight) * right;
}

void require_finite(const double value, const char* const name) {
    if (!std::isfinite(value)) {
        throw std::invalid_argument(std::string(name) + " must be finite");
    }
}

void validate(const FlowPathGeometry& geometry, const HomogeneousFlowInput& input) {
    require_finite(geometry.length_m, "flow length");
    require_finite(geometry.hydraulic_diameter_m, "hydraulic diameter");
    require_finite(geometry.area_m2, "flow area");
    require_finite(geometry.roughness_m, "roughness");
    require_finite(geometry.local_loss_coefficient, "local loss coefficient");
    require_finite(geometry.design_mass_flux_kg_m2_s, "design mass flux");
    require_finite(geometry.axial_gravity_m_s2, "axial gravity");
    require_finite(input.mass_flow_kg_s, "mass flow");
    require_finite(input.previous_mass_flow_kg_s, "previous mass flow");
    require_finite(input.step_s, "step");
    if (geometry.length_m <= 0.0 || geometry.hydraulic_diameter_m <= 0.0 ||
        geometry.area_m2 <= 0.0 || geometry.roughness_m < 0.0 ||
        geometry.roughness_m / geometry.hydraulic_diameter_m > 0.05 ||
        geometry.local_loss_coefficient < 0.0 ||
        geometry.design_mass_flux_kg_m2_s <= 0.0 || input.step_s <= 0.0) {
        throw std::invalid_argument("flow geometry or step is outside the frozen domain");
    }
    for (const core::NodeState* const state : {&input.left, &input.right}) {
        if (!std::isfinite(state->pressure_pa) || !std::isfinite(state->void_fraction) ||
            !std::isfinite(state->vapor_enthalpy_j_kg) ||
            !std::isfinite(state->liquid_enthalpy_j_kg) || state->pressure_pa <= 0.0 ||
            state->void_fraction < 0.0 || state->void_fraction > 1.0) {
            throw std::invalid_argument("flow endpoint state is outside its physical domain");
        }
    }
    for (const thermo::PhaseState* const phase : {
             &input.left_vapor,
             &input.left_liquid,
             &input.right_vapor,
             &input.right_liquid}) {
        if (!std::isfinite(phase->density_kg_m3) || phase->density_kg_m3 <= 0.0 ||
            !std::isfinite(phase->dynamic_viscosity_pa_s) ||
            phase->dynamic_viscosity_pa_s <= 0.0) {
            throw std::invalid_argument("flow endpoint property is outside its physical domain");
        }
    }
    const double mass_flux = input.mass_flow_kg_s / geometry.area_m2;
    if (std::abs(mass_flux) > maximum_allowed_mass_flux_kg_m2_s) {
        throw std::out_of_range("mass flux exceeds the allowed 1e6 kg/(m2 s) domain");
    }
    if (std::abs(geometry.axial_gravity_m_s2) > standard_gravity_m_s2 * (1.0 + 1.0e-12)) {
        throw std::invalid_argument("axial gravity exceeds standard gravity");
    }
    if (input.drift_flux.mode == DriftFluxMode::ishii_harmathy) {
        for (const thermo::SaturationState* const saturation : {
                 &input.left_saturation, &input.right_saturation}) {
            if (!std::isfinite(saturation->surface_tension_n_m) ||
                saturation->surface_tension_n_m <= 0.0 ||
                !std::isfinite(saturation->d_surface_tension_d_pressure)) {
                throw std::invalid_argument(
                    "drift-flux saturation property is outside its physical domain");
            }
        }
    }
}

void validate_resistance(
    const FlowPathGeometry& geometry,
    const double density_kg_m3,
    const double dynamic_viscosity_pa_s,
    const double mass_flow_kg_s) {
    require_finite(geometry.length_m, "flow length");
    require_finite(geometry.hydraulic_diameter_m, "hydraulic diameter");
    require_finite(geometry.area_m2, "flow area");
    require_finite(geometry.roughness_m, "roughness");
    require_finite(geometry.local_loss_coefficient, "local loss coefficient");
    require_finite(geometry.design_mass_flux_kg_m2_s, "design mass flux");
    require_finite(density_kg_m3, "flow density");
    require_finite(dynamic_viscosity_pa_s, "dynamic viscosity");
    require_finite(mass_flow_kg_s, "mass flow");
    if (geometry.length_m < 0.0 || geometry.hydraulic_diameter_m <= 0.0 ||
        geometry.area_m2 <= 0.0 || geometry.roughness_m < 0.0 ||
        geometry.roughness_m / geometry.hydraulic_diameter_m > 0.05 ||
        geometry.local_loss_coefficient < 0.0 ||
        geometry.design_mass_flux_kg_m2_s <= 0.0 || density_kg_m3 <= 0.0 ||
        dynamic_viscosity_pa_s <= 0.0) {
        throw std::invalid_argument(
            "Darcy-Weisbach resistance input is outside the frozen domain");
    }
    if (std::abs(mass_flow_kg_s / geometry.area_m2) >
        maximum_allowed_mass_flux_kg_m2_s) {
        throw std::out_of_range(
            "Darcy-Weisbach mass flux exceeds the allowed 1e6 kg/(m2 s) domain");
    }
}

Dual churchill_factor(const Dual& reynolds, const double relative_roughness) {
    // Below Re=100 the second Churchill term is below double precision and f=64/Re.
    if (reynolds.value < 100.0) {
        return constant(64.0) / reynolds;
    }
    const Dual a_base = constant(2.457) * log(
        constant(1.0) /
        (pow(constant(7.0) / reynolds, 0.9) + constant(0.27 * relative_roughness)));
    const Dual a = pow(a_base, 16.0);
    const Dual b = pow(constant(37530.0) / reynolds, 16.0);
    const Dual sum = pow(constant(8.0) / reynolds, 12.0) +
        constant(1.0) / pow(a + b, 1.5);
    return constant(8.0) * pow(sum, 1.0 / 12.0);
}

struct FlowResistance {
    Dual reynolds;
    Dual friction;
    Dual local_loss_pressure_factor;
    Dual pressure_loss;
};

FlowResistance evaluate_resistance(
    const FlowPathGeometry& geometry,
    const Dual& density,
    const Dual& viscosity,
    const Dual& mass_flux) {
    const double diameter = geometry.hydraulic_diameter_m;
    const Dual reynolds = absolute(mass_flux) * constant(diameter) / viscosity;
    const double smoothing_flux =
        1.0e-8 * std::max(geometry.design_mass_flux_kg_m2_s, 1.0);
    // Local losses retain their smooth zero-flow slope, including a seated valve.
    // Do not gate them on Re: that would erase the momentum Jacobian at rest.
    const Dual local_factor = mass_flux *
        sqrt(mass_flux * mass_flux + constant(smoothing_flux * smoothing_flux)) /
        (constant(2.0) * density);
    const Dual friction = reynolds.value >= 1.0e-12
        ? churchill_factor(reynolds, geometry.roughness_m / diameter)
        : constant(0.0);  // f is undefined at rest; the pressure loss is not.
    // In the laminar limit f=64/Re, cancel |G| analytically before evaluating.
    // Multiplying 64/Re by a regularized G|G| produces a spurious jump at zero.
    const Dual distributed_loss = reynolds.value < 100.0
        ? constant(32.0 * geometry.length_m / (diameter * diameter)) *
              viscosity * mass_flux / density
        : friction * constant(geometry.length_m / diameter) *
              mass_flux * absolute(mass_flux) / (constant(2.0) * density);
    return {reynolds, friction, local_factor,
            distributed_loss + constant(geometry.local_loss_coefficient) * local_factor};
}

std::size_t endpoint_slot_index(
    const std::size_t endpoint,
    const std::size_t row,
    const std::size_t variable_index) {
    return (endpoint * 4 + row) * derivative_count + variable_index;
}

}  // namespace

DarcyWeisbachResistanceEvaluation evaluate_darcy_weisbach_resistance(
    const FlowPathGeometry& geometry,
    const double density_kg_m3,
    const double dynamic_viscosity_pa_s,
    const double mass_flow_kg_s) {
    validate_resistance(
        geometry, density_kg_m3, dynamic_viscosity_pa_s, mass_flow_kg_s);

    const Dual density = variable(density_kg_m3, 0U);
    const Dual viscosity = variable(dynamic_viscosity_pa_s, 1U);
    const Dual mass_flow = variable(mass_flow_kg_s, 2U);
    const Dual mass_flux = mass_flow / constant(geometry.area_m2);
    const auto [reynolds, friction, local_loss_pressure_factor, pressure_loss] =
        evaluate_resistance(geometry, density, viscosity, mass_flux);
    return {
        .pressure_loss_pa = pressure_loss.value,
        .reynolds_number = reynolds.value,
        .darcy_friction_factor = friction.value,
        .d_pressure_loss_d_density = pressure_loss.derivative[0U],
        .d_pressure_loss_d_dynamic_viscosity =
            pressure_loss.derivative[1U],
        .d_pressure_loss_d_mass_flow = pressure_loss.derivative[2U],
        .d_pressure_loss_d_local_loss_coefficient =
            local_loss_pressure_factor.value,
    };
}

HomogeneousFlowEvaluation evaluate_homogeneous_flow(
    const FlowPathGeometry& geometry,
    const HomogeneousFlowInput& input) {
    validate(geometry, input);

    const Dual p_left = variable(input.left.pressure_pa, 0);
    const Dual alpha_left = variable(input.left.void_fraction, 1);
    const Dual h_g_left = variable(input.left.vapor_enthalpy_j_kg, 2);
    const Dual h_l_left = variable(input.left.liquid_enthalpy_j_kg, 3);
    const Dual p_right = variable(input.right.pressure_pa, 4);
    const Dual alpha_right = variable(input.right.void_fraction, 5);
    const Dual h_g_right = variable(input.right.vapor_enthalpy_j_kg, 6);
    const Dual h_l_right = variable(input.right.liquid_enthalpy_j_kg, 7);
    const Dual mass_flow = variable(input.mass_flow_kg_s, 8);

    const Dual rho_g_left = property_dual(
        input.left_vapor.density_kg_m3,
        input.left_vapor.d_density_d_pressure,
        input.left_vapor.d_density_d_enthalpy,
        0,
        2);
    const Dual rho_l_left = property_dual(
        input.left_liquid.density_kg_m3,
        input.left_liquid.d_density_d_pressure,
        input.left_liquid.d_density_d_enthalpy,
        0,
        3);
    const Dual rho_g_right = property_dual(
        input.right_vapor.density_kg_m3,
        input.right_vapor.d_density_d_pressure,
        input.right_vapor.d_density_d_enthalpy,
        4,
        6);
    const Dual rho_l_right = property_dual(
        input.right_liquid.density_kg_m3,
        input.right_liquid.d_density_d_pressure,
        input.right_liquid.d_density_d_enthalpy,
        4,
        7);
    const Dual mu_g_left = property_dual(
        input.left_vapor.dynamic_viscosity_pa_s,
        input.left_vapor.d_viscosity_d_pressure,
        input.left_vapor.d_viscosity_d_enthalpy,
        0,
        2);
    const Dual mu_l_left = property_dual(
        input.left_liquid.dynamic_viscosity_pa_s,
        input.left_liquid.d_viscosity_d_pressure,
        input.left_liquid.d_viscosity_d_enthalpy,
        0,
        3);
    const Dual mu_g_right = property_dual(
        input.right_vapor.dynamic_viscosity_pa_s,
        input.right_vapor.d_viscosity_d_pressure,
        input.right_vapor.d_viscosity_d_enthalpy,
        4,
        6);
    const Dual mu_l_right = property_dual(
        input.right_liquid.dynamic_viscosity_pa_s,
        input.right_liquid.d_viscosity_d_pressure,
        input.right_liquid.d_viscosity_d_enthalpy,
        4,
        7);

    const Dual mass_flux = mass_flow / constant(geometry.area_m2);
    const double smoothing_flux =
        1.0e-8 * std::max(geometry.design_mass_flux_kg_m2_s, 1.0);
    const Dual upwind_weight = constant(0.5) *
        (constant(1.0) + tanh(mass_flux / constant(smoothing_flux)));
    const Dual alpha = interpolate(upwind_weight, alpha_left, alpha_right);
    const Dual rho_g = interpolate(upwind_weight, rho_g_left, rho_g_right);
    const Dual rho_l = interpolate(upwind_weight, rho_l_left, rho_l_right);
    const Dual mu_g = interpolate(upwind_weight, mu_g_left, mu_g_right);
    const Dual mu_l = interpolate(upwind_weight, mu_l_left, mu_l_right);
    const Dual rho_mix = alpha * rho_g + (constant(1.0) - alpha) * rho_l;
    const Dual mu_mix = exp(alpha * log(mu_g) + (constant(1.0) - alpha) * log(mu_l));

    Dual distribution_parameter = constant(1.0);
    Dual drift_velocity = constant(0.0);
    if (input.drift_flux.mode == DriftFluxMode::ishii_harmathy) {
        const Dual surface_tension_left = pressure_property_dual(
            input.left_saturation.surface_tension_n_m,
            input.left_saturation.d_surface_tension_d_pressure,
            0);
        const Dual surface_tension_right = pressure_property_dual(
            input.right_saturation.surface_tension_n_m,
            input.right_saturation.d_surface_tension_d_pressure,
            4);
        const Dual surface_tension = interpolate(
            upwind_weight, surface_tension_left, surface_tension_right);
        const Dual liquid_reynolds = maximum(
            absolute(mass_flux) * constant(geometry.hydraulic_diameter_m) / mu_l,
            1.0);
        const Dual c_infinity = clamp(
            constant(1.393) - constant(0.0155) * log(liquid_reynolds),
            1.0,
            1.5);
        const Dual vertical_distribution = c_infinity -
            (c_infinity - constant(1.0)) * sqrt(rho_g / rho_l);
        const double gravity_ratio =
            std::abs(geometry.axial_gravity_m_s2) / standard_gravity_m_s2;
        const Dual orientation_weight = smooth_step(
            constant((gravity_ratio - 0.1) / 0.1));
        const Dual void_weight = constant(1.0) - smooth_step(
            (alpha - constant(0.4)) / constant(0.4));
        Dual drift_weight = orientation_weight * void_weight;
        if (alpha.value <= 1.0e-10 || 1.0 - alpha.value <= 1.0e-10) {
            drift_weight = constant(0.0);
        }
        distribution_parameter = constant(1.0) +
            drift_weight * (vertical_distribution - constant(1.0));

        const Dual density_difference = rho_l - rho_g;
        if (density_difference.value <= 0.0) {
            throw std::domain_error(
                "Ishii/Harmathy drift requires liquid density above vapor density");
        }
        const double buoyancy_sign = geometry.axial_gravity_m_s2 < 0.0
            ? 1.0
            : (geometry.axial_gravity_m_s2 > 0.0 ? -1.0 : 0.0);
        if (geometry.axial_gravity_m_s2 != 0.0) {
            const Dual vertical_drift = constant(1.53 * buoyancy_sign) * pow(
                surface_tension * constant(std::abs(geometry.axial_gravity_m_s2)) *
                    density_difference / (rho_l * rho_l),
                0.25);
            drift_velocity = drift_weight * vertical_drift;
        }
    }

    const Dual density_difference = rho_g - rho_l;
    const Dual volumetric_denominator =
        rho_l + alpha * distribution_parameter * density_difference;
    if (volumetric_denominator.value <= 0.0) {
        throw std::domain_error("drift-flux volumetric denominator is not positive");
    }
    const Dual mixture_volumetric_flux =
        (mass_flux - alpha * density_difference * drift_velocity) /
        volumetric_denominator;
    const Dual vapor_velocity =
        distribution_parameter * mixture_volumetric_flux + drift_velocity;
    const Dual vapor_mass_flow =
        constant(geometry.area_m2) * alpha * rho_g * vapor_velocity;
    const Dual liquid_mass_flow = mass_flow - vapor_mass_flow;
    const Dual vapor_h_face = interpolate(upwind_weight, h_g_left, h_g_right);
    const Dual liquid_h_face = interpolate(upwind_weight, h_l_left, h_l_right);
    const Dual vapor_enthalpy_flow = vapor_mass_flow * vapor_h_face;
    const Dual liquid_enthalpy_flow = liquid_mass_flow * liquid_h_face;

    const auto [reynolds, friction, local_loss_pressure_factor, pressure_loss] =
        evaluate_resistance(geometry, rho_mix, mu_mix, mass_flux);

    // Gravity is a spatial body-force integral, not an advected flux. Use the
    // trapezoidal mean of endpoint mixture densities, independent of flow sign.
    // Upwinding rho here creates a spurious sharp hydrostatic-head change at
    // flow reversal and can make the momentum row locally non-monotone.
    const Dual rho_mix_left =
        alpha_left * rho_g_left + (constant(1.0) - alpha_left) * rho_l_left;
    const Dual rho_mix_right =
        alpha_right * rho_g_right + (constant(1.0) - alpha_right) * rho_l_right;
    const Dual gravity_density = constant(0.5) * (rho_mix_left + rho_mix_right);
    // axial_gravity_m_s2 is g dot s; positive pressure is an uphill drop.
    const Dual gravity_pressure =
        -gravity_density * constant(geometry.axial_gravity_m_s2 * geometry.length_m);

    const Dual inertia_pressure =
        constant(geometry.length_m / geometry.area_m2 / input.step_s) *
        (mass_flow - constant(input.previous_mass_flow_kg_s));
    const Dual momentum_residual =
        inertia_pressure - (p_left - p_right) + pressure_loss + gravity_pressure;

    return HomogeneousFlowEvaluation{
        .vapor_mass_flow_kg_s = vapor_mass_flow.value,
        .liquid_mass_flow_kg_s = liquid_mass_flow.value,
        .vapor_enthalpy_flow_w = vapor_enthalpy_flow.value,
        .liquid_enthalpy_flow_w = liquid_enthalpy_flow.value,
        .pressure_loss_pa = pressure_loss.value,
        .d_pressure_loss_d_local_loss_coefficient =
            local_loss_pressure_factor.value,
        .gravity_pressure_pa = gravity_pressure.value,
        .momentum_residual_pa = momentum_residual.value,
        .distribution_parameter = distribution_parameter.value,
        .drift_velocity_m_s = drift_velocity.value,
        .mixture_volumetric_flux_m_s = mixture_volumetric_flux.value,
        .vapor_velocity_m_s = alpha.value > 0.0 ? vapor_velocity.value : 0.0,
        .liquid_velocity_m_s = alpha.value < 1.0
            ? (mixture_volumetric_flux.value - alpha.value * vapor_velocity.value) /
                (1.0 - alpha.value)
            : 0.0,
        .mass_flux_kg_m2_s = mass_flux.value,
        .mixture_density_kg_m3 = rho_mix.value,
        .mixture_dynamic_viscosity_pa_s = mu_mix.value,
        .reynolds_number = reynolds.value,
        .darcy_friction_factor = friction.value,
        .inertia_pressure_pa = inertia_pressure.value,
        .d_vapor_mass_flow = vapor_mass_flow.derivative,
        .d_liquid_mass_flow = liquid_mass_flow.derivative,
        .d_vapor_enthalpy_flow = vapor_enthalpy_flow.derivative,
        .d_liquid_enthalpy_flow = liquid_enthalpy_flow.derivative,
        .d_pressure_loss = pressure_loss.derivative,
        .d_gravity_pressure = gravity_pressure.derivative,
        .d_momentum_residual = momentum_residual.derivative,
    };
}

HomogeneousFlowStencil::HomogeneousFlowStencil(
    const std::size_t flow,
    const solver::FlowConnection connection,
    const solver::CscPattern& pattern) {
    const solver::DofLayout& layout = pattern.layout();
    if (flow >= layout.flow_count() || connection.from_node >= layout.node_count() ||
        connection.to_node >= layout.node_count()) {
        throw std::out_of_range("flow stencil is outside the compiled layout");
    }
    for (std::size_t row = 0; row < 4; ++row) {
        left_rows_[row] = layout.node_row(
            connection.from_node, static_cast<solver::NodeEquation>(row));
        right_rows_[row] = layout.node_row(
            connection.to_node, static_cast<solver::NodeEquation>(row));
    }
    momentum_row_ = layout.momentum_row(flow);
    for (std::size_t variable_index = 0; variable_index < 4; ++variable_index) {
        columns_[variable_index] = layout.node_dof(
            connection.from_node, static_cast<solver::NodeVariable>(variable_index));
        columns_[4 + variable_index] = layout.node_dof(
            connection.to_node, static_cast<solver::NodeVariable>(variable_index));
    }
    columns_[8] = layout.flow_dof(flow);

    for (std::size_t endpoint = 0; endpoint < 2; ++endpoint) {
        for (std::size_t row = 0; row < 4; ++row) {
            const std::size_t global_row = endpoint == 0 ? left_rows_[row] : right_rows_[row];
            for (std::size_t variable_index = 0; variable_index < derivative_count;
                 ++variable_index) {
                const auto slot = pattern.find_slot(global_row, columns_[variable_index]);
                if (!slot.has_value()) {
                    throw std::logic_error("compiled pattern is missing a flow flux coupling");
                }
                endpoint_slots_[endpoint_slot_index(endpoint, row, variable_index)] = *slot;
            }
        }
    }
    for (std::size_t variable_index = 0; variable_index < derivative_count;
         ++variable_index) {
        const auto slot = pattern.find_slot(momentum_row_, columns_[variable_index]);
        if (!slot.has_value()) {
            throw std::logic_error("compiled pattern is missing a momentum coupling");
        }
        momentum_slots_[variable_index] = *slot;
    }
}

void HomogeneousFlowStencil::assemble(
    const HomogeneousFlowEvaluation& evaluation,
    solver::SparseSystem& system) const {
    const std::array<double, 4> fluxes{
        evaluation.vapor_mass_flow_kg_s,
        evaluation.liquid_mass_flow_kg_s,
        evaluation.vapor_enthalpy_flow_w,
        evaluation.liquid_enthalpy_flow_w,
    };
    const std::array<const std::array<double, derivative_count>*, 4> derivatives{
        &evaluation.d_vapor_mass_flow,
        &evaluation.d_liquid_mass_flow,
        &evaluation.d_vapor_enthalpy_flow,
        &evaluation.d_liquid_enthalpy_flow,
    };
    for (std::size_t row = 0; row < 4; ++row) {
        system.add_residual(left_rows_[row], fluxes[row]);
        system.add_residual(right_rows_[row], -fluxes[row]);
        for (std::size_t variable_index = 0; variable_index < derivative_count;
             ++variable_index) {
            const double derivative = (*derivatives[row])[variable_index];
            system.add_jacobian(
                endpoint_slots_[endpoint_slot_index(0, row, variable_index)], derivative);
            system.add_jacobian(
                endpoint_slots_[endpoint_slot_index(1, row, variable_index)], -derivative);
        }
    }
    system.add_residual(momentum_row_, evaluation.momentum_residual_pa);
    for (std::size_t variable_index = 0; variable_index < derivative_count;
         ++variable_index) {
        system.add_jacobian(
            momentum_slots_[variable_index],
            evaluation.d_momentum_residual[variable_index]);
    }
}

}  // namespace pts::physics
