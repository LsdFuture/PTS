#include "pts/physics/phase_change.hpp"

#include <algorithm>
#include <cmath>
#include <stdexcept>

namespace pts::physics {
namespace {

constexpr std::size_t state_width = 4;
constexpr std::size_t width = state_width;
constexpr std::size_t derivative_width = 6;
constexpr std::size_t vapor_wall_heat_index = 4;
constexpr std::size_t liquid_wall_heat_index = 5;
constexpr double positive_part_width_j_kg = 50.0;
constexpr double minimum_latent_heat_j_kg = 1.0e5;

struct Dual {
    double value{};
    std::array<double, derivative_width> derivative{};
};

Dual constant(const double value) {
    return Dual{.value = value};
}

Dual variable(const double value, const std::size_t index) {
    Dual result{.value = value};
    result.derivative[index] = 1.0;
    return result;
}

Dual operator+(const Dual& left, const Dual& right) {
    Dual result{.value = left.value + right.value};
    for (std::size_t index = 0; index < derivative_width; ++index) {
        result.derivative[index] = left.derivative[index] + right.derivative[index];
    }
    return result;
}

Dual operator-(const Dual& left, const Dual& right) {
    Dual result{.value = left.value - right.value};
    for (std::size_t index = 0; index < derivative_width; ++index) {
        result.derivative[index] = left.derivative[index] - right.derivative[index];
    }
    return result;
}

Dual operator-(const Dual& value) {
    Dual result{.value = -value.value};
    for (std::size_t index = 0; index < derivative_width; ++index) {
        result.derivative[index] = -value.derivative[index];
    }
    return result;
}

Dual operator*(const Dual& left, const Dual& right) {
    Dual result{.value = left.value * right.value};
    for (std::size_t index = 0; index < derivative_width; ++index) {
        result.derivative[index] =
            left.derivative[index] * right.value +
            left.value * right.derivative[index];
    }
    return result;
}

Dual operator/(const Dual& numerator, const Dual& denominator) {
    if (denominator.value == 0.0) {
        throw std::domain_error("phase-change dual division by zero");
    }
    Dual result{.value = numerator.value / denominator.value};
    const double inverse_square = 1.0 / (denominator.value * denominator.value);
    for (std::size_t index = 0; index < derivative_width; ++index) {
        result.derivative[index] =
            (numerator.derivative[index] * denominator.value -
             numerator.value * denominator.derivative[index]) *
            inverse_square;
    }
    return result;
}

Dual smooth_positive(const Dual& value) {
    if (value.value <= 0.0) {
        return constant(0.0);
    }
    if (value.value >= positive_part_width_j_kg) {
        return value - constant(0.5 * positive_part_width_j_kg);
    }
    return value * value / constant(2.0 * positive_part_width_j_kg);
}

Dual smooth_upper_bound(const Dual& value, const Dual& upper, const Dual& width_value) {
    if (value.value >= upper.value) {
        return upper;
    }
    if (value.value <= upper.value - width_value.value) {
        return value;
    }
    const Dual ratio = (upper - value) / width_value;
    return upper - width_value * ratio * ratio * (constant(2.0) - ratio);
}

Dual property_density(
    const thermo::PhaseState& property,
    const std::size_t enthalpy_index) {
    Dual result{.value = property.density_kg_m3};
    result.derivative[0] = property.d_density_d_pressure;
    result.derivative[enthalpy_index] = property.d_density_d_enthalpy;
    return result;
}

void require_valid(const PhaseChangeInput& input) {
    if (!std::isfinite(input.step_s) || input.step_s <= 0.0 ||
        !std::isfinite(input.parameters.evaporation_relaxation_s) ||
        input.parameters.evaporation_relaxation_s <= 0.0 ||
        !std::isfinite(input.parameters.condensation_relaxation_s) ||
        input.parameters.condensation_relaxation_s <= 0.0 ||
        !std::isfinite(input.vapor_wall_heat_w_m3) ||
        !std::isfinite(input.liquid_wall_heat_w_m3)) {
        throw std::invalid_argument("phase-change parameters must be finite and positive");
    }
}

std::array<double, state_width> state_derivatives(const Dual& value) {
    std::array<double, state_width> result{};
    std::copy_n(value.derivative.begin(), state_width, result.begin());
    return result;
}

PhaseChangeEvaluation evaluate_phase_change_impl(
    const PhaseChangeInput& input,
    const bool include_bulk_relaxation) {
    require_valid(input);
    if (!input.parameters.enabled) {
        return {};
    }

    const Dual pressure = variable(input.state.pressure_pa, 0);
    const Dual alpha = variable(input.state.void_fraction, 1);
    const Dual vapor_h = variable(input.state.vapor_enthalpy_j_kg, 2);
    const Dual liquid_h = variable(input.state.liquid_enthalpy_j_kg, 3);
    const Dual vapor_wall_heat = variable(
        input.vapor_wall_heat_w_m3, vapor_wall_heat_index);
    const Dual liquid_wall_heat = variable(
        input.liquid_wall_heat_w_m3, liquid_wall_heat_index);
    Dual saturated_liquid_h{
        .value = input.saturation.liquid_enthalpy_j_kg};
    saturated_liquid_h.derivative[0] =
        input.saturation.d_liquid_enthalpy_d_pressure;
    Dual saturated_vapor_h{
        .value = input.saturation.vapor_enthalpy_j_kg};
    saturated_vapor_h.derivative[0] =
        input.saturation.d_vapor_enthalpy_d_pressure;
    static_cast<void>(pressure);

    const Dual vapor_density = property_density(input.vapor, 2);
    const Dual liquid_density = property_density(input.liquid, 3);
    Dual latent_heat = saturated_vapor_h - saturated_liquid_h;
    if (latent_heat.value < minimum_latent_heat_j_kg) {
        latent_heat = constant(minimum_latent_heat_j_kg);
    }

    Dual evaporation = constant(0.0);
    Dual condensation = constant(0.0);
    if (include_bulk_relaxation) {
        evaporation =
            (constant(1.0) - alpha) * liquid_density /
            constant(input.parameters.evaporation_relaxation_s) *
            smooth_positive(liquid_h - saturated_liquid_h) / latent_heat;
        condensation =
            alpha * vapor_density /
            constant(input.parameters.condensation_relaxation_s) *
            smooth_positive(saturated_vapor_h - vapor_h) / latent_heat;
    }
    if (input.liquid_wall_heat_w_m3 > 0.0) {
        evaporation =
            evaporation + liquid_wall_heat / latent_heat;
    }
    if (input.vapor_wall_heat_w_m3 < 0.0) {
        condensation =
            condensation - vapor_wall_heat / latent_heat;
    }
    const Dual lower =
        -constant(0.9 / input.step_s) * alpha * vapor_density;
    const Dual upper =
        constant(0.9 / input.step_s) * (constant(1.0) - alpha) * liquid_density;
    Dual evaporation_width =
        upper * constant(0.01);
    if (evaporation_width.value <= 1.0e-12) {
        evaporation_width = constant(1.0e-12);
    }
    const Dual condensation_upper = -lower;
    Dual condensation_width =
        condensation_upper * constant(0.01);
    if (condensation_width.value <= 1.0e-12) {
        condensation_width = constant(1.0e-12);
    }
    evaporation = smooth_upper_bound(
        evaporation, upper, evaporation_width);
    condensation = smooth_upper_bound(
        condensation, condensation_upper, condensation_width);
    const Dual transfer = evaporation - condensation;
    const Dual interface_h = transfer.value >= 0.0
        ? saturated_vapor_h
        : saturated_liquid_h;
    const Dual vapor_energy =
        evaporation * saturated_vapor_h -
        condensation * saturated_liquid_h;
    const Dual liquid_energy = -vapor_energy;

    return PhaseChangeEvaluation{
        .evaporation_rate_kg_m3_s = evaporation.value,
        .condensation_rate_kg_m3_s = condensation.value,
        .mass_transfer_kg_m3_s = transfer.value,
        .interface_enthalpy_j_kg = interface_h.value,
        .vapor_energy_source_w_m3 = vapor_energy.value,
        .liquid_energy_source_w_m3 = liquid_energy.value,
        .d_mass_transfer = state_derivatives(transfer),
        .d_vapor_energy_source = state_derivatives(vapor_energy),
        .d_liquid_energy_source = state_derivatives(liquid_energy),
        .d_mass_transfer_d_wall_heat = {
            transfer.derivative[vapor_wall_heat_index],
            transfer.derivative[liquid_wall_heat_index],
        },
        .d_vapor_energy_source_d_wall_heat = {
            vapor_energy.derivative[vapor_wall_heat_index],
            vapor_energy.derivative[liquid_wall_heat_index],
        },
        .d_liquid_energy_source_d_wall_heat = {
            liquid_energy.derivative[vapor_wall_heat_index],
            liquid_energy.derivative[liquid_wall_heat_index],
        },
    };
}

}  // namespace

PhaseChangeEvaluation evaluate_phase_change(const PhaseChangeInput& input) {
    return evaluate_phase_change_impl(input, true);
}

PhaseChangeEvaluation evaluate_interfacial_phase_exchange(
    const PhaseChangeInput& input,
    const InterfacialHeatParameters heat) {
    if (!std::isfinite(heat.coefficient_w_m3_k) || heat.coefficient_w_m3_k < 0.0) {
        throw std::invalid_argument("interfacial heat coefficient must be finite and nonnegative");
    }
    auto result = evaluate_phase_change(input);
    if (!input.parameters.enabled || heat.coefficient_w_m3_k == 0.0) return result;

    Dual hg{.value = input.saturation.vapor_enthalpy_j_kg};
    Dual hl{.value = input.saturation.liquid_enthalpy_j_kg};
    hg.derivative[0] = input.saturation.d_vapor_enthalpy_d_pressure;
    hl.derivative[0] = input.saturation.d_liquid_enthalpy_d_pressure;
    const Dual latent = hg - hl;
    if (latent.value <= 0.0) throw std::domain_error("saturated interface requires positive latent heat");
    Dual temperature{.value = input.saturation.temperature_k};
    temperature.derivative[0] = input.saturation.d_temperature_d_pressure;
    const auto phase_temperature = [](const thermo::PhaseState& phase, std::size_t h) {
        Dual value{.value = phase.temperature_k};
        value.derivative[0] = phase.d_temperature_d_pressure;
        value.derivative[h] = phase.d_temperature_d_enthalpy;
        return value;
    };
    const Dual conductance = constant(2.0 * heat.coefficient_w_m3_k);
    const Dual qg = conductance * (temperature - phase_temperature(input.vapor, 2));
    const Dual ql = conductance * (temperature - phase_temperature(input.liquid, 3));
    const Dual requested = -(qg + ql) / latent;
    const Dual alpha = variable(input.state.void_fraction, 1);
    const bool evaporation = requested.value >= 0.0;
    const Dual donor = evaporation
        ? (constant(1.0) - alpha) * property_density(input.liquid, 3)
        : alpha * property_density(input.vapor, 2);
    const Dual demand = evaporation ? requested : -requested;
    const double tau = evaporation ? input.parameters.evaporation_relaxation_s
                                   : input.parameters.condensation_relaxation_s;
    const Dual denominator = donor + constant(tau) * demand;
    const Dual availability = denominator.value > 0.0 ? donor / denominator : constant(0.0);
    const Dual transfer = availability * requested;
    // One conservative interface balance, including film heat and enthalpy
    // carried with the transferred mass. Do not clip mass independently.
    const Dual energy = availability * (qg + requested * hg);
    result.mass_transfer_kg_m3_s += transfer.value;
    result.evaporation_rate_kg_m3_s += std::max(transfer.value, 0.0);
    result.condensation_rate_kg_m3_s += std::max(-transfer.value, 0.0);
    result.vapor_energy_source_w_m3 += energy.value;
    result.liquid_energy_source_w_m3 = -result.vapor_energy_source_w_m3;
    result.interface_enthalpy_j_kg = result.mass_transfer_kg_m3_s >= 0.0 ? hg.value : hl.value;
    for (std::size_t column = 0; column < state_width; ++column) {
        result.d_mass_transfer[column] += transfer.derivative[column];
        result.d_vapor_energy_source[column] += energy.derivative[column];
        result.d_liquid_energy_source[column] = -result.d_vapor_energy_source[column];
    }
    return result;
}

PhaseChangeEvaluation evaluate_wall_driven_phase_change(
    const PhaseChangeInput& input) {
    return evaluate_phase_change_impl(input, false);
}

NodePhaseChangeStencil::NodePhaseChangeStencil(
    const std::size_t node,
    const solver::CscPattern& pattern) {
    const solver::DofLayout& layout = pattern.layout();
    for (std::size_t row = 0; row < width; ++row) {
        rows_[row] = layout.node_row(node, static_cast<solver::NodeEquation>(row));
        for (std::size_t column = 0; column < width; ++column) {
            jacobian_slots_[row * width + column] = *pattern.find_slot(
                rows_[row],
                layout.node_dof(node, static_cast<solver::NodeVariable>(column)));
        }
    }
}

void NodePhaseChangeStencil::assemble(
    const double volume_m3,
    const PhaseChangeEvaluation& evaluation,
    solver::SparseSystem& system) const {
    if (!std::isfinite(volume_m3) || volume_m3 <= 0.0) {
        throw std::invalid_argument("phase-change node volume must be finite and positive");
    }
    const std::array<double, width> sources{
        evaluation.mass_transfer_kg_m3_s * volume_m3,
        -evaluation.mass_transfer_kg_m3_s * volume_m3,
        evaluation.vapor_energy_source_w_m3 * volume_m3,
        evaluation.liquid_energy_source_w_m3 * volume_m3,
    };
    for (std::size_t row = 0; row < width; ++row) {
        system.add_residual(rows_[row], -sources[row]);
        for (std::size_t column = 0; column < width; ++column) {
            double derivative = 0.0;
            if (row == 0) {
                derivative = evaluation.d_mass_transfer[column];
            } else if (row == 1) {
                derivative = -evaluation.d_mass_transfer[column];
            } else if (row == 2) {
                derivative = evaluation.d_vapor_energy_source[column];
            } else {
                derivative = evaluation.d_liquid_energy_source[column];
            }
            system.add_jacobian(
                jacobian_slots_[row * width + column],
                -volume_m3 * derivative);
        }
    }
}

}  // namespace pts::physics
