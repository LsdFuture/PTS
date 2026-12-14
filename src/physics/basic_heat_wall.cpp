#include "pts/physics/basic_heat_wall.hpp"

#include <algorithm>
#include <cmath>
#include <stdexcept>

namespace pts::physics {

BasicHeatWallEvaluation evaluate_basic_heat_wall(
    const core::NodeState& node,
    const thermo::PhaseState& vapor,
    const thermo::PhaseState& liquid,
    const double previous_wall_temperature_k,
    const double wall_temperature_k,
    const double external_heat_w,
    const double step_s,
    const BasicHeatWallParameters parameters) {
    const std::array values{
        previous_wall_temperature_k,
        wall_temperature_k,
        external_heat_w,
        step_s,
        parameters.heat_capacity_j_k,
        parameters.vapor_conductance_w_k,
        parameters.liquid_conductance_w_k,
    };
    if (!std::ranges::all_of(values, [](const double value) {
            return std::isfinite(value);
        }) || previous_wall_temperature_k <= 0.0 || wall_temperature_k <= 0.0 ||
        step_s <= 0.0 || parameters.heat_capacity_j_k <= 0.0 ||
        parameters.vapor_conductance_w_k < 0.0 ||
        parameters.liquid_conductance_w_k < 0.0 ||
        parameters.vapor_conductance_w_k + parameters.liquid_conductance_w_k <=
            0.0) {
        throw std::invalid_argument("basic heat-wall input is outside its domain");
    }

    const double alpha = node.void_fraction;
    const double vapor_coefficient = alpha * parameters.vapor_conductance_w_k;
    const double liquid_coefficient =
        (1.0 - alpha) * parameters.liquid_conductance_w_k;
    const double vapor_delta_t = wall_temperature_k - vapor.temperature_k;
    const double liquid_delta_t = wall_temperature_k - liquid.temperature_k;
    const double vapor_heat = vapor_coefficient * vapor_delta_t;
    const double liquid_heat = liquid_coefficient * liquid_delta_t;

    BasicHeatWallEvaluation result{
        .vapor_heat_w = vapor_heat,
        .liquid_heat_w = liquid_heat,
        .wall_residual_w =
            parameters.heat_capacity_j_k *
                (wall_temperature_k - previous_wall_temperature_k) / step_s +
            vapor_heat + liquid_heat - external_heat_w,
    };
    result.d_vapor_heat = {
        -vapor_coefficient * vapor.d_temperature_d_pressure,
        parameters.vapor_conductance_w_k * vapor_delta_t,
        -vapor_coefficient * vapor.d_temperature_d_enthalpy,
        0.0,
        vapor_coefficient,
    };
    result.d_liquid_heat = {
        -liquid_coefficient * liquid.d_temperature_d_pressure,
        -parameters.liquid_conductance_w_k * liquid_delta_t,
        0.0,
        -liquid_coefficient * liquid.d_temperature_d_enthalpy,
        liquid_coefficient,
    };
    for (std::size_t index = 0; index < result.d_wall_residual.size(); ++index) {
        result.d_wall_residual[index] =
            result.d_vapor_heat[index] + result.d_liquid_heat[index];
    }
    result.d_wall_residual[4] += parameters.heat_capacity_j_k / step_s;
    return result;
}

BasicHeatWallStencil::BasicHeatWallStencil(
    const std::size_t wall,
    const std::size_t node,
    const solver::CscPattern& pattern) {
    const solver::DofLayout& layout = pattern.layout();
    rows_ = {
        layout.node_row(node, solver::NodeEquation::vapor_energy),
        layout.node_row(node, solver::NodeEquation::liquid_energy),
        layout.wall_energy_row(wall),
    };
    const std::array columns{
        layout.node_dof(node, solver::NodeVariable::pressure),
        layout.node_dof(node, solver::NodeVariable::void_fraction),
        layout.node_dof(node, solver::NodeVariable::vapor_enthalpy),
        layout.node_dof(node, solver::NodeVariable::liquid_enthalpy),
        layout.wall_dof(wall),
    };
    for (std::size_t row = 0; row < rows_.size(); ++row) {
        for (std::size_t column = 0; column < columns.size(); ++column) {
            jacobian_slots_[row * columns.size() + column] =
                pattern.find_slot(rows_[row], columns[column]).value();
        }
    }
}

void BasicHeatWallStencil::assemble(
    const BasicHeatWallEvaluation& evaluation,
    solver::SparseSystem& system) const {
    const std::array residuals{
        -evaluation.vapor_heat_w,
        -evaluation.liquid_heat_w,
        evaluation.wall_residual_w,
    };
    for (std::size_t row = 0; row < rows_.size(); ++row) {
        system.add_residual(rows_[row], residuals[row]);
        const auto& derivatives = row == 0
            ? evaluation.d_vapor_heat
            : (row == 1 ? evaluation.d_liquid_heat : evaluation.d_wall_residual);
        const double sign = row < 2 ? -1.0 : 1.0;
        for (std::size_t column = 0; column < derivatives.size(); ++column) {
            system.add_jacobian(
                jacobian_slots_[row * derivatives.size() + column],
                sign * derivatives[column]);
        }
    }
}

}  // namespace pts::physics
