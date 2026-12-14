#include "pts/physics/interfacial_heat.hpp"

#include <cmath>
#include <stdexcept>

namespace pts::physics {

InterfacialHeatEvaluation evaluate_interfacial_heat(
    const thermo::PhaseState& vapor,
    const thermo::PhaseState& liquid,
    const InterfacialHeatParameters parameters) {
    if (!std::isfinite(parameters.coefficient_w_m3_k) ||
        parameters.coefficient_w_m3_k < 0.0) {
        throw std::invalid_argument(
            "interfacial heat coefficient must be finite and non-negative");
    }
    const double coefficient = parameters.coefficient_w_m3_k;
    const double vapor_source =
        coefficient * (liquid.temperature_k - vapor.temperature_k);
    const std::array<double, 4> derivative{
        coefficient *
            (liquid.d_temperature_d_pressure - vapor.d_temperature_d_pressure),
        0.0,
        -coefficient * vapor.d_temperature_d_enthalpy,
        coefficient * liquid.d_temperature_d_enthalpy,
    };
    std::array<double, 4> opposite{};
    for (std::size_t index = 0; index < derivative.size(); ++index) {
        opposite[index] = -derivative[index];
    }
    return {
        .vapor_energy_source_w_m3 = vapor_source,
        .liquid_energy_source_w_m3 = -vapor_source,
        .d_vapor_energy_source = derivative,
        .d_liquid_energy_source = opposite,
    };
}

NodeInterfacialHeatStencil::NodeInterfacialHeatStencil(
    const std::size_t node,
    const solver::CscPattern& pattern) {
    const solver::DofLayout& layout = pattern.layout();
    rows_[0] = layout.node_row(node, solver::NodeEquation::vapor_energy);
    rows_[1] = layout.node_row(node, solver::NodeEquation::liquid_energy);
    for (std::size_t row = 0; row < rows_.size(); ++row) {
        for (std::size_t column = 0; column < 4; ++column) {
            jacobian_slots_[row * 4 + column] = *pattern.find_slot(
                rows_[row],
                layout.node_dof(
                    node, static_cast<solver::NodeVariable>(column)));
        }
    }
}

void NodeInterfacialHeatStencil::assemble(
    const double volume_m3,
    const InterfacialHeatEvaluation& evaluation,
    solver::SparseSystem& system) const {
    if (!std::isfinite(volume_m3) || volume_m3 <= 0.0) {
        throw std::invalid_argument(
            "interfacial-heat node volume must be finite and positive");
    }
    const std::array<double, 2> sources{
        evaluation.vapor_energy_source_w_m3 * volume_m3,
        evaluation.liquid_energy_source_w_m3 * volume_m3,
    };
    for (std::size_t row = 0; row < rows_.size(); ++row) {
        system.add_residual(rows_[row], -sources[row]);
        const auto& derivatives = row == 0
            ? evaluation.d_vapor_energy_source
            : evaluation.d_liquid_energy_source;
        for (std::size_t column = 0; column < 4; ++column) {
            system.add_jacobian(
                jacobian_slots_[row * 4 + column],
                -volume_m3 * derivatives[column]);
        }
    }
}

}  // namespace pts::physics
