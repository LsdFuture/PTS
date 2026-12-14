#include "pts/physics/inventory.hpp"

#include <cmath>
#include <stdexcept>
#include <string>

namespace pts::physics {
namespace {

constexpr std::size_t width = 4;

void require_finite(const double value, const char* const name) {
    if (!std::isfinite(value)) {
        throw std::invalid_argument(std::string(name) + " must be finite");
    }
}

}  // namespace

double InventoryEvaluation::derivative(
    const std::size_t row,
    const std::size_t column) const {
    if (row >= width || column >= width) {
        throw std::out_of_range("inventory Jacobian index is outside 4x4 block");
    }
    return jacobian[row * width + column];
}

InventoryEvaluation evaluate_inventory(
    const double volume_m3,
    const core::NodeState& state,
    const DensityState vapor,
    const DensityState liquid) {
    require_finite(volume_m3, "volume");
    require_finite(state.pressure_pa, "pressure");
    require_finite(state.void_fraction, "void fraction");
    require_finite(state.vapor_enthalpy_j_kg, "vapor enthalpy");
    require_finite(state.liquid_enthalpy_j_kg, "liquid enthalpy");
    require_finite(vapor.density_kg_m3, "vapor density");
    require_finite(vapor.d_density_d_pressure, "vapor density pressure derivative");
    require_finite(vapor.d_density_d_enthalpy, "vapor density enthalpy derivative");
    require_finite(liquid.density_kg_m3, "liquid density");
    require_finite(liquid.d_density_d_pressure, "liquid density pressure derivative");
    require_finite(liquid.d_density_d_enthalpy, "liquid density enthalpy derivative");
    if (volume_m3 <= 0.0 || state.pressure_pa <= 0.0 ||
        state.void_fraction < 0.0 || state.void_fraction > 1.0 ||
        vapor.density_kg_m3 <= 0.0 || liquid.density_kg_m3 <= 0.0) {
        throw std::invalid_argument("inventory state is outside its physical domain");
    }

    const double alpha_g = state.void_fraction;
    const double alpha_l = 1.0 - alpha_g;
    const double p = state.pressure_pa;
    const double h_g = state.vapor_enthalpy_j_kg;
    const double h_l = state.liquid_enthalpy_j_kg;
    const double rho_g = vapor.density_kg_m3;
    const double rho_l = liquid.density_kg_m3;

    InventoryEvaluation result;
    result.values = {
        volume_m3 * alpha_g * rho_g,
        volume_m3 * alpha_l * rho_l,
        volume_m3 * alpha_g * (rho_g * h_g - p),
        volume_m3 * alpha_l * (rho_l * h_l - p),
    };

    result.jacobian = {
        volume_m3 * alpha_g * vapor.d_density_d_pressure,
        volume_m3 * rho_g,
        volume_m3 * alpha_g * vapor.d_density_d_enthalpy,
        0.0,

        volume_m3 * alpha_l * liquid.d_density_d_pressure,
        -volume_m3 * rho_l,
        0.0,
        volume_m3 * alpha_l * liquid.d_density_d_enthalpy,

        volume_m3 * alpha_g * (vapor.d_density_d_pressure * h_g - 1.0),
        volume_m3 * (rho_g * h_g - p),
        volume_m3 * alpha_g * (vapor.d_density_d_enthalpy * h_g + rho_g),
        0.0,

        volume_m3 * alpha_l * (liquid.d_density_d_pressure * h_l - 1.0),
        -volume_m3 * (rho_l * h_l - p),
        0.0,
        volume_m3 * alpha_l * (liquid.d_density_d_enthalpy * h_l + rho_l),
    };
    return result;
}

NodeInventoryStencil::NodeInventoryStencil(
    const std::size_t node,
    const solver::CscPattern& pattern) {
    const solver::DofLayout& layout = pattern.layout();
    for (std::size_t row = 0; row < width; ++row) {
        rows_[row] = layout.node_row(node, static_cast<solver::NodeEquation>(row));
        for (std::size_t column = 0; column < width; ++column) {
            const std::size_t global_column =
                layout.node_dof(node, static_cast<solver::NodeVariable>(column));
            const auto slot = pattern.find_slot(rows_[row], global_column);
            if (!slot.has_value()) {
                throw std::logic_error("compiled pattern is missing node inventory block");
            }
            jacobian_slots_[row * width + column] = *slot;
        }
    }
}

void NodeInventoryStencil::assemble_backward_euler(
    const std::array<double, 4>& previous_inventory,
    const InventoryEvaluation& candidate,
    const double step_s,
    solver::SparseSystem& system) const {
    if (!std::isfinite(step_s) || step_s <= 0.0) {
        throw std::invalid_argument("backward-Euler step must be finite and positive");
    }
    const double inverse_step = 1.0 / step_s;
    for (std::size_t row = 0; row < width; ++row) {
        system.add_residual(
            rows_[row], (candidate.values[row] - previous_inventory[row]) * inverse_step);
        for (std::size_t column = 0; column < width; ++column) {
            system.add_jacobian(
                jacobian_slots_[row * width + column],
                candidate.derivative(row, column) * inverse_step);
        }
    }
}

NodePressureWorkStencil::NodePressureWorkStencil(
    const std::size_t node,
    const solver::CscPattern& pattern) {
    const solver::DofLayout& layout = pattern.layout();
    vapor_energy_row_ = layout.node_row(node, solver::NodeEquation::vapor_energy);
    liquid_energy_row_ = layout.node_row(node, solver::NodeEquation::liquid_energy);
    const std::size_t pressure = layout.node_dof(node, solver::NodeVariable::pressure);
    const std::size_t void_fraction =
        layout.node_dof(node, solver::NodeVariable::void_fraction);
    vapor_pressure_slot_ = *pattern.find_slot(vapor_energy_row_, pressure);
    vapor_void_slot_ = *pattern.find_slot(vapor_energy_row_, void_fraction);
    liquid_pressure_slot_ = *pattern.find_slot(liquid_energy_row_, pressure);
    liquid_void_slot_ = *pattern.find_slot(liquid_energy_row_, void_fraction);
}

void NodePressureWorkStencil::assemble_backward_euler(
    const double volume_m3,
    const double previous_void_fraction,
    const core::NodeState& candidate,
    const double step_s,
    solver::SparseSystem& system) const {
    if (!std::isfinite(volume_m3) || volume_m3 <= 0.0 ||
        !std::isfinite(previous_void_fraction) || previous_void_fraction < 0.0 ||
        previous_void_fraction > 1.0 || !std::isfinite(step_s) || step_s <= 0.0) {
        throw std::invalid_argument("pressure-work state is outside its physical domain");
    }
    const double volume_rate =
        volume_m3 * (candidate.void_fraction - previous_void_fraction) / step_s;
    const double work = candidate.pressure_pa * volume_rate;
    const double d_work_d_pressure = volume_rate;
    const double d_work_d_void = candidate.pressure_pa * volume_m3 / step_s;
    system.add_residual(vapor_energy_row_, work);
    system.add_residual(liquid_energy_row_, -work);
    system.add_jacobian(vapor_pressure_slot_, d_work_d_pressure);
    system.add_jacobian(vapor_void_slot_, d_work_d_void);
    system.add_jacobian(liquid_pressure_slot_, -d_work_d_pressure);
    system.add_jacobian(liquid_void_slot_, -d_work_d_void);
}

}  // namespace pts::physics
