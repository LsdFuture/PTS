#pragma once

#include "pts/core/state.hpp"
#include "pts/solver/assembly.hpp"

#include <array>
#include <cstddef>

namespace pts::physics {

struct DensityState {
    double density_kg_m3{};
    double d_density_d_pressure{};
    double d_density_d_enthalpy{};
};

struct InventoryEvaluation {
    // Row order: vapor mass, liquid mass, vapor internal energy, liquid internal energy.
    std::array<double, 4> values{};
    // Row-major derivatives against [p, alpha, h_g, h_l].
    std::array<double, 16> jacobian{};

    [[nodiscard]] double derivative(std::size_t row, std::size_t column) const;
};

[[nodiscard]] InventoryEvaluation evaluate_inventory(
    double volume_m3,
    const core::NodeState& state,
    DensityState vapor,
    DensityState liquid);

class NodeInventoryStencil {
public:
    NodeInventoryStencil(
        std::size_t node,
        const solver::CscPattern& pattern);

    void assemble_backward_euler(
        const std::array<double, 4>& previous_inventory,
        const InventoryEvaluation& candidate,
        double step_s,
        solver::SparseSystem& system) const;

private:
    std::array<std::size_t, 4> rows_{};
    std::array<std::size_t, 16> jacobian_slots_{};
};

class NodePressureWorkStencil {
public:
    NodePressureWorkStencil(
        std::size_t node,
        const solver::CscPattern& pattern);

    // Adds +p*d(alpha*V)/dt to vapor energy and the exact opposite to liquid energy.
    void assemble_backward_euler(
        double volume_m3,
        double previous_void_fraction,
        const core::NodeState& candidate,
        double step_s,
        solver::SparseSystem& system) const;

private:
    std::size_t vapor_energy_row_{};
    std::size_t liquid_energy_row_{};
    std::size_t vapor_pressure_slot_{};
    std::size_t vapor_void_slot_{};
    std::size_t liquid_pressure_slot_{};
    std::size_t liquid_void_slot_{};
};

}  // namespace pts::physics
