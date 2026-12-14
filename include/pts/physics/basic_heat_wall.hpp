#pragma once

#include "pts/core/state.hpp"
#include "pts/solver/assembly.hpp"
#include "pts/thermo/phase_state.hpp"

#include <array>
#include <cstddef>

namespace pts::physics {

struct BasicHeatWallParameters {
    double heat_capacity_j_k{};
    double vapor_conductance_w_k{};
    double liquid_conductance_w_k{};
};

struct BasicHeatWallEvaluation {
    double vapor_heat_w{};
    double liquid_heat_w{};
    double wall_residual_w{};
    // Derivative order: [p, alpha, h_g, h_l, T_wall].
    std::array<double, 5> d_vapor_heat{};
    std::array<double, 5> d_liquid_heat{};
    std::array<double, 5> d_wall_residual{};
};

[[nodiscard]] BasicHeatWallEvaluation evaluate_basic_heat_wall(
    const core::NodeState& node,
    const thermo::PhaseState& vapor,
    const thermo::PhaseState& liquid,
    double previous_wall_temperature_k,
    double wall_temperature_k,
    double external_heat_w,
    double step_s,
    BasicHeatWallParameters parameters);

class BasicHeatWallStencil {
public:
    BasicHeatWallStencil(
        std::size_t wall,
        std::size_t node,
        const solver::CscPattern& pattern);

    void assemble(
        const BasicHeatWallEvaluation& evaluation,
        solver::SparseSystem& system) const;

private:
    std::array<std::size_t, 3> rows_{};
    std::array<std::size_t, 15> jacobian_slots_{};
};

}  // namespace pts::physics
