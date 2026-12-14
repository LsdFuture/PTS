#pragma once

#include "pts/solver/assembly.hpp"
#include "pts/thermo/phase_state.hpp"

#include <array>
#include <cstddef>

namespace pts::physics {

struct InterfacialHeatParameters {
    double coefficient_w_m3_k{};
};

struct InterfacialHeatEvaluation {
    double vapor_energy_source_w_m3{};
    double liquid_energy_source_w_m3{};
    // Derivatives use [p, alpha, h_g, h_l].
    std::array<double, 4> d_vapor_energy_source{};
    std::array<double, 4> d_liquid_energy_source{};
};

[[nodiscard]] InterfacialHeatEvaluation evaluate_interfacial_heat(
    const thermo::PhaseState& vapor,
    const thermo::PhaseState& liquid,
    InterfacialHeatParameters parameters);

class NodeInterfacialHeatStencil {
public:
    NodeInterfacialHeatStencil(std::size_t node, const solver::CscPattern& pattern);

    void assemble(
        double volume_m3,
        const InterfacialHeatEvaluation& evaluation,
        solver::SparseSystem& system) const;

private:
    std::array<std::size_t, 2> rows_{};
    std::array<std::size_t, 8> jacobian_slots_{};
};

}  // namespace pts::physics
