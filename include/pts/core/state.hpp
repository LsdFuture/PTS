#pragma once

#include <cstdint>
#include <vector>

namespace pts::core {

struct NodeState {
    double pressure_pa{};
    double void_fraction{};
    double vapor_enthalpy_j_kg{};
    double liquid_enthalpy_j_kg{};
};

struct FlowState {
    double mass_flow_kg_s{};
};

struct WallState {
    double temperature_k{};
};

struct ModelState {
    std::vector<NodeState> nodes;
    std::vector<FlowState> flows;
    std::uint64_t committed_cycle{};
    std::vector<WallState> walls;
    // Built-in device equation blocks use this fixed, compiler-ordered scalar
    // state. It contains both differential coordinates and committed algebraic
    // guesses; the owning block provides typed metadata and validity checks.
    std::vector<double> device_values;
};

struct ResidualNorms {
    double scaled_l2{};
    double scaled_infinity{};
};

}  // namespace pts::core
