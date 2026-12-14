#pragma once

#include "pts/core/state.hpp"
#include "pts/physics/interfacial_heat.hpp"
#include "pts/solver/assembly.hpp"
#include "pts/thermo/phase_state.hpp"

#include <array>
#include <cstddef>

namespace pts::physics {

struct PhaseChangeParameters {
    bool enabled{};
    double evaporation_relaxation_s{0.1};
    double condensation_relaxation_s{0.1};
};

struct PhaseChangeInput {
    core::NodeState state;
    thermo::PhaseState vapor;
    thermo::PhaseState liquid;
    thermo::SaturationState saturation;
    PhaseChangeParameters parameters;
    double step_s{};
    // Volumetric wall heat assigned to each phase. Positive liquid-side heat
    // drives evaporation; negative vapor-side heat drives condensation using
    // the current saturation latent heat. Other signs remain sensible heat.
    double vapor_wall_heat_w_m3{};
    double liquid_wall_heat_w_m3{};
};

struct PhaseChangeEvaluation {
    double evaporation_rate_kg_m3_s{};
    double condensation_rate_kg_m3_s{};
    double mass_transfer_kg_m3_s{};
    // Diagnostic donor enthalpy for the net transfer direction. The energy
    // source below retains separate evaporation and condensation terms, so it
    // remains physical when both relaxation processes are simultaneously
    // active and nearly cancel in net mass.
    double interface_enthalpy_j_kg{};
    double vapor_energy_source_w_m3{};
    double liquid_energy_source_w_m3{};
    // Derivatives use [p, alpha, h_g, h_l].
    std::array<double, 4> d_mass_transfer{};
    std::array<double, 4> d_vapor_energy_source{};
    std::array<double, 4> d_liquid_energy_source{};
    // Wall-heat derivative order: [vapor-side heat, liquid-side heat].
    // Heat inputs use volumetric units, so the mass derivative has kg/J.
    std::array<double, 2> d_mass_transfer_d_wall_heat{};
    std::array<double, 2> d_vapor_energy_source_d_wall_heat{};
    std::array<double, 2> d_liquid_energy_source_d_wall_heat{};
};

[[nodiscard]] PhaseChangeEvaluation evaluate_phase_change(
    const PhaseChangeInput& input);

// Coupled saturated-interface heat and mass exchange. The supplied overall
// conductance is represented by equal phase-side resistances (each 2*K).
// Both film heat fluxes and their latent mass transfer share the same donor
// availability factor, in addition to the existing bulk/wall relaxation.
// Returned energy includes sensible interfacial heat;
// do not assemble evaluate_interfacial_heat a second time. K=0 retains the
// original bulk/wall relaxation exactly. Requires phase change to be enabled.
[[nodiscard]] PhaseChangeEvaluation evaluate_interfacial_phase_exchange(
    const PhaseChangeInput& input,
    InterfacialHeatParameters heat);

// Evaluates only the latent transfer caused by assigned wall heat. This is
// used by a finite thermal connection whose heat flow is itself an algebraic
// Newton unknown; bulk superheat/subcooling relaxation remains owned by the
// control-volume equation block and must not be counted twice.
[[nodiscard]] PhaseChangeEvaluation evaluate_wall_driven_phase_change(
    const PhaseChangeInput& input);

class NodePhaseChangeStencil {
public:
    NodePhaseChangeStencil(std::size_t node, const solver::CscPattern& pattern);

    void assemble(
        double volume_m3,
        const PhaseChangeEvaluation& evaluation,
        solver::SparseSystem& system) const;

private:
    std::array<std::size_t, 4> rows_{};
    std::array<std::size_t, 16> jacobian_slots_{};
};

}  // namespace pts::physics
