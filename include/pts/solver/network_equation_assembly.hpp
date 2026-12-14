#pragma once

#include "pts/core/state.hpp"
#include "pts/physics/homogeneous_flow.hpp"
#include "pts/thermo/phase_state.hpp"

#include <array>
#include <cstddef>
#include <cstdint>
#include <memory>
#include <utility>
#include <vector>

namespace pts::solver {

class FiveEquationNetworkStepper;
class DeviceEquationAssemblyEvaluator;
struct NetworkStepResult;

// Preallocated numeric data shared by all assembly stages for one compiled
// network. These arrays describe only the current Newton candidate and its
// backward-Euler reference; committed observations remain owned by the
// stepper. prepare() may be called during solver preparation, never from the
// fixed-period assembly path.
struct NetworkAssemblyWorkspace {
    std::vector<double> active_flow_local_loss_coefficients;
    std::vector<physics::HomogeneousFlowEvaluation> latest_flow_evaluations;
    std::vector<thermo::PhaseState> vapor_properties;
    std::vector<thermo::PhaseState> liquid_properties;
    std::vector<thermo::SaturationState> saturation_properties;
    std::vector<std::array<double, 4>> previous_inventories;
    // Candidate-only volume fraction estimated from the assembled absent-phase
    // influx. Never a committed state or a replacement for a balance equation.
    std::vector<double> transport_appearance_seed;
    // Only the pending thermal appearances in this substep. Not committed or
    // used to form the old-time inventories.
    std::vector<std::pair<std::size_t, core::NodeState>> thermal_appearance_guesses;

    void prepare(std::size_t node_count, std::size_t flow_count);
};

// Owns the ordered equation-assembly pipeline used by the five-equation
// network solver. The stepper remains the public facade and nonlinear driver;
// this component is deliberately internal to the solver layer so assembly can
// evolve independently without exposing its work buffers to runtime callers.
class NetworkEquationAssembly final {
public:
    NetworkEquationAssembly(
        FiveEquationNetworkStepper& stepper,
        std::size_t maximum_lanes,
        std::vector<std::uint64_t> worker_affinity_masks) noexcept;
    ~NetworkEquationAssembly();

    void prepare(std::size_t node_count, std::size_t flow_count);

    [[nodiscard]] std::size_t device_assembly_lane_count() const noexcept;

    [[nodiscard]] NetworkAssemblyWorkspace& workspace() noexcept {
        return workspace_;
    }

    [[nodiscard]] const NetworkAssemblyWorkspace& workspace() const noexcept {
        return workspace_;
    }

    void assemble(
        const core::ModelState& previous,
        const core::ModelState& candidate,
        double step_s,
        NetworkStepResult* profiling_result = nullptr);

private:
    FiveEquationNetworkStepper& stepper_;
    std::size_t maximum_lanes_{};
    std::vector<std::uint64_t> worker_affinity_masks_;
    NetworkAssemblyWorkspace workspace_;
    std::unique_ptr<DeviceEquationAssemblyEvaluator> device_assembly_;
};

}  // namespace pts::solver
