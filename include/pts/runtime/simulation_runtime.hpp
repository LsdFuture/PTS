#pragma once

#include "pts/model/boundary_program.hpp"
#include "pts/runtime/runtime_program.hpp"
#include "pts/solver/five_equation_network.hpp"

#include <cstdint>
#include <optional>
#include <string>

namespace pts::runtime {

// Complete committed-boundary checkpoint for one outer simulation interval.
// The runtime owns no model files or output streams; it only coordinates the
// physical state, solver state, and optional schema-v2 operating program.
struct SimulationRuntimeCheckpoint {
    core::ModelState committed_state;
    solver::NetworkStepperRuntimeState stepper_state;
    std::optional<RuntimeProgramState> program_state;
};

struct SimulationIntervalAttempt {
    solver::NetworkStepResult result;
    RuntimeIntervalTiming timing;
    std::string exception_detail;
};

// Executes the solver-facing part of a simulation interval. Command-line
// parsing, files, wall-clock scheduling, result publication, and user-facing
// stop policy remain application concerns.
class SimulationRuntime final {
public:
    SimulationRuntime(
        const model::CompiledNetwork& network,
        core::ModelState& committed_state,
        solver::FiveEquationNetworkStepper& stepper,
        double base_step_s,
        model::CompiledBoundaryProgram* boundary_program = nullptr,
        CompiledRuntimeProgram* runtime_program = nullptr);

    [[nodiscard]] SimulationRuntimeCheckpoint checkpoint() const;

    // Restores one atomic committed boundary and reapplies the corresponding
    // held boundary/device outputs. Used after a wall-clock rejection or a
    // retry at a lower simulation-speed multiplier.
    void restore(const SimulationRuntimeCheckpoint& checkpoint);

    // Advances [begin_cycle, end_cycle]. All exceptions are converted into a
    // solver-failure result so applications have one failure path.
    [[nodiscard]] SimulationIntervalAttempt advance_interval(
        std::uint64_t begin_cycle,
        std::uint64_t end_cycle,
        const solver::NetworkStepSettings& settings,
        bool collect_timing);

private:
    const model::CompiledNetwork& network_;
    core::ModelState& committed_state_;
    solver::FiveEquationNetworkStepper& stepper_;
    double base_step_s_{};
    model::CompiledBoundaryProgram* boundary_program_{};
    CompiledRuntimeProgram* runtime_program_{};
};

}  // namespace pts::runtime
