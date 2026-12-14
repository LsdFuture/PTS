#include "pts/runtime/simulation_runtime.hpp"

#include <chrono>
#include <stdexcept>
#include <utility>

namespace pts::runtime {

SimulationRuntime::SimulationRuntime(
    const model::CompiledNetwork& network,
    core::ModelState& committed_state,
    solver::FiveEquationNetworkStepper& stepper,
    const double base_step_s,
    model::CompiledBoundaryProgram* const boundary_program,
    CompiledRuntimeProgram* const runtime_program)
    : network_(network),
      committed_state_(committed_state),
      stepper_(stepper),
      base_step_s_(base_step_s),
      boundary_program_(boundary_program),
      runtime_program_(runtime_program) {
    if (!(base_step_s_ > 0.0)) {
        throw std::invalid_argument(
            "simulation runtime base step must be positive");
    }
    if (boundary_program_ != nullptr && runtime_program_ != nullptr) {
        throw std::invalid_argument(
            "simulation runtime accepts only one operating program");
    }
}

SimulationRuntimeCheckpoint SimulationRuntime::checkpoint() const {
    return {
        .committed_state = committed_state_,
        .stepper_state = stepper_.runtime_state(),
        .program_state = runtime_program_ != nullptr
            ? std::optional{runtime_program_->runtime_state()}
            : std::nullopt,
    };
}

void SimulationRuntime::restore(
    const SimulationRuntimeCheckpoint& checkpoint) {
    if ((runtime_program_ != nullptr) != checkpoint.program_state.has_value()) {
        throw std::invalid_argument(
            "simulation runtime checkpoint program shape does not match");
    }

    committed_state_ = checkpoint.committed_state;
    stepper_.restore_runtime_state(checkpoint.stepper_state);
    if (runtime_program_ != nullptr) {
        runtime_program_->restore_runtime_state(
            *checkpoint.program_state,
            committed_state_.committed_cycle);
        runtime_program_->reapply_committed_outputs(
            network_, committed_state_.committed_cycle, stepper_);
    } else if (boundary_program_ != nullptr) {
        boundary_program_->apply(
            network_,
            static_cast<double>(committed_state_.committed_cycle) *
                base_step_s_,
            stepper_);
    }
}

SimulationIntervalAttempt SimulationRuntime::advance_interval(
    const std::uint64_t begin_cycle,
    const std::uint64_t end_cycle,
    const solver::NetworkStepSettings& settings,
    const bool collect_timing) {
    SimulationIntervalAttempt attempt;
    try {
        if (begin_cycle != committed_state_.committed_cycle) {
            throw std::invalid_argument(
                "simulation interval must begin at the committed cycle");
        }
        if (begin_cycle >= end_cycle ||
            settings.committed_cycle_increment != end_cycle - begin_cycle) {
            throw std::invalid_argument(
                "simulation interval length must match the cycle increment");
        }

        const auto boundary_prepare_started = collect_timing
            ? std::chrono::steady_clock::now()
            : std::chrono::steady_clock::time_point{};
        if (runtime_program_ != nullptr) {
            attempt.result = step_runtime_interval(
                network_,
                begin_cycle,
                end_cycle,
                *runtime_program_,
                stepper_,
                committed_state_,
                settings,
                collect_timing ? &attempt.timing : nullptr);
        } else {
            if (boundary_program_ != nullptr) {
                boundary_program_->apply(
                    network_,
                    static_cast<double>(end_cycle) * base_step_s_,
                    stepper_);
                if (collect_timing) {
                    attempt.timing.control_prepare =
                        std::chrono::steady_clock::now() -
                        boundary_prepare_started;
                }
            }
            const auto solver_started = collect_timing
                ? std::chrono::steady_clock::now()
                : std::chrono::steady_clock::time_point{};
            try {
                attempt.result = stepper_.step(committed_state_, settings);
            } catch (...) {
                if (collect_timing) {
                    attempt.timing.solver_step =
                        std::chrono::steady_clock::now() - solver_started;
                }
                throw;
            }
            if (collect_timing) {
                attempt.timing.solver_step =
                    std::chrono::steady_clock::now() - solver_started;
            }
        }
    } catch (const std::exception& error) {
        attempt.result.report.status = StepStatus::solver_failure;
        attempt.result.report.reason = "RUNTIME_CYCLE_EXCEPTION";
        attempt.result.report.cycle = committed_state_.committed_cycle;
        attempt.exception_detail = error.what();
    } catch (...) {
        attempt.result.report.status = StepStatus::solver_failure;
        attempt.result.report.reason = "RUNTIME_CYCLE_EXCEPTION";
        attempt.result.report.cycle = committed_state_.committed_cycle;
        attempt.exception_detail =
            "unknown exception during runtime cycle";
    }
    return attempt;
}

}  // namespace pts::runtime
