#pragma once

#include "model_execution_internal.hpp"

#include "pts/runtime/snapshot.hpp"

#include <chrono>
#include <cstdint>
#include <filesystem>
#include <optional>
#include <string>
#include <string_view>

namespace pts::application {

[[nodiscard]] nlohmann::json nonlinear_trial_report(
    const solver::NetworkStepResult& result);

struct ModelRunStatusContext {
    std::string model_id;
    std::string run_mode;
    std::string deadline_miss_policy;
    std::string realtime_nonlinear_policy;
    bool guarded_approximation_enabled{};
    double guarded_approximation_soft_deadline_s{};
    std::uint32_t maximum_consecutive_deadline_overruns{};
    double maximum_realtime_lag_s{};
    std::uint32_t maximum_consecutive_approximate_steps{};
    std::uint32_t maximum_approximate_steps_per_second{};
    std::uint64_t start_cycle{};
    std::uint64_t target_cycle{};
    double base_step_s{};
    std::chrono::steady_clock::time_point execution_started;
    std::filesystem::path trajectory_output;
    std::filesystem::path engineering_output;
    std::filesystem::path timing_report_output;
};

struct ModelRunStatusSnapshot {
    runtime::SimulationSpeedState speed;
    std::uint64_t speed_retry_count{};
    std::uint64_t solver_macro_step_count{};
    std::uint64_t approximate_step_count{};
    std::uint32_t consecutive_approximate_steps{};
    std::uint32_t maximum_observed_consecutive_approximate_steps{};
    std::uint64_t numerical_boundary_projection_count{};
    bool solver_warning_active{};
    std::uint64_t last_solver_warning_cycle{};
    std::string_view last_solver_warning_code;
    std::string_view last_solver_warning_detail;
    double last_solver_warning_scaled_residual{};
    double last_solver_warning_normalized_increment{};
    double last_solver_warning_residual_ratio{};
    std::uint64_t deadline_overrun_count{};
    std::uint64_t continued_deadline_overrun_count{};
    std::uint64_t deadline_recovery_progress_count{};
    std::uint32_t maximum_observed_consecutive_deadline_overruns{};
    std::uint32_t
        maximum_observed_consecutive_unrecovering_deadline_overruns{};
    std::uint32_t consecutive_unrecovering_deadline_overruns{};
    std::uint64_t absolute_timeline_catchup_cycles{};
    double current_release_lag_us{};
    double maximum_release_lag_us{};
    std::string_view deadline_overrun_attribution;
    std::uint64_t deadline_baseline_median_process_cpu_cycles{};
    std::uint64_t deadline_baseline_p99_process_cpu_cycles{};
    double deadline_process_cpu_cycle_ratio_to_median{};
    runtime::RunStatusCode status{runtime::RunStatusCode::running};
    bool sample_fresh{};
    std::uint64_t committed_cycle{};
    std::uint64_t attempted_cycle{};
    std::string_view reason;
    std::string_view detail;
    solver::NetworkFailureKind solver_failure_kind{solver::NetworkFailureKind::none};
    solver::NonlinearTrialRejectionKind last_trial_rejection_kind{solver::NonlinearTrialRejectionKind::none};
    std::filesystem::path diagnostic_package;
};

[[nodiscard]] nlohmann::json make_model_run_status_report(
    const ModelRunStatusContext& context,
    const ModelRunStatusSnapshot& snapshot);

struct ModelRunFailurePackageRequest {
    const std::filesystem::path& directory;
    const model::CompiledNetwork& compiled;
    const core::ModelState& committed_state;
    const solver::NetworkStepperRuntimeState& stepper_state;
    const std::optional<runtime::RuntimeProgramState>& runtime_program_state;
    const nlohmann::json& solver_document;
    const nlohmann::json* scenario_document{};
    const runtime::SnapshotBinding& snapshot_binding;
    const solver::NetworkStepResult& result;
    const runtime::WindowsSchedulingReport& scheduling_report;
    const nlohmann::json& status_report;
    runtime::RunStatusCode stop_status{runtime::RunStatusCode::stopped_solver_failure};
    std::uint64_t attempted_cycle{};
    double outer_step_s{};
    std::string_view reason;
    std::string_view detail;
    double outer_wall_time_us{};
    double coordination_thread_cpu_time_us{};
    std::uint64_t process_cpu_cycle_delta{};
    double release_lateness_us{};
    double publication_lateness_us{};
    std::string_view deadline_miss_policy;
    std::uint32_t maximum_consecutive_deadline_overruns{};
    double maximum_realtime_lag_s{};
    double maximum_release_lag_us{};
    std::uint64_t absolute_timeline_catchup_cycles{};
    std::string_view deadline_overrun_attribution;
    std::uint64_t deadline_baseline_median_process_cpu_cycles{};
    std::uint64_t deadline_baseline_p99_process_cpu_cycles{};
    double deadline_process_cpu_cycle_ratio_to_median{};
    std::uint64_t deadline_overrun_count{};
    std::uint64_t continued_deadline_overrun_count{};
    std::uint64_t deadline_recovery_progress_count{};
    std::uint32_t consecutive_deadline_overruns{};
    std::uint32_t consecutive_unrecovering_deadline_overruns{};
    std::uint32_t
        maximum_observed_consecutive_unrecovering_deadline_overruns{};
    bool release_lag_improving{};
};

void write_model_run_failure_package(
    const ModelRunFailurePackageRequest& request);

}  // namespace pts::application

