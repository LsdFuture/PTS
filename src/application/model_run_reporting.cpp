#include "model_run_reporting.hpp"

#include <chrono>
#include <filesystem>
#include <stdexcept>
#include <string>
#include <utility>

namespace pts::application {

nlohmann::json nonlinear_trial_report(const solver::NetworkStepResult& result) {
    auto trials = nlohmann::json::array();
    for (const auto& trial : result.nonlinear_trial_profile) {
        trials.push_back({
            {"substep_attempt", trial.substep_attempt},
            {"iteration", trial.iteration}, {"trial", trial.trial},
            {"damping", trial.damping}, {"current_residual", trial.current_residual},
            {"trial_residual", trial.trial_residual}, {"full_increment", trial.full_increment},
            {"outcome", trial.outcome}, {"dominant_equation", trial.dominant_equation},
            {"dominant_unscaled_residual", trial.dominant_unscaled_residual},
            {"largest_increment_variable", trial.largest_increment_variable},
            {"rejection_detail", trial.rejection_detail}});
    }
    return trials;
}

nlohmann::json make_model_run_status_report(
    const ModelRunStatusContext& context,
    const ModelRunStatusSnapshot& snapshot) {
    return {
        {"schema_version", 1},
        {"model_id", context.model_id},
        {"run_mode", context.run_mode},
        {"requested_simulation_speed",
         std::string(runtime::to_string(snapshot.speed.requested))},
        {"active_simulation_speed",
         std::string(runtime::to_string(snapshot.speed.active))},
        {"minimum_simulation_speed",
         std::string(runtime::to_string(snapshot.speed.minimum_active))},
        {"speed_fallback_count", snapshot.speed.fallback_count},
        {"speed_recovery_count", snapshot.speed.recovery_count},
        {"speed_retry_count", snapshot.speed_retry_count},
        {"solver_macro_steps", snapshot.solver_macro_step_count},
        {"deadline_miss_policy", context.deadline_miss_policy},
        {"realtime_nonlinear_policy", context.realtime_nonlinear_policy},
        {"guarded_approximation_enabled",
         context.guarded_approximation_enabled},
        {"guarded_approximation_soft_deadline_ms",
         context.guarded_approximation_soft_deadline_s * 1.0e3},
        {"approximate_step_count", snapshot.approximate_step_count},
        {"consecutive_approximate_steps",
         snapshot.consecutive_approximate_steps},
        {"maximum_observed_consecutive_approximate_steps",
         snapshot.maximum_observed_consecutive_approximate_steps},
        {"maximum_consecutive_approximate_steps",
         context.maximum_consecutive_approximate_steps},
        {"maximum_approximate_steps_per_second",
         context.maximum_approximate_steps_per_second},
        {"numerical_boundary_projection_count",
         snapshot.numerical_boundary_projection_count},
        {"solver_warning_active", snapshot.solver_warning_active},
        {"last_solver_warning_cycle", snapshot.last_solver_warning_cycle},
        {"last_solver_warning_code",
         std::string(snapshot.last_solver_warning_code)},
        {"last_solver_warning_detail",
         std::string(snapshot.last_solver_warning_detail)},
        {"last_solver_warning_scaled_residual_inf",
         snapshot.last_solver_warning_scaled_residual},
        {"last_solver_warning_normalized_increment",
         snapshot.last_solver_warning_normalized_increment},
        {"last_solver_warning_residual_ratio",
         snapshot.last_solver_warning_residual_ratio},
        {"maximum_consecutive_deadline_overruns",
         context.maximum_consecutive_deadline_overruns},
        {"maximum_realtime_lag_ms",
         context.maximum_realtime_lag_s * 1.0e3},
        {"deadline_overrun_count", snapshot.deadline_overrun_count},
        {"continued_deadline_overrun_count",
         snapshot.continued_deadline_overrun_count},
        {"deadline_recovery_progress_count",
         snapshot.deadline_recovery_progress_count},
        {"maximum_observed_consecutive_deadline_overruns",
         snapshot.maximum_observed_consecutive_deadline_overruns},
        {"maximum_observed_consecutive_unrecovering_deadline_overruns",
         snapshot.maximum_observed_consecutive_unrecovering_deadline_overruns},
        {"consecutive_unrecovering_deadline_overruns",
         snapshot.consecutive_unrecovering_deadline_overruns},
        {"absolute_timeline_catchup_cycles",
         snapshot.absolute_timeline_catchup_cycles},
        {"current_release_lag_us", snapshot.current_release_lag_us},
        {"maximum_release_lag_us", snapshot.maximum_release_lag_us},
        {"deadline_overrun_attribution",
         std::string(snapshot.deadline_overrun_attribution)},
        {"deadline_baseline_median_process_cpu_cycles",
         snapshot.deadline_baseline_median_process_cpu_cycles},
        {"deadline_baseline_p99_process_cpu_cycles",
         snapshot.deadline_baseline_p99_process_cpu_cycles},
        {"deadline_process_cpu_cycle_ratio_to_median",
         snapshot.deadline_process_cpu_cycle_ratio_to_median},
        {"status", std::string(runtime::to_string(snapshot.status))},
        {"status_code", static_cast<std::uint32_t>(snapshot.status)},
        {"sample_fresh", snapshot.sample_fresh},
        {"start_cycle", context.start_cycle},
        {"committed_cycle", snapshot.committed_cycle},
        {"target_cycle", context.target_cycle},
        {"attempted_cycle", snapshot.attempted_cycle},
        {"simulation_time_s",
         static_cast<double>(snapshot.committed_cycle) * context.base_step_s},
        {"reason", std::string(snapshot.reason)},
        {"detail", std::string(snapshot.detail)},
        {"solver_failure_kind", std::string(solver::network_failure_kind_id(snapshot.solver_failure_kind))},
        {"last_trial_rejection_kind", std::string(solver::nonlinear_trial_rejection_kind_id(snapshot.last_trial_rejection_kind))},
        {"wall_elapsed_s",
         std::chrono::duration<double>(
             std::chrono::steady_clock::now() - context.execution_started)
             .count()},
        {"trajectory", context.trajectory_output.string()},
        {"engineering_output", context.engineering_output.string()},
        {"timing_report", context.timing_report_output.string()},
        {"diagnostic_package", snapshot.diagnostic_package.string()},
    };
}

void write_model_run_failure_package(
    const ModelRunFailurePackageRequest& request) {
    std::error_code directory_error;
    std::filesystem::create_directories(request.directory, directory_error);
    if (directory_error) {
        throw std::runtime_error(
            "cannot create failure diagnostic package: " +
            directory_error.message());
    }

    write_json_report(
        request.directory / "status.json",
        request.status_report,
        "diagnostic run status");
    write_json_report(
        request.directory / "committed-state.json",
        committed_state_report(request.compiled, request.committed_state),
        "diagnostic committed state");
    write_json_report(
        request.directory / "runtime-state.json",
        runtime_state_report(
            request.stepper_state, request.runtime_program_state),
        "diagnostic runtime state");
    write_json_report(
        request.directory / "solver-settings.json",
        request.solver_document,
        "diagnostic solver settings");
    if (request.scenario_document != nullptr) {
        write_json_report(
            request.directory / "input-program.json",
            *request.scenario_document,
            "diagnostic input program");
    }

    nlohmann::json failure{
        {"schema_version", 1},
        {"model_id", request.compiled.model_id},
        {"stop_status", std::string(runtime::to_string(request.stop_status))},
        {"sample_fresh", false},
        {"attempted_cycle", request.attempted_cycle},
        {"committed_cycle", request.committed_state.committed_cycle},
        {"simulation_time_s",
         static_cast<double>(request.committed_state.committed_cycle) *
             request.outer_step_s},
        {"reason", std::string(request.reason)},
        {"detail", std::string(request.detail)},
        {"step_status", std::string(step_status_name(request.result.report.status))},
        {"step_reason", std::string(request.result.report.reason)},
        {"solver_failure_kind", std::string(solver::network_failure_kind_id(request.result.failure_kind))},
        {"last_trial_rejection_kind", std::string(solver::nonlinear_trial_rejection_kind_id(request.result.last_trial_rejection_kind))},
        {"step_elapsed_us",
         std::chrono::duration<double, std::micro>(request.result.report.elapsed)
             .count()},
        {"outer_wall_time_us", request.outer_wall_time_us},
        {"coordination_thread_cpu_time_us",
         request.coordination_thread_cpu_time_us},
        {"process_cpu_cycle_delta", request.process_cpu_cycle_delta},
        {"release_lateness_us", request.release_lateness_us},
        {"publication_lateness_us", request.publication_lateness_us},
        {"deadline_miss_policy", std::string(request.deadline_miss_policy)},
        {"maximum_consecutive_deadline_overruns",
         request.maximum_consecutive_deadline_overruns},
        {"maximum_realtime_lag_ms",
         request.maximum_realtime_lag_s * 1.0e3},
        {"maximum_release_lag_us", request.maximum_release_lag_us},
        {"absolute_timeline_catchup_cycles",
         request.absolute_timeline_catchup_cycles},
        {"deadline_overrun_attribution",
         std::string(request.deadline_overrun_attribution)},
        {"deadline_baseline_median_process_cpu_cycles",
         request.deadline_baseline_median_process_cpu_cycles},
        {"deadline_baseline_p99_process_cpu_cycles",
         request.deadline_baseline_p99_process_cpu_cycles},
        {"deadline_process_cpu_cycle_ratio_to_median",
         request.deadline_process_cpu_cycle_ratio_to_median},
        {"deadline_overrun_count", request.deadline_overrun_count},
        {"continued_deadline_overrun_count",
         request.continued_deadline_overrun_count},
        {"deadline_recovery_progress_count",
         request.deadline_recovery_progress_count},
        {"consecutive_deadline_overruns",
         request.consecutive_deadline_overruns},
        {"consecutive_unrecovering_deadline_overruns",
         request.consecutive_unrecovering_deadline_overruns},
        {"maximum_observed_consecutive_unrecovering_deadline_overruns",
         request.maximum_observed_consecutive_unrecovering_deadline_overruns},
        {"release_lag_improving", request.release_lag_improving},
        {"scaled_residual_l2",
         request.result.report.residual_norms.scaled_l2},
        {"scaled_residual_infinity",
         request.result.report.residual_norms.scaled_infinity},
        {"newton_iterations", request.result.newton_iterations},
        {"linear_solves", request.result.linear_solves},
        {"line_search_trials", request.result.line_search_trials},
        {"substeps", request.result.substeps},
        {"nonlinear_substep_attempts",
         request.result.nonlinear_substep_attempts},
        {"iteration_history_truncated",
         request.result.nonlinear_iteration_history_truncated},
        {"iteration_history", nonlinear_iteration_report(request.result)},
        {"windows_scheduling",
         {{"priority_class",
           std::string(runtime::to_string(
               request.scheduling_report.priority_class))},
          {"pinned_physical_cores",
           request.scheduling_report.pinned_physical_cores},
          {"affinity_mask", request.scheduling_report.affinity_mask},
          {"core_allocation_policy",
           std::string(runtime::to_string(
               request.scheduling_report.core_allocation_policy))},
          {"coordinator_affinity_mask",
           request.scheduling_report.coordinator_affinity_mask},
          {"compute_affinity_masks",
           request.scheduling_report.compute_affinity_masks},
          {"compute_assignment", "preferred_cores_with_migration"},
          {"coordinator_assignment", "hard_affinity"},
          {"background_assignment", "hard_affinity"},
          {"background_affinity_mask",
           request.scheduling_report.background_affinity_mask},
          {"affinity_applies_to",
           request.scheduling_report.core_allocation_policy ==
                   runtime::WindowsCoreAllocationPolicy::role_based
               ? "process_and_thread_roles"
               : "entire_process"}}},
    };
    // Persist the failing cycle itself, regardless of which cycle was slowest.
    // Missing keys mean no trial profile was collected, not zero rejections.
    if (!request.result.nonlinear_trial_profile.empty() ||
        request.result.nonlinear_trial_profile_truncated) {
        failure["nonlinear_trials"] = nonlinear_trial_report(request.result);
        failure["nonlinear_trials_truncated"] = request.result.nonlinear_trial_profile_truncated;
    }
    write_json_report(
        request.directory / "failure.json",
        failure,
        "failure diagnostic");

    const auto diagnostic_snapshot = request.runtime_program_state.has_value()
        ? runtime::make_runtime_snapshot(
              request.snapshot_binding,
              request.committed_state,
              request.stepper_state,
              *request.runtime_program_state)
        : runtime::make_runtime_snapshot(
              request.snapshot_binding,
              request.committed_state,
              request.stepper_state);
    write_binary_file_atomically(
        request.directory / "state.simsnap",
        diagnostic_snapshot,
        "failure diagnostic snapshot");

    nlohmann::json diagnostic_files{
        "status.json",
        "failure.json",
        "committed-state.json",
        "runtime-state.json",
        "solver-settings.json",
        "state.simsnap",
    };
    if (request.scenario_document != nullptr) {
        diagnostic_files.push_back("input-program.json");
    }
    const nlohmann::json manifest{
        {"schema_version", 1},
        {"model_id", request.compiled.model_id},
        {"stop_status", std::string(runtime::to_string(request.stop_status))},
        {"restartable_snapshot", "state.simsnap"},
        {"files", std::move(diagnostic_files)},
        {"input_program_included", request.scenario_document != nullptr},
    };
    write_json_report(
        request.directory / "manifest.json",
        manifest,
        "failure diagnostic manifest");
}

}  // namespace pts::application

