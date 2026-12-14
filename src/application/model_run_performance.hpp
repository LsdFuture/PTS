#pragma once

#include "model_execution_internal.hpp"

#include "pts/runtime/async_text_writer.hpp"
#include "pts/runtime/committed_frame_queue.hpp"
#include "pts/runtime/latest_engineering_frame_publisher.hpp"
#include "pts/runtime/latest_text_file_publisher.hpp"

#include <chrono>
#include <cstddef>
#include <cstdint>
#include <filesystem>
#include <memory>
#include <span>
#include <string>
#include <string_view>

namespace pts::application {

enum class DeadlineOverrunAttribution {
    windows_scheduling_or_wait,
    compute_work_spike,
    nonlinear_convergence_difficulty,
    insufficient_or_mixed_evidence,
};

struct DeadlineOverrunAssessment {
    DeadlineOverrunAttribution attribution{
        DeadlineOverrunAttribution::insufficient_or_mixed_evidence};
    std::uint64_t baseline_median_process_cpu_cycles{};
    std::uint64_t baseline_p99_process_cpu_cycles{};
    double process_cpu_cycle_ratio_to_median{};
};

struct DeadlineRecoveryAssessment {
    bool release_lag_improving{};
    std::uint32_t consecutive_unrecovering_overruns{};
    bool continue_run{};
};

[[nodiscard]] std::string_view to_string(
    DeadlineOverrunAttribution attribution) noexcept;

[[nodiscard]] DeadlineOverrunAssessment assess_deadline_overrun(
    std::span<const std::uint64_t> prior_process_cpu_cycles,
    std::uint64_t current_process_cpu_cycles,
    bool numerically_converged);

// A Windows scheduling interruption can leave several otherwise normal
// cycles behind the absolute wall-clock timeline. A late cycle that is
// demonstrably reducing that lag is bounded by the cumulative-lag guard, not
// by the shorter consecutive-unrecovering-overrun guard. Before enough CPU
// history exists for attribution, strict physical commitment plus the same
// measured lag reduction provides the conservative early-run fallback.
[[nodiscard]] DeadlineRecoveryAssessment assess_deadline_recovery(
    DeadlineOverrunAttribution attribution,
    bool catchup_active,
    double previous_release_lag_us,
    double current_release_lag_us,
    double meaningful_progress_us,
    std::uint32_t consecutive_unrecovering_overruns,
    std::uint32_t maximum_consecutive_unrecovering_overruns) noexcept;

struct ModelRunPerformanceContext {
    std::filesystem::path timing_report_output;
    std::string model_id;
    std::string run_mode;
    std::string output_write_mode;
    std::string deadline_miss_policy;
    std::string live_result_connection_warning;
    bool realtime_paced{};
    bool deadline_enforced{};
    bool async_output{};
    bool linear_solver_profile{};
    bool device_static_condensation{};
    bool live_result_requested{};
    std::uint64_t start_cycle{};
    std::uint64_t target_cycle{};
    std::uint32_t output_queue_capacity_rows{};
    std::uint32_t output_flush_every_rows{};
    std::uint32_t trajectory_sample_every_cycles{};
    std::uint32_t maximum_consecutive_deadline_overruns{};
    double maximum_realtime_lag_s{};
    double base_step_s{};
    double configured_deadline_s{};
    std::chrono::steady_clock::time_point execution_started;
    runtime::WindowsSchedulingReport scheduling;
};

struct ModelRunCyclePerformanceSample {
    std::int64_t outer_started_steady_ns{};
    double outer_wall_time_us{};
    double operator_command_dispatch_time_us{};
    double outer_checkpoint_time_us{};
    double runtime_checkpoint_time_us{};
    double control_prepare_time_us{};
    double solver_step_phase_time_us{};
    double rollback_time_us{};
    double thread_cpu_time_us{};
    std::uint64_t process_cpu_cycle_delta{};
    double release_lateness_us{};
};

struct ModelRunPerformanceSnapshot {
    bool completed{};
    std::string_view failure_reason;
    std::uint64_t committed_cycle{};
    runtime::SimulationSpeedState speed;
    std::uint64_t speed_retry_count{};
    std::uint64_t solver_macro_step_count{};
    std::uint64_t execution_slot_count{};
    std::uint64_t deadline_overrun_count{};
    std::uint64_t deadline_status_count{};
    std::uint64_t continued_deadline_overrun_count{};
    std::uint64_t deadline_recovery_progress_count{};
    std::uint32_t maximum_observed_consecutive_deadline_overruns{};
    std::uint32_t
        maximum_observed_consecutive_unrecovering_deadline_overruns{};
    std::uint64_t absolute_timeline_catchup_cycles{};
    std::string_view deadline_overrun_attribution;
    std::uint64_t deadline_baseline_median_process_cpu_cycles{};
    std::uint64_t deadline_baseline_p99_process_cpu_cycles{};
    double deadline_process_cpu_cycle_ratio_to_median{};
    double maximum_release_lag_us{};
    runtime::AsyncTextWriterStatistics trajectory_output;
    runtime::AsyncTextWriterStatistics engineering_output;
    runtime::CommittedFrameQueueStatistics committed_frames;
    runtime::LatestEngineeringFramePublisherStatistics live_result;
    runtime::LatestTextFilePublisherStatistics runtime_status;
};

// Owns optional per-cycle samples and solver-profile accumulators. The
// recorder only observes completed attempts; it cannot advance the solver,
// select a stop status, or mutate committed model state.
class ModelRunPerformanceRecorder {
public:
    ModelRunPerformanceRecorder(
        ModelRunPerformanceContext context,
        const model::CompiledNetwork& compiled,
        const solver::FiveEquationNetworkStepper& stepper,
        std::size_t requested_samples);
    ~ModelRunPerformanceRecorder();

    ModelRunPerformanceRecorder(const ModelRunPerformanceRecorder&) = delete;
    ModelRunPerformanceRecorder& operator=(
        const ModelRunPerformanceRecorder&) = delete;

    [[nodiscard]] bool timing_enabled() const noexcept;

    void set_execution_started(
        std::chrono::steady_clock::time_point execution_started) noexcept;

    void record_solver_attempt(
        std::uint64_t attempted_cycle,
        const solver::NetworkStepResult& result,
        const ModelRunCyclePerformanceSample& sample);

    void record_publication_timing(
        double publication_lateness_us,
        double pacing_wait_time_us);

    void record_committed_frame_publication(double elapsed_us);

    void write_report(const ModelRunPerformanceSnapshot& snapshot) const;

    void append_summary(OperationReport& report) const;

private:
    struct Impl;
    std::unique_ptr<Impl> impl_;
};

}  // namespace pts::application

