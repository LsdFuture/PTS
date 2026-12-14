#include "model_run_performance.hpp"
#include "model_run_reporting.hpp"

#include "pts/thermo/coolprop_carbon_dioxide_backend.hpp"
#include "pts/thermo/property_package_backend.hpp"

#include <algorithm>
#include <array>
#include <chrono>
#include <cmath>
#include <limits>
#include <numeric>
#include <utility>
#include <vector>

namespace pts::application {

std::string_view to_string(
    const DeadlineOverrunAttribution attribution) noexcept {
    switch (attribution) {
        case DeadlineOverrunAttribution::windows_scheduling_or_wait:
            return "WINDOWS_SCHEDULING_OR_WAIT";
        case DeadlineOverrunAttribution::compute_work_spike:
            return "COMPUTE_WORK_SPIKE";
        case DeadlineOverrunAttribution::nonlinear_convergence_difficulty:
            return "NONLINEAR_CONVERGENCE_DIFFICULTY";
        case DeadlineOverrunAttribution::insufficient_or_mixed_evidence:
            return "INSUFFICIENT_OR_MIXED_EVIDENCE";
    }
    return "INSUFFICIENT_OR_MIXED_EVIDENCE";
}

DeadlineOverrunAssessment assess_deadline_overrun(
    const std::span<const std::uint64_t> prior_process_cpu_cycles,
    const std::uint64_t current_process_cpu_cycles,
    const bool numerically_converged) {
    DeadlineOverrunAssessment assessment;
    if (!numerically_converged) {
        assessment.attribution =
            DeadlineOverrunAttribution::nonlinear_convergence_difficulty;
        return assessment;
    }
    if (prior_process_cpu_cycles.size() < 32U ||
        current_process_cpu_cycles == 0U) {
        return assessment;
    }

    std::vector<std::uint64_t> sorted(
        prior_process_cpu_cycles.begin(), prior_process_cpu_cycles.end());
    std::sort(sorted.begin(), sorted.end());
    assessment.baseline_median_process_cpu_cycles =
        sorted[sorted.size() / 2U];
    const auto p99_index = std::min(
        sorted.size() - 1U,
        static_cast<std::size_t>(
            std::ceil(static_cast<double>(sorted.size()) * 0.99) - 1.0));
    assessment.baseline_p99_process_cpu_cycles = sorted[p99_index];
    if (assessment.baseline_median_process_cpu_cycles == 0U) {
        return assessment;
    }
    assessment.process_cpu_cycle_ratio_to_median =
        static_cast<double>(current_process_cpu_cycles) /
        static_cast<double>(assessment.baseline_median_process_cpu_cycles);

    const auto scheduling_upper_bound = std::max(
        1.10 * static_cast<double>(
                   assessment.baseline_p99_process_cpu_cycles),
        1.50 * static_cast<double>(
                   assessment.baseline_median_process_cpu_cycles));
    const auto compute_spike_lower_bound = std::max(
        1.25 * static_cast<double>(
                   assessment.baseline_p99_process_cpu_cycles),
        1.75 * static_cast<double>(
                   assessment.baseline_median_process_cpu_cycles));
    if (static_cast<double>(current_process_cpu_cycles) <=
        scheduling_upper_bound) {
        assessment.attribution =
            DeadlineOverrunAttribution::windows_scheduling_or_wait;
    } else if (static_cast<double>(current_process_cpu_cycles) >=
               compute_spike_lower_bound) {
        assessment.attribution =
            DeadlineOverrunAttribution::compute_work_spike;
    }
    return assessment;
}

DeadlineRecoveryAssessment assess_deadline_recovery(
    const DeadlineOverrunAttribution attribution,
    const bool catchup_active,
    const double previous_release_lag_us,
    const double current_release_lag_us,
    const double meaningful_progress_us,
    const std::uint32_t consecutive_unrecovering_overruns,
    const std::uint32_t maximum_consecutive_unrecovering_overruns) noexcept {
    const double progress_threshold_us =
        std::max(0.0, meaningful_progress_us);
    const bool finite_lags =
        std::isfinite(previous_release_lag_us) &&
        std::isfinite(current_release_lag_us);
    const bool scheduling_or_early_insufficient_evidence =
        attribution ==
            DeadlineOverrunAttribution::windows_scheduling_or_wait ||
        attribution ==
            DeadlineOverrunAttribution::insufficient_or_mixed_evidence;
    const bool release_lag_improving =
        catchup_active && finite_lags &&
        scheduling_or_early_insufficient_evidence &&
        current_release_lag_us + progress_threshold_us <
            previous_release_lag_us;

    std::uint32_t next_unrecovering = 0U;
    if (!release_lag_improving) {
        next_unrecovering = consecutive_unrecovering_overruns;
        if (next_unrecovering <
            std::numeric_limits<std::uint32_t>::max()) {
            ++next_unrecovering;
        }
    }
    return {
        .release_lag_improving = release_lag_improving,
        .consecutive_unrecovering_overruns = next_unrecovering,
        .continue_run = release_lag_improving ||
            next_unrecovering <=
                maximum_consecutive_unrecovering_overruns,
    };
}

struct ModelRunPerformanceRecorder::Impl {
    struct CoolPropCacheSnapshot {
        std::string fluid_system_id;
        std::string reported_backend_id;
        const thermo::CoolPropCarbonDioxideBackend* backend{};
        const thermo::PropertyPackageBackedBackend* package_backend{};
        thermo::CoolPropCarbonDioxideCacheStatistics initial;
        thermo::PropertyPackageBackendStatistics initial_package;
    };

    ModelRunPerformanceContext context;
    bool collect_timing{};
    std::size_t property_evaluation_lanes{};
    std::size_t device_validation_lanes{};
    std::size_t device_assembly_lanes{};
    std::vector<std::string> device_ids;
    std::vector<std::string> device_type_ids;
    std::vector<CoolPropCacheSnapshot> coolprop_cache_snapshots;
    std::vector<double> outer_wall_time_us;
    std::vector<double> solver_elapsed_time_us;
    std::vector<double> thread_cpu_time_us;
    std::vector<double> process_cpu_cycle_delta;
    std::vector<double> scheduling_delay_us;
    std::vector<double> release_lateness_us;
    std::vector<double> publication_lateness_us;
    std::vector<double> pacing_wait_time_us;
    std::vector<double> operator_command_dispatch_time_us;
    std::vector<double> outer_checkpoint_time_us;
    std::vector<double> runtime_checkpoint_time_us;
    std::vector<double> control_prepare_time_us;
    std::vector<double> solver_step_phase_time_us;
    std::vector<double> rollback_time_us;
    std::vector<double> committed_frame_publication_time_us;
    std::uint64_t full_klu_refactorization_ns{};
    std::uint64_t full_klu_solve_ns{};
    solver::KluPivotUpdateStatistics klu_pivot_updates;
    struct PivotUpdateCycle {
        std::uint64_t cycle{};
        solver::KluPivotUpdateStatistics statistics;
        double outer_wall_time_us{};
    };
    std::array<PivotUpdateCycle, 16> pivot_update_cycles{};
    std::size_t pivot_update_cycle_count{};
    std::uint64_t condensation_internal_factorization_ns{};
    std::uint64_t condensation_schur_assembly_ns{};
    std::uint64_t condensation_reduced_refactorization_ns{};
    std::uint64_t condensation_reduced_solve_ns{};
    std::uint64_t condensation_internal_recovery_ns{};
    std::uint64_t assembly_calls{};
    std::uint64_t total_assembly_ns{};
    std::uint64_t candidate_validity_checks{};
    std::uint64_t candidate_validity_ns{};
    std::uint64_t numeric_reset_ns{};
    std::uint64_t property_batch_evaluation_ns{};
    std::uint64_t node_equation_assembly_ns{};
    std::uint64_t flow_equation_assembly_ns{};
    std::uint64_t device_equation_assembly_ns{};
    std::uint64_t device_equation_merge_ns{};
    std::uint64_t device_active_equation_assembly_ns{};
    std::uint64_t final_equation_assembly_ns{};
    std::array<
        std::uint64_t,
        solver::NetworkStepResult::maximum_profiled_equation_blocks>
        device_block_assembly_ns{};
    std::array<
        std::uint64_t,
        solver::NetworkStepResult::maximum_profiled_equation_blocks>
        device_block_active_equation_ns{};
    std::array<
        std::uint64_t,
        solver::NetworkStepResult::maximum_profiled_equation_blocks>
        device_block_validity_checks{};
    std::array<
        std::uint64_t,
        solver::NetworkStepResult::maximum_profiled_equation_blocks>
        device_block_validity_ns{};
    bool device_block_profile_truncated{};
    solver::NetworkStepResult worst_solver_cycle_profile;
    std::uint64_t worst_solver_cycle{};
    double worst_solver_cycle_elapsed_us{};
    std::uint64_t worst_outer_cycle{};
    runtime::WindowsTraceClockAnchor trace_clock_anchor{};
    std::int64_t worst_outer_started_steady_ns{};
    double worst_outer_cycle_elapsed_us{};
    double worst_outer_cycle_thread_cpu_time_us{};
    std::uint64_t worst_outer_cycle_process_cpu_cycles{};
};

ModelRunPerformanceRecorder::ModelRunPerformanceRecorder(
    ModelRunPerformanceContext context,
    const model::CompiledNetwork& compiled,
    const solver::FiveEquationNetworkStepper& stepper,
    const std::size_t requested_samples)
    : impl_(std::make_unique<Impl>()) {
    impl_->context = std::move(context);
    impl_->collect_timing =
        !impl_->context.timing_report_output.empty();
    if (impl_->collect_timing) {
        impl_->trace_clock_anchor = runtime::capture_windows_trace_clock_anchor();
    }
    impl_->property_evaluation_lanes =
        stepper.property_evaluation_lane_count();
    impl_->device_validation_lanes =
        stepper.device_validation_lane_count();
    impl_->device_assembly_lanes =
        stepper.device_assembly_lane_count();
    impl_->worst_solver_cycle = impl_->context.start_cycle;

    if (impl_->context.linear_solver_profile) {
        const std::size_t profiled_block_count = std::min(
            stepper.equation_block_count(),
            impl_->device_block_assembly_ns.size());
        impl_->device_ids.reserve(profiled_block_count);
        impl_->device_type_ids.reserve(profiled_block_count);
        for (std::size_t block = 0U; block < profiled_block_count; ++block) {
            impl_->device_ids.push_back(
                block < compiled.device_ids.size()
                    ? compiled.device_ids[block]
                    : std::string{});
            impl_->device_type_ids.push_back(
                stepper.equation_block_descriptor(block).type_id);
        }
    }

    if (!impl_->collect_timing) {
        return;
    }

    const std::size_t backend_count = std::min(
        compiled.fluid_systems.size(),
        compiled.property_backends.size());
    for (std::size_t index = 0U; index < backend_count; ++index) {
        const auto* selected_backend = compiled.property_backends[index].get();
        const auto* package_backend = dynamic_cast<const
            thermo::PropertyPackageBackedBackend*>(selected_backend);
        const thermo::PropertyBackend* authoritative_backend =
            package_backend == nullptr
                ? selected_backend
                : &package_backend->authoritative_backend();
        const auto* backend = dynamic_cast<const
            thermo::CoolPropCarbonDioxideBackend*>(authoritative_backend);
        if (backend == nullptr) {
            continue;
        }
        impl_->coolprop_cache_snapshots.push_back({
            .fluid_system_id = compiled.fluid_systems[index].id,
            .reported_backend_id = std::string(selected_backend->id()),
            .backend = backend,
            .package_backend = package_backend,
            .initial = backend->cache_statistics(),
            .initial_package = package_backend == nullptr
                ? thermo::PropertyPackageBackendStatistics{}
                : package_backend->statistics(),
        });
    }

    auto reserve = [requested_samples](std::vector<double>& samples) {
        samples.reserve(requested_samples);
    };
    reserve(impl_->outer_wall_time_us);
    reserve(impl_->solver_elapsed_time_us);
    reserve(impl_->thread_cpu_time_us);
    reserve(impl_->process_cpu_cycle_delta);
    reserve(impl_->scheduling_delay_us);
    reserve(impl_->release_lateness_us);
    reserve(impl_->publication_lateness_us);
    reserve(impl_->pacing_wait_time_us);
    reserve(impl_->operator_command_dispatch_time_us);
    reserve(impl_->outer_checkpoint_time_us);
    reserve(impl_->runtime_checkpoint_time_us);
    reserve(impl_->control_prepare_time_us);
    reserve(impl_->solver_step_phase_time_us);
    reserve(impl_->rollback_time_us);
    impl_->committed_frame_publication_time_us.reserve(
        requested_samples + 1U);
}

ModelRunPerformanceRecorder::~ModelRunPerformanceRecorder() = default;

bool ModelRunPerformanceRecorder::timing_enabled() const noexcept {
    return impl_->collect_timing;
}

void ModelRunPerformanceRecorder::set_execution_started(
    const std::chrono::steady_clock::time_point execution_started) noexcept {
    impl_->context.execution_started = execution_started;
}

void ModelRunPerformanceRecorder::record_solver_attempt(
    const std::uint64_t attempted_cycle,
    const solver::NetworkStepResult& result,
    const ModelRunCyclePerformanceSample& sample) {
    const auto& update = result.klu_pivot_updates;
    if (update.attempts != 0U) {
        auto& total = impl_->klu_pivot_updates;
        total.attempts += update.attempts;
        total.successes += update.successes;
        total.failures += update.failures;
        total.elapsed_ns += update.elapsed_ns;
        total.maximum_elapsed_ns = std::max(total.maximum_elapsed_ns, update.maximum_elapsed_ns);
        total.maximum_extra_memory_bytes = std::max(
            total.maximum_extra_memory_bytes, update.maximum_extra_memory_bytes);
        if (impl_->pivot_update_cycle_count < impl_->pivot_update_cycles.size()) {
            impl_->pivot_update_cycles[impl_->pivot_update_cycle_count] = {
                attempted_cycle, update, sample.outer_wall_time_us};
        }
        ++impl_->pivot_update_cycle_count;
    }
    if (impl_->context.linear_solver_profile) {
        impl_->full_klu_refactorization_ns +=
            result.full_klu_refactorization_ns;
        impl_->full_klu_solve_ns += result.full_klu_solve_ns;
        impl_->condensation_internal_factorization_ns +=
            result.static_condensation_internal_factorization_ns;
        impl_->condensation_schur_assembly_ns +=
            result.static_condensation_schur_assembly_ns;
        impl_->condensation_reduced_refactorization_ns +=
            result.static_condensation_reduced_refactorization_ns;
        impl_->condensation_reduced_solve_ns +=
            result.static_condensation_reduced_solve_ns;
        impl_->condensation_internal_recovery_ns +=
            result.static_condensation_internal_recovery_ns;
        impl_->assembly_calls += result.assembly_calls;
        impl_->total_assembly_ns += result.total_assembly_ns;
        impl_->candidate_validity_checks += result.candidate_validity_checks;
        impl_->candidate_validity_ns += result.candidate_validity_ns;
        impl_->numeric_reset_ns += result.numeric_reset_ns;
        impl_->property_batch_evaluation_ns +=
            result.property_batch_evaluation_ns;
        impl_->node_equation_assembly_ns +=
            result.node_equation_assembly_ns;
        impl_->flow_equation_assembly_ns +=
            result.flow_equation_assembly_ns;
        impl_->device_equation_assembly_ns +=
            result.device_equation_assembly_ns;
        impl_->device_equation_merge_ns +=
            result.device_equation_merge_ns;
        impl_->device_active_equation_assembly_ns +=
            result.device_active_equation_assembly_ns;
        impl_->final_equation_assembly_ns +=
            result.final_equation_assembly_ns;
        for (std::size_t block = 0U;
             block < impl_->device_block_assembly_ns.size();
             ++block) {
            impl_->device_block_assembly_ns[block] +=
                result.device_block_assembly_ns[block];
            impl_->device_block_active_equation_ns[block] +=
                result.device_block_active_equation_ns[block];
            impl_->device_block_validity_checks[block] +=
                result.device_block_validity_checks[block];
            impl_->device_block_validity_ns[block] +=
                result.device_block_validity_ns[block];
        }
        impl_->device_block_profile_truncated =
            impl_->device_block_profile_truncated ||
            result.device_block_profile_truncated;
    }

    if (!impl_->collect_timing) {
        return;
    }

    const double solver_us =
        std::chrono::duration<double, std::micro>(result.report.elapsed)
            .count();
    if (impl_->context.linear_solver_profile &&
        solver_us > impl_->worst_solver_cycle_elapsed_us) {
        impl_->worst_solver_cycle = attempted_cycle;
        impl_->worst_solver_cycle_elapsed_us = solver_us;
        impl_->worst_solver_cycle_profile = result;
    }
    impl_->outer_wall_time_us.push_back(sample.outer_wall_time_us);
    impl_->solver_elapsed_time_us.push_back(solver_us);
    impl_->operator_command_dispatch_time_us.push_back(
        sample.operator_command_dispatch_time_us);
    impl_->outer_checkpoint_time_us.push_back(
        sample.outer_checkpoint_time_us);
    impl_->runtime_checkpoint_time_us.push_back(
        sample.runtime_checkpoint_time_us);
    impl_->control_prepare_time_us.push_back(sample.control_prepare_time_us);
    impl_->solver_step_phase_time_us.push_back(
        sample.solver_step_phase_time_us);
    impl_->rollback_time_us.push_back(sample.rollback_time_us);
    impl_->thread_cpu_time_us.push_back(sample.thread_cpu_time_us);
    impl_->process_cpu_cycle_delta.push_back(
        static_cast<double>(sample.process_cpu_cycle_delta));
    impl_->scheduling_delay_us.push_back(
        std::max(0.0, sample.outer_wall_time_us - sample.thread_cpu_time_us));
    impl_->release_lateness_us.push_back(sample.release_lateness_us);
    if (sample.outer_wall_time_us > impl_->worst_outer_cycle_elapsed_us) {
        impl_->worst_outer_cycle = attempted_cycle;
        impl_->worst_outer_started_steady_ns = sample.outer_started_steady_ns;
        impl_->worst_outer_cycle_elapsed_us = sample.outer_wall_time_us;
        impl_->worst_outer_cycle_thread_cpu_time_us =
            sample.thread_cpu_time_us;
        impl_->worst_outer_cycle_process_cpu_cycles =
            sample.process_cpu_cycle_delta;
    }
}

void ModelRunPerformanceRecorder::record_publication_timing(
    const double publication_lateness_us,
    const double pacing_wait_time_us) {
    if (!impl_->collect_timing) {
        return;
    }
    impl_->publication_lateness_us.push_back(publication_lateness_us);
    impl_->pacing_wait_time_us.push_back(pacing_wait_time_us);
}

void ModelRunPerformanceRecorder::record_committed_frame_publication(
    const double elapsed_us) {
    if (impl_->collect_timing) {
        impl_->committed_frame_publication_time_us.push_back(elapsed_us);
    }
}

namespace {

std::uint64_t counter_delta(
    const std::uint64_t current,
    const std::uint64_t initial) {
    return current >= initial ? current - initial : current;
}

nlohmann::json region_statistics_delta(
    const thermo::PropertyRegionQueryStatistics& current,
    const thermo::PropertyRegionQueryStatistics& initial) {
    nlohmann::json result;
    for (std::size_t index = 0U;
         index < thermo::property_evaluation_region_count;
         ++index) {
        const auto region =
            static_cast<thermo::PropertyEvaluationRegion>(index);
        result[std::string(thermo::property_evaluation_region_id(region))] =
            counter_delta(current.count(region), initial.count(region));
    }
    return result;
}

}  // namespace

void ModelRunPerformanceRecorder::write_report(
    const ModelRunPerformanceSnapshot& snapshot) const {
    if (!impl_->collect_timing) {
        return;
    }

    const auto& context = impl_->context;
    const double runtime_wall_elapsed_s =
        std::chrono::duration<double>(
            std::chrono::steady_clock::now() - context.execution_started)
            .count();
    const std::uint64_t executed_cycles =
        snapshot.committed_cycle - context.start_cycle;
    const double simulated_duration_s =
        static_cast<double>(executed_cycles) * context.base_step_s;
    const double cycle_compute_elapsed_s =
        std::accumulate(
            impl_->outer_wall_time_us.begin(),
            impl_->outer_wall_time_us.end(),
            0.0) *
        1.0e-6;
    const double compute_ftrt_factor = cycle_compute_elapsed_s > 0.0
        ? simulated_duration_s / cycle_compute_elapsed_s
        : 0.0;
    const double runtime_ftrt_factor = runtime_wall_elapsed_s > 0.0
        ? simulated_duration_s / runtime_wall_elapsed_s
        : 0.0;
    const double effective_cycle_rate_hz = runtime_wall_elapsed_s > 0.0
        ? static_cast<double>(executed_cycles) / runtime_wall_elapsed_s
        : 0.0;
    const bool realtime_deadline_passed =
        snapshot.completed && context.deadline_enforced &&
        snapshot.deadline_overrun_count == 0U &&
        snapshot.deadline_status_count == 0U;

    nlohmann::json device_block_profile = nlohmann::json::array();
    const std::size_t profiled_block_count = impl_->device_ids.size();
    for (std::size_t block = 0U; block < profiled_block_count; ++block) {
        device_block_profile.push_back({
            {"block_index", block},
            {"component_id", impl_->device_ids[block]},
            {"type_id", impl_->device_type_ids[block]},
            {"assembly_us",
             static_cast<double>(impl_->device_block_assembly_ns[block]) /
                 1000.0},
            {"active_equation_us",
             static_cast<double>(
                 impl_->device_block_active_equation_ns[block]) /
                 1000.0},
            {"validity_checks", impl_->device_block_validity_checks[block]},
            {"validity_us",
             static_cast<double>(impl_->device_block_validity_ns[block]) /
                 1000.0},
        });
    }

    nlohmann::json worst_cycle_profile = nullptr;
    if (context.linear_solver_profile &&
        impl_->worst_solver_cycle_elapsed_us > 0.0) {
        nlohmann::json worst_cycle_device_block_profile =
            nlohmann::json::array();
        for (std::size_t block = 0U; block < profiled_block_count; ++block) {
            worst_cycle_device_block_profile.push_back({
                {"block_index", block},
                {"component_id", impl_->device_ids[block]},
                {"type_id", impl_->device_type_ids[block]},
                {"assembly_us",
                 static_cast<double>(impl_->worst_solver_cycle_profile.
                     device_block_assembly_ns[block]) /
                     1000.0},
                {"active_equation_us",
                 static_cast<double>(impl_->worst_solver_cycle_profile.
                     device_block_active_equation_ns[block]) /
                     1000.0},
                {"validity_checks",
                 impl_->worst_solver_cycle_profile.
                     device_block_validity_checks[block]},
                {"validity_us",
                 static_cast<double>(impl_->worst_solver_cycle_profile.
                     device_block_validity_ns[block]) /
                     1000.0},
            });
        }
        const auto& worst = impl_->worst_solver_cycle_profile;
        auto trials = nonlinear_trial_report(worst);
        worst_cycle_profile = {
            {"cycle", impl_->worst_solver_cycle},
            {"solver_elapsed_us", impl_->worst_solver_cycle_elapsed_us},
            {"newton_iterations", worst.newton_iterations},
            {"linear_solves", worst.linear_solves},
            {"line_search_trials", worst.line_search_trials},
            {"substeps", worst.substeps},
            {"nonlinear_trials", std::move(trials)},
            {"nonlinear_trials_truncated", worst.nonlinear_trial_profile_truncated},
            {"assembly_calls", worst.assembly_calls},
            {"total_assembly_us",
             static_cast<double>(worst.total_assembly_ns) / 1000.0},
            {"candidate_validity_checks", worst.candidate_validity_checks},
            {"candidate_validity_us",
             static_cast<double>(worst.candidate_validity_ns) / 1000.0},
            {"numeric_reset_us",
             static_cast<double>(worst.numeric_reset_ns) / 1000.0},
            {"property_batch_evaluation_us",
             static_cast<double>(worst.property_batch_evaluation_ns) /
                 1000.0},
            {"node_equation_assembly_us",
             static_cast<double>(worst.node_equation_assembly_ns) / 1000.0},
            {"flow_equation_assembly_us",
             static_cast<double>(worst.flow_equation_assembly_ns) / 1000.0},
            {"device_equation_assembly_us",
             static_cast<double>(worst.device_equation_assembly_ns) / 1000.0},
            {"device_equation_merge_us",
             static_cast<double>(worst.device_equation_merge_ns) / 1000.0},
            {"device_active_equation_assembly_us",
             static_cast<double>(worst.device_active_equation_assembly_ns) /
                 1000.0},
            {"final_equation_assembly_us",
             static_cast<double>(worst.final_equation_assembly_ns) / 1000.0},
            {"full_klu_refactorization_us",
             static_cast<double>(worst.full_klu_refactorization_ns) / 1000.0},
            {"full_klu_solve_us",
             static_cast<double>(worst.full_klu_solve_ns) / 1000.0},
            {"device_blocks", std::move(worst_cycle_device_block_profile)},
        };
    }

    nlohmann::json property_query_cache = nlohmann::json::array();
    for (const Impl::CoolPropCacheSnapshot& cache :
         impl_->coolprop_cache_snapshots) {
        const auto current = cache.backend->cache_statistics();
        const std::uint64_t pressure_temperature_hits = counter_delta(
            current.pressure_temperature_hits,
            cache.initial.pressure_temperature_hits);
        const std::uint64_t pressure_temperature_misses = counter_delta(
            current.pressure_temperature_misses,
            cache.initial.pressure_temperature_misses);
        const std::uint64_t pressure_enthalpy_hits = counter_delta(
            current.pressure_enthalpy_hits,
            cache.initial.pressure_enthalpy_hits);
        const std::uint64_t pressure_enthalpy_misses = counter_delta(
            current.pressure_enthalpy_misses,
            cache.initial.pressure_enthalpy_misses);
        const std::uint64_t pressure_entropy_hits = counter_delta(
            current.pressure_entropy_hits,
            cache.initial.pressure_entropy_hits);
        const std::uint64_t pressure_entropy_misses = counter_delta(
            current.pressure_entropy_misses,
            cache.initial.pressure_entropy_misses);
        const std::uint64_t derivative_hits = counter_delta(
            current.pressure_enthalpy_derivative_hits,
            cache.initial.pressure_enthalpy_derivative_hits);
        const std::uint64_t derivative_misses = counter_delta(
            current.pressure_enthalpy_derivative_misses,
            cache.initial.pressure_enthalpy_derivative_misses);
        const std::uint64_t temperature_mapping_hits = counter_delta(
            current.pressure_enthalpy_temperature_derivative_hits,
            cache.initial.pressure_enthalpy_temperature_derivative_hits);
        const std::uint64_t temperature_mapping_misses = counter_delta(
            current.pressure_enthalpy_temperature_derivative_misses,
            cache.initial.pressure_enthalpy_temperature_derivative_misses);
        const std::uint64_t total_hits = pressure_temperature_hits +
            pressure_enthalpy_hits + pressure_entropy_hits + derivative_hits +
            temperature_mapping_hits;
        const std::uint64_t total_misses = pressure_temperature_misses +
            pressure_enthalpy_misses + pressure_entropy_misses +
            derivative_misses + temperature_mapping_misses;
        const std::uint64_t total_lookups = total_hits + total_misses;
        property_query_cache.push_back({
            {"fluid_system_id", cache.fluid_system_id},
            {"backend_id", cache.reported_backend_id},
            {"pressure_temperature_hits", pressure_temperature_hits},
            {"pressure_temperature_misses", pressure_temperature_misses},
            {"pressure_enthalpy_hits", pressure_enthalpy_hits},
            {"pressure_enthalpy_misses", pressure_enthalpy_misses},
            {"pressure_entropy_hits", pressure_entropy_hits},
            {"pressure_entropy_misses", pressure_entropy_misses},
            {"pressure_enthalpy_derivative_hits", derivative_hits},
            {"pressure_enthalpy_derivative_misses", derivative_misses},
            {"pressure_enthalpy_temperature_derivative_hits",
             temperature_mapping_hits},
            {"pressure_enthalpy_temperature_derivative_misses",
             temperature_mapping_misses},
            {"total_hits", total_hits},
            {"total_misses", total_misses},
            {"hit_fraction",
             total_lookups == 0U
                 ? 0.0
                 : static_cast<double>(total_hits) /
                       static_cast<double>(total_lookups)},
            {"native_state_updates",
             counter_delta(
                 current.native_state_updates,
                 cache.initial.native_state_updates)},
            {"temperature_mapping_native_state_updates",
             counter_delta(
                 current.temperature_mapping_native_state_updates,
                 cache.initial.temperature_mapping_native_state_updates)},
            {"temperature_mapping_fast_attempts",
             counter_delta(
                 current.temperature_mapping_fast_attempts,
                 cache.initial.temperature_mapping_fast_attempts)},
            {"temperature_mapping_fast_successes",
             counter_delta(
                 current.temperature_mapping_fast_successes,
                 cache.initial.temperature_mapping_fast_successes)},
            {"temperature_mapping_fallbacks",
             counter_delta(
                 current.temperature_mapping_fallbacks,
                 cache.initial.temperature_mapping_fallbacks)},
            {"temperature_mapping_validation_checks",
             counter_delta(
                 current.temperature_mapping_validation_checks,
                 cache.initial.temperature_mapping_validation_checks)},
            {"temperature_mapping_validation_failures",
             counter_delta(
                 current.temperature_mapping_validation_failures,
                 cache.initial.temperature_mapping_validation_failures)},
            {"temperature_mapping_fast_path_disabled",
             current.temperature_mapping_fast_path_disabled},
            {"region_queries",
             {{"pressure_temperature",
               region_statistics_delta(
                   current.pressure_temperature_region_queries,
                   cache.initial.pressure_temperature_region_queries)},
              {"pressure_enthalpy",
               region_statistics_delta(
                   current.pressure_enthalpy_region_queries,
                   cache.initial.pressure_enthalpy_region_queries)},
              {"pressure_entropy",
               region_statistics_delta(
                   current.pressure_entropy_region_queries,
                   cache.initial.pressure_entropy_region_queries)},
              {"pressure_enthalpy_derivatives",
               region_statistics_delta(
                   current.pressure_enthalpy_derivative_region_queries,
                   cache.initial.pressure_enthalpy_derivative_region_queries)},
              {"temperature_mapping",
               region_statistics_delta(
                   current.temperature_mapping_region_queries,
                   cache.initial.temperature_mapping_region_queries)}}},
        });
        if (cache.package_backend != nullptr) {
            const auto current_package = cache.package_backend->statistics();
            property_query_cache.back()["property_package"] = {
                {"requested_value_attempts",
                 counter_delta(
                     current_package.requested_value_attempts,
                     cache.initial_package.requested_value_attempts)},
                {"requested_value_successes",
                 counter_delta(
                     current_package.requested_value_successes,
                     cache.initial_package.requested_value_successes)},
                {"requested_value_fallbacks",
                 counter_delta(
                     current_package.requested_value_fallbacks,
                     cache.initial_package.requested_value_fallbacks)},
                {"pressure_entropy_value_attempts",
                 counter_delta(
                     current_package.pressure_entropy_value_attempts,
                     cache.initial_package.pressure_entropy_value_attempts)},
                {"pressure_entropy_value_successes",
                 counter_delta(
                     current_package.pressure_entropy_value_successes,
                     cache.initial_package.pressure_entropy_value_successes)},
                {"pressure_entropy_value_fallbacks",
                 counter_delta(
                     current_package.pressure_entropy_value_fallbacks,
                     cache.initial_package.pressure_entropy_value_fallbacks)},
                {"full_derivative_attempts",
                 counter_delta(
                     current_package.full_derivative_attempts,
                     cache.initial_package.full_derivative_attempts)},
                {"full_derivative_successes",
                 counter_delta(
                     current_package.full_derivative_successes,
                     cache.initial_package.full_derivative_successes)},
                {"full_derivative_fallbacks",
                 counter_delta(
                      current_package.full_derivative_fallbacks,
                      cache.initial_package.full_derivative_fallbacks)},
                {"requested_derivative_attempts",
                 counter_delta(
                     current_package.requested_derivative_attempts,
                     cache.initial_package.requested_derivative_attempts)},
                {"requested_derivative_successes",
                 counter_delta(
                     current_package.requested_derivative_successes,
                     cache.initial_package.requested_derivative_successes)},
                {"requested_derivative_fallbacks",
                 counter_delta(
                     current_package.requested_derivative_fallbacks,
                     cache.initial_package.requested_derivative_fallbacks)},
                {"temperature_derivative_attempts",
                 counter_delta(
                     current_package.temperature_derivative_attempts,
                     cache.initial_package.temperature_derivative_attempts)},
                {"temperature_derivative_successes",
                 counter_delta(
                     current_package.temperature_derivative_successes,
                     cache.initial_package.temperature_derivative_successes)},
                {"temperature_derivative_fallbacks",
                 counter_delta(
                     current_package.temperature_derivative_fallbacks,
                     cache.initial_package.temperature_derivative_fallbacks)},
                {"transport_derivative_attempts",
                 counter_delta(
                     current_package.transport_derivative_attempts,
                     cache.initial_package.transport_derivative_attempts)},
                {"transport_derivative_successes",
                 counter_delta(
                     current_package.transport_derivative_successes,
                     cache.initial_package.transport_derivative_successes)},
                {"transport_derivative_fallbacks",
                 counter_delta(
                     current_package.transport_derivative_fallbacks,
                     cache.initial_package.transport_derivative_fallbacks)},
                {"high_fidelity_required_fallbacks",
                 counter_delta(
                     current_package.high_fidelity_required_fallbacks,
                     cache.initial_package.high_fidelity_required_fallbacks)},
                {"unsupported_quantity_fallbacks",
                 counter_delta(
                     current_package.unsupported_quantity_fallbacks,
                     cache.initial_package.unsupported_quantity_fallbacks)},
                {"unsupported_input_pair_fallbacks",
                 counter_delta(
                     current_package.unsupported_input_pair_fallbacks,
                     cache.initial_package.unsupported_input_pair_fallbacks)},
            };
        }
    }

    const auto pivot_json = [](const solver::KluPivotUpdateStatistics& value) {
        return nlohmann::json{
            {"attempts", value.attempts}, {"successes", value.successes},
            {"failures", value.failures},
            {"elapsed_us", static_cast<double>(value.elapsed_ns) / 1000.0},
            {"maximum_elapsed_us", static_cast<double>(value.maximum_elapsed_ns) / 1000.0},
            {"maximum_extra_memory_bytes", value.maximum_extra_memory_bytes}};
    };
    auto pivot_updates = pivot_json(impl_->klu_pivot_updates);
    pivot_updates["cycle_count"] = impl_->pivot_update_cycle_count;
    pivot_updates["recorded_cycles"] = nlohmann::json::array();
    pivot_updates["cycles_truncated"] =
        impl_->pivot_update_cycle_count > impl_->pivot_update_cycles.size();
    pivot_updates["scope"] =
        "one exact numeric factorization on fixed-pivot singularity; timed including old factor release; "
        "extra memory is KLU-accounted peak above existing symbolic/numeric storage, not process working set";
    for (std::size_t i = 0U; i < std::min(
             impl_->pivot_update_cycle_count, impl_->pivot_update_cycles.size()); ++i) {
        const auto& entry = impl_->pivot_update_cycles[i];
        auto item = pivot_json(entry.statistics);
        item["attempted_cycle"] = entry.cycle;
        item["simulation_time_s"] = static_cast<double>(entry.cycle) * context.base_step_s;
        item["outer_wall_time_us"] = entry.outer_wall_time_us;
        pivot_updates["recorded_cycles"].push_back(std::move(item));
    }
    const nlohmann::json report{
        {"schema_version", 2},
        {"model_id", context.model_id},
        {"run_mode", context.run_mode},
        {"requested_simulation_speed",
         std::string(runtime::to_string(snapshot.speed.requested))},
        {"final_active_simulation_speed",
         std::string(runtime::to_string(snapshot.speed.active))},
        {"minimum_active_simulation_speed",
         std::string(runtime::to_string(snapshot.speed.minimum_active))},
        {"speed_fallback_count", snapshot.speed.fallback_count},
        {"speed_recovery_count", snapshot.speed.recovery_count},
        {"speed_retry_count", snapshot.speed_retry_count},
        {"solver_macro_steps", snapshot.solver_macro_step_count},
        {"execution_slots", snapshot.execution_slot_count},
        {"wall_clock_pacing_enabled", context.realtime_paced},
        {"wall_clock_wait_strategy",
         context.realtime_paced
             ? "reused high-resolution waitable timer with 2 ms active spin guard"
             : "none"},
        {"completed", snapshot.completed},
        {"realtime_deadline_passed", realtime_deadline_passed},
        {"failure_reason", std::string(snapshot.failure_reason)},
        {"start_cycle", context.start_cycle},
        {"target_cycle", context.target_cycle},
        {"executed_cycles", executed_cycles},
        {"attempted_cycle_samples", impl_->outer_wall_time_us.size()},
        {"simulated_duration_s", simulated_duration_s},
        {"cycle_compute_elapsed_s", cycle_compute_elapsed_s},
        {"runtime_wall_elapsed_s", runtime_wall_elapsed_s},
        {"compute_ftrt_factor", compute_ftrt_factor},
        {"runtime_ftrt_factor", runtime_ftrt_factor},
        {"effective_cycle_rate_hz", effective_cycle_rate_hz},
        {"compute_ftrt_scope",
         "outer runtime-cycle wall time; trajectory and engineering CSV evaluation/write excluded"},
        {"runtime_ftrt_scope",
         "model-run cycle loop including trajectory and engineering CSV evaluation, formatting, bounded queueing, write, and final drain/flush; model compile, initialize, final snapshot/package, process startup, and timing-report write excluded"},
        {"output_write_mode", context.output_write_mode},
        {"output_queue_capacity_rows",
         context.async_output ? context.output_queue_capacity_rows : 0U},
        {"output_flush_every_rows", context.output_flush_every_rows},
        {"committed_result_frames",
         {{"overflow_policy", context.realtime_paced ? "reject_newest" : "block"},
          {"capacity_frames", snapshot.committed_frames.capacity_frames},
          {"peak_queued_frames", snapshot.committed_frames.peak_queued_frames},
          {"published_frames", snapshot.committed_frames.published_frames},
          {"consumed_frames", snapshot.committed_frames.consumed_frames},
          {"rejected_frames", snapshot.committed_frames.rejected_frames},
          {"enqueue_wait_count", snapshot.committed_frames.enqueue_wait_count},
          {"enqueue_wait_time_us",
           std::chrono::duration<double, std::micro>(
               snapshot.committed_frames.enqueue_wait_time).count()}}},
        {"live_result_stream",
         {{"requested", context.live_result_requested},
          {"connected", snapshot.live_result.connected},
          {"failed", snapshot.live_result.failed},
          {"connection_warning", context.live_result_connection_warning},
          {"published_frames", snapshot.live_result.published_frames},
          {"overwritten_frames", snapshot.live_result.overwritten_frames},
          {"sent_frames", snapshot.live_result.sent_frames},
          {"rejected_after_failure", snapshot.live_result.rejected_after_failure},
          {"bytes_sent", snapshot.live_result.bytes_sent},
          {"last_sequence_sent", snapshot.live_result.last_sequence_sent},
          {"transport", "authenticated_loopback_tcp_latest_only"}}},
        {"runtime_status_output",
         {{"published_updates", snapshot.runtime_status.published_updates},
          {"overwritten_updates", snapshot.runtime_status.overwritten_updates},
          {"written_updates", snapshot.runtime_status.written_updates},
          {"bytes_written", snapshot.runtime_status.bytes_written},
          {"atomic_replace_retries", snapshot.runtime_status.atomic_replace_retries}}},
        {"trajectory_output",
         {{"peak_queued_rows", snapshot.trajectory_output.peak_queued_rows},
          {"enqueue_wait_count", snapshot.trajectory_output.enqueue_wait_count},
          {"enqueue_wait_time_us",
           std::chrono::duration<double, std::micro>(
               snapshot.trajectory_output.enqueue_wait_time).count()},
          {"rows_written", snapshot.trajectory_output.rows_written},
          {"bytes_written", snapshot.trajectory_output.bytes_written}}},
        {"engineering_output",
         {{"peak_queued_rows", snapshot.engineering_output.peak_queued_rows},
          {"enqueue_wait_count", snapshot.engineering_output.enqueue_wait_count},
          {"enqueue_wait_time_us",
           std::chrono::duration<double, std::micro>(
               snapshot.engineering_output.enqueue_wait_time).count()},
          {"rows_written", snapshot.engineering_output.rows_written},
          {"bytes_written", snapshot.engineering_output.bytes_written}}},
        {"trajectory_sample_every_cycles", context.trajectory_sample_every_cycles},
        {"outer_step_ms", context.base_step_s * 1.0e3},
        {"base_cycle_step_ms", context.base_step_s * 1.0e3},
        {"deadline_ms", context.configured_deadline_s * 1.0e3},
        {"deadline_enforced", context.deadline_enforced},
        {"deadline_miss_policy", context.deadline_miss_policy},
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
        {"absolute_timeline_catchup_cycles",
         snapshot.absolute_timeline_catchup_cycles},
        {"maximum_release_lag_us", snapshot.maximum_release_lag_us},
        {"deadline_overrun_attribution",
         std::string(snapshot.deadline_overrun_attribution)},
        {"deadline_baseline_median_process_cpu_cycles",
         snapshot.deadline_baseline_median_process_cpu_cycles},
        {"deadline_baseline_p99_process_cpu_cycles",
         snapshot.deadline_baseline_p99_process_cpu_cycles},
        {"deadline_process_cpu_cycle_ratio_to_median",
         snapshot.deadline_process_cpu_cycle_ratio_to_median},
        {"deadline_overrun_fraction",
         impl_->outer_wall_time_us.empty()
             ? 0.0
             : static_cast<double>(snapshot.deadline_overrun_count) /
                   static_cast<double>(impl_->outer_wall_time_us.size())},
        {"deadline_status_count", snapshot.deadline_status_count},
        {"acceptance_clock", "outer_runtime_cycle_wall_time"},
        {"cycle_output_excluded", "trajectory and engineering CSV evaluation/write"},
        {"windows_scheduling",
         {{"physical_core_count", context.scheduling.physical_core_count},
          {"available_group0_physical_core_count",
           context.scheduling.available_group0_physical_core_count},
          {"pinned_physical_cores", context.scheduling.pinned_physical_cores},
          {"affinity_mask", context.scheduling.affinity_mask},
          {"core_allocation_policy",
           std::string(runtime::to_string(
               context.scheduling.core_allocation_policy))},
          {"coordinator_affinity_mask",
           context.scheduling.coordinator_affinity_mask},
          {"compute_affinity_masks",
           context.scheduling.compute_affinity_masks},
          {"compute_assignment", context.scheduling.compute_affinity_masks.empty()
               ? "shared_process_affinity" : "preferred_cores_with_migration"},
          {"coordinator_assignment", context.scheduling.coordinator_affinity_mask == 0U
               ? "shared_process_affinity" : "hard_affinity"},
          {"background_assignment", context.scheduling.background_affinity_mask == 0U
               ? "shared_process_affinity" : "hard_affinity"},
          {"background_affinity_mask",
           context.scheduling.background_affinity_mask},
          {"affinity_applies_to",
           context.scheduling.core_allocation_policy ==
                   runtime::WindowsCoreAllocationPolicy::role_based
               ? "process_and_thread_roles"
               : "entire_process"},
          {"priority_class",
           std::string(runtime::to_string(context.scheduling.priority_class))},
          {"thread_priority", std::string(context.scheduling.thread_priority)}}},
        {"outer_wall_time_us", timing_distribution(impl_->outer_wall_time_us)},
        {"solver_elapsed_time_us", timing_distribution(impl_->solver_elapsed_time_us)},
        {"operator_command_dispatch_time_us",
         timing_distribution(impl_->operator_command_dispatch_time_us)},
        {"outer_checkpoint_time_us", timing_distribution(impl_->outer_checkpoint_time_us)},
        {"runtime_checkpoint_time_us", timing_distribution(impl_->runtime_checkpoint_time_us)},
        {"control_prepare_time_us", timing_distribution(impl_->control_prepare_time_us)},
        {"solver_step_phase_time_us", timing_distribution(impl_->solver_step_phase_time_us)},
        {"rollback_time_us", timing_distribution(impl_->rollback_time_us)},
        {"committed_frame_publication_time_us",
         timing_distribution(impl_->committed_frame_publication_time_us)},
        {"runtime_phase_timing_scope",
         {{"enabled_only_with_timing_report", true},
          {"operator_command_dispatch", "drain staged operator commands and publish speed-change status"},
          {"outer_checkpoint", "copy committed physical, stepper, runtime-program, and engineering-reference state before release"},
          {"runtime_checkpoint", "copy runtime-program and stepper transaction state inside step_runtime_interval"},
          {"control_prepare", "apply scheduled events, controllers, and boundary targets before nonlinear solve"},
          {"solver_step", "execute the physical nonlinear network step"},
          {"rollback", "restore runtime-program and stepper transaction state after a rejected interval"},
          {"committed_frame_publication", "copy or synchronously format one selected result sample; background formatting and file I/O are excluded in async mode"}}},
        {"thread_cpu_time_us", timing_distribution(impl_->thread_cpu_time_us)},
        {"thread_cpu_clock", "GetThreadTimes; coordination thread only; per-cycle values may be quantized by the host timer"},
        {"process_cpu_cycle_delta",
         timing_distribution(impl_->process_cpu_cycle_delta)},
        {"process_cpu_cycle_clock",
         "QueryProcessCycleTime; includes all process threads; raw processor cycles are not converted to time because effective CPU frequency may vary"},
        {"worst_outer_cycle_attribution",
         {{"attempted_cycle", impl_->worst_outer_cycle},
          {"outer_started_steady_ns", impl_->worst_outer_started_steady_ns},
          {"outer_wall_time_us", impl_->worst_outer_cycle_elapsed_us},
          {"coordination_thread_cpu_time_us",
           impl_->worst_outer_cycle_thread_cpu_time_us},
          {"process_cpu_cycles",
           impl_->worst_outer_cycle_process_cpu_cycles}}},
        {"trace_clock_anchor",
         {{"process_id", impl_->trace_clock_anchor.process_id},
          {"coordination_thread_id", impl_->trace_clock_anchor.coordination_thread_id},
          {"steady_clock_ns", impl_->trace_clock_anchor.steady_clock_ns},
          {"utc_filetime_100ns", impl_->trace_clock_anchor.utc_filetime_100ns},
          {"capture_uncertainty_ns", impl_->trace_clock_anchor.capture_uncertainty_ns},
          {"scope", "diagnostic UTC correlation; assumes no wall-clock adjustment during capture"}}},
        {"scheduling_delay_estimate_us", timing_distribution(impl_->scheduling_delay_us)},
        {"scheduling_delay_estimate_scope",
         "legacy wall-minus-coordination-thread estimate; quantized and excludes persistent compute workers; use process_cpu_cycle_delta for multi-threaded attribution"},
        {"release_lateness_us", timing_distribution(impl_->release_lateness_us)},
        {"publication_lateness_us", timing_distribution(impl_->publication_lateness_us)},
        {"pacing_wait_time_us", timing_distribution(impl_->pacing_wait_time_us)},
        {"property_query_cache", std::move(property_query_cache)},
        {"klu_pivot_updates", std::move(pivot_updates)},
        {"solver_phase_profile",
         {{"enabled", context.linear_solver_profile},
          {"property_batch_scope", "successful and failed node property evaluations; other assembly totals describe successful complete assemblies"},
          {"property_evaluation_lanes", impl_->property_evaluation_lanes},
          {"device_validation_lanes", impl_->device_validation_lanes},
          {"device_assembly_lanes", impl_->device_assembly_lanes},
          {"assembly_calls", impl_->assembly_calls},
          {"total_assembly_us", static_cast<double>(impl_->total_assembly_ns) / 1000.0},
          {"candidate_validity_checks", impl_->candidate_validity_checks},
          {"candidate_validity_us", static_cast<double>(impl_->candidate_validity_ns) / 1000.0},
          {"numeric_reset_us", static_cast<double>(impl_->numeric_reset_ns) / 1000.0},
          {"property_batch_evaluation_us", static_cast<double>(impl_->property_batch_evaluation_ns) / 1000.0},
          {"node_equation_assembly_us", static_cast<double>(impl_->node_equation_assembly_ns) / 1000.0},
          {"flow_equation_assembly_us", static_cast<double>(impl_->flow_equation_assembly_ns) / 1000.0},
          {"device_equation_assembly_us", static_cast<double>(impl_->device_equation_assembly_ns) / 1000.0},
          {"device_equation_merge_us", static_cast<double>(impl_->device_equation_merge_ns) / 1000.0},
          {"device_active_equation_assembly_us", static_cast<double>(impl_->device_active_equation_assembly_ns) / 1000.0},
          {"final_equation_assembly_us", static_cast<double>(impl_->final_equation_assembly_ns) / 1000.0},
          {"full_klu_refactorization_us", static_cast<double>(impl_->full_klu_refactorization_ns) / 1000.0},
          {"full_klu_solve_us", static_cast<double>(impl_->full_klu_solve_ns) / 1000.0},
          {"device_blocks", std::move(device_block_profile)},
          {"device_block_profile_truncated", impl_->device_block_profile_truncated},
          {"worst_solver_cycle", std::move(worst_cycle_profile)}}},
    };
    write_json_report(
        context.timing_report_output,
        report,
        "model-run timing report");
}

void ModelRunPerformanceRecorder::append_summary(
    OperationReport& report) const {
    if (impl_->klu_pivot_updates.attempts != 0U) {
        const auto& updates = impl_->klu_pivot_updates;
        add_summary_field(report, "KLU pivot updates",
            std::to_string(updates.successes) + " successful, " +
            std::to_string(updates.failures) + " failed; max " +
            fixed_value(static_cast<double>(updates.maximum_elapsed_ns) / 1.0e6, 3, "ms") +
            "; peak extra KLU memory " + std::to_string(updates.maximum_extra_memory_bytes) + " bytes");
    }
    if (impl_->collect_timing) {
        auto outer_wall_time_us = impl_->outer_wall_time_us;
        auto process_cpu_cycle_delta = impl_->process_cpu_cycle_delta;
        std::ranges::sort(outer_wall_time_us);
        std::ranges::sort(process_cpu_cycle_delta);
        add_summary_field(
            report,
            "Outer wall time",
            "p99 " +
                fixed_value(
                    percentile(outer_wall_time_us, 0.99) / 1.0e3,
                    3,
                    "ms") +
                ", p99.9 " +
                fixed_value(
                    percentile(outer_wall_time_us, 0.999) / 1.0e3,
                    3,
                    "ms") +
                ", max " +
                fixed_value(
                    (outer_wall_time_us.empty()
                         ? 0.0
                         : outer_wall_time_us.back()) /
                        1.0e3,
                    3,
                    "ms"));
        add_summary_field(
            report,
            "Process CPU work",
            "p99.9 " +
                fixed_value(
                    percentile(process_cpu_cycle_delta, 0.999) / 1.0e6,
                    3,
                    "Mcycles") +
                ", max " +
                fixed_value(
                    (process_cpu_cycle_delta.empty()
                         ? 0.0
                         : process_cpu_cycle_delta.back()) /
                        1.0e6,
                    3,
                    "Mcycles") +
                ", worst-wall " +
                fixed_value(
                    static_cast<double>(
                        impl_->worst_outer_cycle_process_cpu_cycles) /
                        1.0e6,
                    3,
                    "Mcycles"));
        add_summary_field(
            report,
            "Timing report",
            impl_->context.timing_report_output.string());
    }

    if (!impl_->context.linear_solver_profile) {
        return;
    }
    constexpr double nanoseconds_per_millisecond = 1.0e6;
    add_summary_field(
        report,
        "Residual assembly",
        std::to_string(impl_->assembly_calls) + " calls, " +
            fixed_value(
                static_cast<double>(impl_->total_assembly_ns) /
                    nanoseconds_per_millisecond,
                3,
                "ms total"));
    add_summary_field(
        report,
        "Candidate validity",
        std::to_string(impl_->candidate_validity_checks) + " checks, " +
            std::to_string(impl_->device_validation_lanes) + " lanes, " +
            fixed_value(
                static_cast<double>(impl_->candidate_validity_ns) /
                    nanoseconds_per_millisecond,
                3,
                "ms total"));
    add_summary_field(
        report,
        "Assembly breakdown",
        "properties (" +
            std::to_string(impl_->property_evaluation_lanes) +
            " lanes) " +
            fixed_value(
                static_cast<double>(impl_->property_batch_evaluation_ns) /
                    nanoseconds_per_millisecond,
                3,
                "ms") +
            ", pipe segments " +
            fixed_value(
                static_cast<double>(impl_->node_equation_assembly_ns) /
                    nanoseconds_per_millisecond,
                3,
                "ms") +
            ", flows " +
            fixed_value(
                static_cast<double>(impl_->flow_equation_assembly_ns) /
                    nanoseconds_per_millisecond,
                3,
                "ms") +
            ", devices " +
            std::string("(") +
            std::to_string(impl_->device_assembly_lanes) +
            " lanes) " +
            fixed_value(
                static_cast<double>(impl_->device_equation_assembly_ns) /
                    nanoseconds_per_millisecond,
                3,
                "ms") +
            ", merge " +
            fixed_value(
                static_cast<double>(impl_->device_equation_merge_ns) /
                    nanoseconds_per_millisecond,
                3,
                "ms"));
    add_summary_field(
        report,
        "KLU profile",
        "refactor " +
            fixed_value(
                static_cast<double>(impl_->full_klu_refactorization_ns) /
                    nanoseconds_per_millisecond,
                3,
                "ms") +
            ", solve " +
            fixed_value(
                static_cast<double>(impl_->full_klu_solve_ns) /
                    nanoseconds_per_millisecond,
                3,
                "ms"));
    if (impl_->context.device_static_condensation) {
        add_summary_field(
            report,
            "Static reduction profile",
            "internal factor " +
                fixed_value(
                    static_cast<double>(
                        impl_->condensation_internal_factorization_ns) /
                        nanoseconds_per_millisecond,
                    3,
                    "ms") +
                ", Schur assembly " +
                fixed_value(
                    static_cast<double>(
                        impl_->condensation_schur_assembly_ns) /
                        nanoseconds_per_millisecond,
                    3,
                    "ms") +
                ", reduced refactor " +
                fixed_value(
                    static_cast<double>(
                        impl_->condensation_reduced_refactorization_ns) /
                        nanoseconds_per_millisecond,
                    3,
                    "ms") +
                ", reduced solve " +
                fixed_value(
                    static_cast<double>(
                        impl_->condensation_reduced_solve_ns) /
                        nanoseconds_per_millisecond,
                    3,
                    "ms") +
                ", recovery " +
                fixed_value(
                    static_cast<double>(
                        impl_->condensation_internal_recovery_ns) /
                        nanoseconds_per_millisecond,
                    3,
                    "ms"));
    }
}

}  // namespace pts::application



