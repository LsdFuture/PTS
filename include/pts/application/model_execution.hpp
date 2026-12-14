#pragma once

#include <cstdint>
#include <filesystem>
#include <string>
#include <string_view>
#include <utility>
#include <vector>

namespace pts::application {

struct OperationSummaryField {
    std::string label;
    std::string value;
};

// Transport-neutral outcome of an application workflow.  Console, desktop,
// web, and test adapters decide how these fields are presented.
struct OperationReport {
    std::string headline;
    std::vector<OperationSummaryField> fields;
    std::vector<std::string> warnings;
};

inline void add_summary_field(
    OperationReport& report,
    std::string_view label,
    std::string value) {
    report.fields.push_back({std::string(label), std::move(value)});
}

struct ModelInitializeRequest {
    std::filesystem::path artifact_file;
    std::filesystem::path solver_file;
    std::filesystem::path scenario_file;
    std::filesystem::path output;
    std::filesystem::path failed_iterate_output;
    double preconditioning_duration_s{};
    double maximum_pseudo_step_s{1.0e8};
    std::uint32_t max_linear_solves{2000U};
};

struct ModelRunRequest {
    std::filesystem::path artifact_file;
    std::filesystem::path solver_file;
    std::filesystem::path scenario_file;
    std::filesystem::path trajectory_output;
    std::filesystem::path engineering_output;
    std::filesystem::path snapshot_input;
    std::filesystem::path snapshot_output;
    std::filesystem::path final_state_artifact_output;
    std::filesystem::path timing_report_output;
    std::filesystem::path status_report_output;
    std::filesystem::path diagnostic_package_directory;
    std::filesystem::path operator_control_directory;
    std::filesystem::path execution_control_file;
    std::string live_result_endpoint;
    std::string live_result_token;
    bool offline_ignore_deadline{};
    bool device_internal_presolve{};
    bool device_static_condensation{};
    bool linear_solver_profile{};
    bool jacobian_audit_on_failure{};
    double duration_s{1.0};
    std::uint64_t additional_cycles{};
    std::uint32_t offline_max_newton_iterations{};
    std::string run_mode{"fast"};
    std::string simulation_speed{"realtime"};
    std::string windows_priority_class{"normal"};
    std::string core_allocation_policy{"shared"};
    std::string output_write_mode{"sync"};
    // Empty means the mode-dependent default: realtime continues converged
    // overruns; fast/offline retains stop semantics.
    std::string deadline_miss_policy;
    std::string realtime_nonlinear_policy{"strict"};
    std::uint32_t pinned_physical_cores{};
    std::uint32_t maximum_consecutive_deadline_overruns{20U};
    double maximum_realtime_lag_s{0.060};
    std::uint32_t maximum_consecutive_approximate_steps{2U};
    std::uint32_t maximum_approximate_steps_per_second{5U};
    std::uint32_t trajectory_sample_every_cycles{1U};
    std::uint32_t output_queue_capacity_rows{256U};
    std::uint32_t output_flush_every_rows{};
    bool duration_was_specified{};
    bool cycles_were_specified{};
    bool offline_newton_was_specified{};

    [[nodiscard]] std::string_view effective_deadline_miss_policy() const noexcept {
        if (!deadline_miss_policy.empty()) {
            return deadline_miss_policy;
        }
        return run_mode == "realtime" ? "continue" : "stop";
    }
};

[[nodiscard]] OperationReport initialize_model(
    const ModelInitializeRequest& request);

[[nodiscard]] OperationReport run_model(ModelRunRequest request);

}  // namespace pts::application
