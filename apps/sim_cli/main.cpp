#include "sim_cli_internal.hpp"

#include "pts/model/document_io.hpp"
#include "pts/model/minimal_compiler.hpp"

#include <CLI/CLI.hpp>

#include <cstdlib>
#include <cstdint>
#include <filesystem>
#include <iostream>
#include <stdexcept>
#include <string>

using namespace pts::cli::detail;

int main(int argc, char** argv) {
    CLI::App app{"PTS first-release command-line interface"};
    app.require_subcommand(1);

    CLI::App* runtime_command = app.add_subcommand(
        "runtime",
        "Export or validate the transport-neutral desktop/web runtime API");
    runtime_command->require_subcommand(1);

    std::filesystem::path runtime_contract_output;
    CLI::App* runtime_contract = runtime_command->add_subcommand(
        "contract", "Export the machine-readable PTS runtime API contract");
    runtime_contract->add_option(
        "--output",
        runtime_contract_output,
        "Optional JSON output path; stdout is used when omitted");

    std::filesystem::path runtime_session_file;
    std::filesystem::path runtime_session_validation_output;
    CLI::App* runtime_validate_session = runtime_command->add_subcommand(
        "validate-session", "Validate a PTS run-session document");
    runtime_validate_session->add_option(
        "session-file", runtime_session_file)->required();
    runtime_validate_session->add_option(
        "--output",
        runtime_session_validation_output,
        "Optional structured JSON report path; stdout is used when omitted");

    CLI::App* model_command =
        app.add_subcommand(
            "model",
            "Export the catalog, validate, compile, inspect, initialize, or run a supported model");
    model_command->require_subcommand(1);

    std::filesystem::path model_file;
    std::filesystem::path initial_file;
    std::filesystem::path artifact_output;
    CLI::App* model_compile = model_command->add_subcommand(
        "compile", "Compile source JSON to a deterministic FlatBuffers .simpkg");
    model_compile->add_option("model-file", model_file)->required();
    model_compile->add_option("--initial", initial_file)->required();
    model_compile->add_option("--output", artifact_output)->required();

    std::filesystem::path component_catalog_output;
    CLI::App* model_catalog = model_command->add_subcommand(
        "catalog", "Export the machine-readable modeling component catalog");
    model_catalog->add_option(
        "--output",
        component_catalog_output,
        "Optional JSON output path; stdout is used when omitted");

    std::filesystem::path source_validation_model_file;
    std::filesystem::path source_validation_initial_file;
    std::filesystem::path source_validation_output;
    CLI::App* model_validate = model_command->add_subcommand(
        "validate", "Validate model source and initial-condition documents");
    model_validate->add_option(
        "model-file", source_validation_model_file)->required();
    model_validate->add_option(
        "--initial", source_validation_initial_file)->required();
    model_validate->add_option(
        "--output",
        source_validation_output,
        "Optional structured JSON report path; stdout is used when omitted");

    std::filesystem::path editor_layout_create_model_file;
    std::filesystem::path editor_layout_create_output;
    double editor_layout_grid_size_px = 20.0;
    bool editor_layout_no_snap_to_grid = false;
    CLI::App* model_create_layout = model_command->add_subcommand(
        "create-layout",
        "Create an empty graphical-editor layout sidecar for a source model");
    model_create_layout->add_option(
        "model-file", editor_layout_create_model_file)->required();
    model_create_layout->add_option(
        "--output", editor_layout_create_output)->required();
    model_create_layout->add_option(
        "--grid-size-px",
        editor_layout_grid_size_px,
        "Canvas grid size in pixels");
    model_create_layout->add_flag(
        "--no-snap-to-grid",
        editor_layout_no_snap_to_grid,
        "Disable grid snapping in the new document");

    std::filesystem::path editor_layout_file;
    std::filesystem::path editor_layout_model_file;
    std::filesystem::path editor_layout_validation_output;
    CLI::App* model_validate_layout = model_command->add_subcommand(
        "validate-layout",
        "Validate a graphical-editor layout sidecar against a source model");
    model_validate_layout->add_option(
        "layout-file", editor_layout_file)->required();
    model_validate_layout->add_option(
        "--model", editor_layout_model_file)->required();
    model_validate_layout->add_option(
        "--output",
        editor_layout_validation_output,
        "Optional structured JSON report path; stdout is used when omitted");

    std::filesystem::path editor_layout_migrate_file;
    std::filesystem::path editor_layout_migrate_model_file;
    std::filesystem::path editor_layout_migrate_output;
    CLI::App* model_migrate_layout = model_command->add_subcommand(
        "migrate-layout",
        "Migrate and validate a graphical-editor layout sidecar");
    model_migrate_layout->add_option(
        "layout-file", editor_layout_migrate_file)->required();
    model_migrate_layout->add_option(
        "--model", editor_layout_migrate_model_file)->required();
    model_migrate_layout->add_option(
        "--output", editor_layout_migrate_output)->required();

    std::filesystem::path inspect_artifact_file;
    std::filesystem::path inspection_output;
    CLI::App* model_inspect = model_command->add_subcommand(
        "inspect", "Inspect topology, equation size, devices, and boundary ports");
    model_inspect->add_option("artifact-file", inspect_artifact_file)->required();
    model_inspect->add_option(
        "--output", inspection_output, "Optional structured JSON report path");

    std::filesystem::path initialize_artifact_file;
    std::filesystem::path initialize_solver_file;
    std::filesystem::path initialize_scenario_file;
    std::filesystem::path initialized_artifact_output;
    std::filesystem::path initialize_failed_iterate_output;
    double initialize_preconditioning_duration_s = 0.0;
    double initialize_maximum_pseudo_step_s = 1.0e8;
    std::uint32_t initialize_max_linear_solves = 2000U;
    CLI::App* model_initialize = model_command->add_subcommand(
        "initialize", "Compute a consistent steady initial condition");
    model_initialize->add_option(
        "artifact-file", initialize_artifact_file)->required();
    model_initialize->add_option(
        "--solver", initialize_solver_file)->required();
    model_initialize->add_option(
        "--scenario",
        initialize_scenario_file,
        "Schema-v1 boundary scenario; its time-zero setpoint is held");
    model_initialize->add_option(
        "--output", initialized_artifact_output)->required();
    model_initialize->add_option(
        "--precondition-duration-s",
        initialize_preconditioning_duration_s,
        "Optional physical-time settling before the steady solve")
        ->check(CLI::Range(0.0, 60.0));
    model_initialize->add_option(
        "--failed-iterate-output",
        initialize_failed_iterate_output,
        "Optional .simpkg containing the last valid iterate after failure");
    model_initialize->add_option(
        "--maximum-pseudo-step-s",
        initialize_maximum_pseudo_step_s,
        "Maximum pseudo-time step used to regularize steady initialization")
        ->check(CLI::Range(1.0, 1.0e8));
    model_initialize->add_option(
        "--max-linear-solves",
        initialize_max_linear_solves,
        "Maximum linear solves used by steady initialization")
        ->check(CLI::Range(1U, 100000U));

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
    bool offline_ignore_deadline = false;
    bool device_internal_presolve = false;
    bool device_static_condensation = false;
    bool linear_solver_profile = false;
    bool jacobian_audit_on_failure = false;
    double duration_s = 1.0;
    std::uint64_t additional_cycles = 0U;
    std::uint32_t offline_max_newton_iterations = 0U;
    std::string run_mode = "fast";
    std::string simulation_speed = "realtime";
    std::string windows_priority_class = "normal";
    std::string core_allocation_policy = "shared";
    std::string output_write_mode = "sync";
    std::string deadline_miss_policy;
    std::string realtime_nonlinear_policy = "strict";
    std::uint32_t pinned_physical_cores = 0U;
    std::uint32_t maximum_consecutive_deadline_overruns =
        pts::application::ModelRunRequest{}.maximum_consecutive_deadline_overruns;
    double maximum_realtime_lag_ms = 60.0;
    std::uint32_t maximum_consecutive_approximate_steps = 2U;
    std::uint32_t maximum_approximate_steps_per_second = 5U;
    std::uint32_t trajectory_sample_every_cycles = 1U;
    std::uint32_t output_queue_capacity_rows = 256U;
    std::uint32_t output_flush_every_rows = 0U;
    CLI::App* model_run = model_command->add_subcommand(
        "run", "Run a compiled .simpkg with RT or offline reference settings");
    model_run->add_option("artifact-file", artifact_file)->required();
    model_run->add_option("--solver", solver_file)->required();
    model_run->add_option(
        "--scenario",
        scenario_file,
        "Boundary/runtime-program scenario for models with compiled boundary ports");
    CLI::Option* duration_option =
        model_run->add_option("--duration-s", duration_s)->check(CLI::PositiveNumber);
    CLI::Option* cycles_option = model_run
        ->add_option(
            "--cycles",
            additional_cycles,
            "Execute this many additional external cycles; use --cycles 1 for one-cycle advance")
        ->check(CLI::PositiveNumber);
    duration_option->excludes(cycles_option);
    cycles_option->excludes(duration_option);
    model_run->add_option("--output", trajectory_output, "Trajectory CSV path");
    model_run->add_option(
        "--trajectory-sample-every-cycles",
        trajectory_sample_every_cycles,
        "Write successful trajectory/engineering rows every N cycles; "
        "the initial, final, and failed rows are always written")
        ->check(CLI::Range(1U, 1000000U));
    model_run->add_option(
        "--engineering-output",
        engineering_output,
        "Optional derived engineering-result CSV path");
    model_run->add_option(
        "--live-result-endpoint",
        live_result_endpoint,
        "Optional 127.0.0.1:PORT latest-only engineering-result consumer; "
        "authentication token is read from PTS_LIVE_RESULT_TOKEN");
    model_run->add_option(
        "--output-write-mode",
        output_write_mode,
        "Result-file write mode: sync writes on the coordination thread; "
        "async uses bounded background queues")
        ->check(CLI::IsMember({"sync", "async"}));
    model_run->add_option(
        "--output-queue-capacity-rows",
        output_queue_capacity_rows,
        "Bounded rows per trajectory/engineering queue in async output mode")
        ->check(CLI::Range(1U, 65536U));
    model_run->add_option(
        "--output-flush-every-rows",
        output_flush_every_rows,
        "Make growing result files visible every N output rows; 0 flushes only "
        "at completion")
        ->check(CLI::Range(0U, 1000000U));
    model_run->add_option(
        "--snapshot-in", snapshot_input, "Resume from a bound .simsnap snapshot");
    model_run->add_option(
        "--snapshot-out", snapshot_output, "Atomically save the final .simsnap snapshot");
    model_run->add_option(
        "--final-state-package-out",
        final_state_artifact_output,
        "Write a reusable .simpkg whose initial physical state is the final committed state");
    model_run->add_option(
        "--timing-report-json",
        timing_report_output,
        "Optional cycle-phase, outer-wall, thread-CPU, and scheduling timing report");
    model_run->add_option(
        "--status-report-json",
        status_report_output,
        "Terminal run status JSON; defaults beside the trajectory output");
    model_run->add_option(
        "--operator-control-dir",
        operator_control_directory,
        "Enable local live operation through catalog.json and commands.jsonl "
        "in this directory (schema-v2 scenarios only)");
    model_run->add_option(
        "--execution-control-json",
        execution_control_file,
        "Optional atomic JSON control file for pausing and resuming at outer-cycle boundaries");
    model_run->add_option(
        "--diagnostic-package-dir",
        diagnostic_package_directory,
        "Failure diagnostic package directory; defaults beside the trajectory output");
    model_run->add_option(
        "--run-mode",
        run_mode,
        "Execution mode: fast computes without waiting; realtime follows an absolute wall clock")
        ->check(CLI::IsMember({"fast", "realtime"}));
    model_run->add_option(
        "--simulation-speed",
        simulation_speed,
        "Simulation-time speed ceiling: realtime, 2x, 5x, 10x, or 20x; "
        "unstable macro steps automatically fall back")
        ->check(CLI::IsMember({"realtime", "2x", "5x", "10x", "20x"}));
    model_run->add_option(
        "--windows-priority-class",
        windows_priority_class,
        "Windows scheduling priority used during cycle execution")
        ->check(CLI::IsMember({"normal", "high"}));
    model_run->add_option(
        "--core-allocation-policy",
        core_allocation_policy,
        "Physical-core use: shared lets all runtime threads share the pinned "
        "set; role-based reserves one coordinator core, middle compute cores, "
        "and one background I/O/control core (requires at least 4 pinned cores)")
        ->check(CLI::IsMember({"shared", "role-based"}));
    model_run->add_option(
        "--pin-physical-cores",
        pinned_physical_cores,
        "Bind the process to one logical processor on each of the first N available physical cores")
        ->check(CLI::Range(0U, 64U));
    model_run->add_option(
        "--deadline-miss-policy",
        deadline_miss_policy,
        "Real-time handling for a physically converged cycle that misses its "
        "wall-clock slot: stop or continue (default: continue for realtime, stop otherwise)")
        ->check(CLI::IsMember({"stop", "continue"}));
    model_run->add_option(
        "--max-consecutive-deadline-overruns",
        maximum_consecutive_deadline_overruns,
        "Maximum allowed consecutive physically converged real-time deadline "
        "overruns without meaningful absolute-timeline catch-up progress before "
        "stopping when --deadline-miss-policy continue is active (default: 20)")
        ->check(CLI::Range(1U, 100U));
    model_run->add_option(
        "--maximum-realtime-lag-ms",
        maximum_realtime_lag_ms,
        "Maximum accumulated delay from the original absolute real-time "
        "timeline before stopping in continue mode; no physical cycles are skipped")
        ->check(CLI::Range(1.0, 10000.0));
    model_run->add_option(
        "--realtime-nonlinear-policy",
        realtime_nonlinear_policy,
        "Nonlinear handling in real-time/realtime-speed operation: strict "
        "stops on nonconvergence; guarded-approximate may commit a fully valid "
        "near-converged state before the wall-clock deadline and raises a warning")
        ->check(CLI::IsMember({"strict", "guarded-approximate"}));
    model_run->add_option(
        "--max-consecutive-approximate-steps",
        maximum_consecutive_approximate_steps,
        "Maximum consecutive guarded approximate commits before stopping")
        ->check(CLI::Range(1U, 20U));
    model_run->add_option(
        "--max-approximate-steps-per-second",
        maximum_approximate_steps_per_second,
        "Maximum guarded approximate commits in a rolling one-second window")
        ->check(CLI::Range(1U, 50U));
    model_run->add_flag(
        "--offline-ignore-deadline",
        offline_ignore_deadline,
        "Disable wall-clock deadline enforcement for offline trajectory analysis");
    CLI::Option* internal_presolve_option = model_run->add_flag(
        "--device-internal-presolve",
        device_internal_presolve,
        "Experimentally pre-solve declared equipment-internal equation blocks before coupled Newton");
    CLI::Option* static_condensation_option = model_run->add_flag(
        "--device-static-condensation",
        device_static_condensation,
        "Experimentally eliminate the selected equipment-internal linear block with an exact Schur complement");
    internal_presolve_option->excludes(static_condensation_option);
    model_run->add_flag(
        "--linear-solver-profile",
        linear_solver_profile,
        "Measure linear factorization, solve, Schur assembly, and recovery stages for offline diagnosis");
    model_run->add_flag(
        "--jacobian-audit-on-failure",
        jacobian_audit_on_failure,
        "After nonlinear failure, compare the global analytic Jacobian with finite differences (offline only)");
    CLI::Option* offline_newton_option = model_run->add_option(
        "--offline-max-newton-iterations",
        offline_max_newton_iterations,
        "Override the per-substep Newton limit only with --offline-ignore-deadline")
        ->check(CLI::Range(1U, 64U));

    CLI11_PARSE(app, argc, argv);

    try {
        if (*runtime_contract) {
            return execute_runtime_contract({runtime_contract_output});
        }
        if (*runtime_validate_session) {
            return execute_runtime_session_validate({
                runtime_session_file,
                runtime_session_validation_output,
            });
        }
        if (*model_compile) {
            return execute_model_compile(
                {model_file, initial_file, artifact_output});
        }
        if (*model_catalog) {
            return execute_model_catalog({component_catalog_output});
        }
        if (*model_validate) {
            return execute_model_validate({
                source_validation_model_file,
                source_validation_initial_file,
                source_validation_output,
            });
        }
        if (*model_create_layout) {
            return execute_model_layout_create({
                editor_layout_create_model_file,
                editor_layout_create_output,
                editor_layout_grid_size_px,
                !editor_layout_no_snap_to_grid,
            });
        }
        if (*model_validate_layout) {
            return execute_model_layout_validate({
                editor_layout_file,
                editor_layout_model_file,
                editor_layout_validation_output,
            });
        }
        if (*model_migrate_layout) {
            return execute_model_layout_migrate({
                editor_layout_migrate_file,
                editor_layout_migrate_model_file,
                editor_layout_migrate_output,
            });
        }
        if (*model_inspect) {
            return execute_model_inspect(
                {inspect_artifact_file, inspection_output});
        }
        if (*model_initialize) {
            return execute_model_initialize({
                initialize_artifact_file,
                initialize_solver_file,
                initialize_scenario_file,
                initialized_artifact_output,
                initialize_failed_iterate_output,
                initialize_preconditioning_duration_s,
                initialize_maximum_pseudo_step_s,
                initialize_max_linear_solves,
            });
        }
        if (*model_run) {
            char* live_result_token_environment = nullptr;
            std::size_t live_result_token_size = 0U;
            const errno_t live_result_token_error = _dupenv_s(
                &live_result_token_environment,
                &live_result_token_size,
                "PTS_LIVE_RESULT_TOKEN");
            std::string live_result_token;
            if (live_result_token_error == 0 &&
                live_result_token_environment != nullptr) {
                live_result_token = live_result_token_environment;
            }
            std::free(live_result_token_environment);
            return execute_model_run({
                .artifact_file = artifact_file,
                .solver_file = solver_file,
                .scenario_file = scenario_file,
                .trajectory_output = trajectory_output,
                .engineering_output = engineering_output,
                .snapshot_input = snapshot_input,
                .snapshot_output = snapshot_output,
                .final_state_artifact_output = final_state_artifact_output,
                .timing_report_output = timing_report_output,
                .status_report_output = status_report_output,
                .diagnostic_package_directory =
                    diagnostic_package_directory,
                .operator_control_directory = operator_control_directory,
                .execution_control_file = execution_control_file,
                .live_result_endpoint = live_result_endpoint,
                .live_result_token = std::move(live_result_token),
                .offline_ignore_deadline = offline_ignore_deadline,
                .device_internal_presolve = device_internal_presolve,
                .device_static_condensation = device_static_condensation,
                .linear_solver_profile = linear_solver_profile,
                .jacobian_audit_on_failure = jacobian_audit_on_failure,
                .duration_s = duration_s,
                .additional_cycles = additional_cycles,
                .offline_max_newton_iterations =
                    offline_max_newton_iterations,
                .run_mode = run_mode,
                .simulation_speed = simulation_speed,
                .windows_priority_class = windows_priority_class,
                .core_allocation_policy = core_allocation_policy,
                .output_write_mode = output_write_mode,
                .deadline_miss_policy = deadline_miss_policy,
                .realtime_nonlinear_policy = realtime_nonlinear_policy,
                .pinned_physical_cores = pinned_physical_cores,
                .maximum_consecutive_deadline_overruns =
                    maximum_consecutive_deadline_overruns,
                .maximum_realtime_lag_s =
                    maximum_realtime_lag_ms / 1000.0,
                .maximum_consecutive_approximate_steps =
                    maximum_consecutive_approximate_steps,
                .maximum_approximate_steps_per_second =
                    maximum_approximate_steps_per_second,
                .trajectory_sample_every_cycles =
                    trajectory_sample_every_cycles,
                .output_queue_capacity_rows = output_queue_capacity_rows,
                .output_flush_every_rows = output_flush_every_rows,
                .duration_was_specified = duration_option->count() != 0U,
                .cycles_were_specified = cycles_option->count() != 0U,
                .offline_newton_was_specified =
                    offline_newton_option->count() != 0U,
            });
        }
    } catch (const pts::model::ModelCompileError& error) {
        std::cerr << "INVALID MODEL: " << error.what() << '\n';
        return invalid_or_failed;
    } catch (const pts::model::DocumentError& error) {
        std::cerr << "INVALID: " << error.what() << '\n';
        return invalid_or_failed;
    } catch (const std::exception& error) {
        std::cerr << "FAILED: " << error.what() << '\n';
        return invalid_or_failed;
    }

    return invalid_or_failed;
}
