#include "model_execution_internal.hpp"
#include "model_run_performance.hpp"
#include "model_run_reporting.hpp"

#include "pts/model/boundary_program.hpp"
#include "pts/model/document_io.hpp"
#include "pts/model/engineering_results.hpp"
#include "pts/model/minimal_compiler.hpp"
#include "pts/runtime/async_text_writer.hpp"
#include "pts/runtime/committed_frame_queue.hpp"
#include "pts/runtime/execution_control.hpp"
#include "pts/runtime/latest_engineering_frame_publisher.hpp"
#include "pts/runtime/latest_text_file_publisher.hpp"
#include "pts/runtime/operator_command_inbox.hpp"
#include "pts/runtime/operator_controls.hpp"
#include "pts/runtime/runtime_program_compiler.hpp"
#include "pts/runtime/simulation_runtime.hpp"
#include "pts/runtime/simulation_speed.hpp"
#include "pts/runtime/snapshot.hpp"
#include "pts/runtime/windows_scheduling.hpp"
#include "pts/solver/five_equation_network.hpp"

#include <Windows.h>

#include <algorithm>
#include <bit>
#include <chrono>
#include <cmath>
#include <deque>
#include <filesystem>
#include <fstream>
#include <iomanip>
#include <limits>
#include <memory>
#include <optional>
#include <sstream>
#include <stdexcept>
#include <string>
#include <thread>
#include <utility>
#include <vector>

namespace pts::application {

OperationReport run_model(ModelRunRequest options) {
    OperationReport report{.headline = "PASS model run"};
    const std::filesystem::path& artifact_file = options.artifact_file;
    const std::filesystem::path& solver_file = options.solver_file;
    const std::filesystem::path& scenario_file = options.scenario_file;
    std::filesystem::path trajectory_output =
        std::move(options.trajectory_output);
    const std::filesystem::path& engineering_output =
        options.engineering_output;
    const std::filesystem::path& snapshot_input = options.snapshot_input;
    const std::filesystem::path& snapshot_output = options.snapshot_output;
    const std::filesystem::path& final_state_artifact_output =
        options.final_state_artifact_output;
    const std::filesystem::path& timing_report_output =
        options.timing_report_output;
    std::filesystem::path status_report_output =
        std::move(options.status_report_output);
    std::filesystem::path diagnostic_package_directory =
        std::move(options.diagnostic_package_directory);
    const std::filesystem::path& operator_control_directory =
        options.operator_control_directory;
    const std::filesystem::path& execution_control_file =
        options.execution_control_file;
    const std::string& live_result_endpoint = options.live_result_endpoint;
    const std::string& live_result_token = options.live_result_token;
    const bool offline_ignore_deadline = options.offline_ignore_deadline;
    const bool device_internal_presolve = options.device_internal_presolve;
    const bool device_static_condensation = options.device_static_condensation;
    const bool linear_solver_profile = options.linear_solver_profile;
    const bool jacobian_audit_on_failure = options.jacobian_audit_on_failure;
    double duration_s = options.duration_s;
    const std::uint64_t additional_cycles = options.additional_cycles;
    const std::uint32_t offline_max_newton_iterations =
        options.offline_max_newton_iterations;
    const std::string& run_mode = options.run_mode;
    const std::string& simulation_speed = options.simulation_speed;
    const std::string& windows_priority_class =
        options.windows_priority_class;
    const std::string& core_allocation_policy =
        options.core_allocation_policy;
    const std::string& output_write_mode = options.output_write_mode;
    const bool async_output = output_write_mode == "async";
    const std::string deadline_miss_policy{options.effective_deadline_miss_policy()};
    const std::string& realtime_nonlinear_policy =
        options.realtime_nonlinear_policy;
    const std::uint32_t pinned_physical_cores =
        options.pinned_physical_cores;
    const std::uint32_t maximum_consecutive_deadline_overruns =
        options.maximum_consecutive_deadline_overruns;
    const double maximum_realtime_lag_s =
        options.maximum_realtime_lag_s;
    const std::uint32_t maximum_consecutive_approximate_steps =
        options.maximum_consecutive_approximate_steps;
    const std::uint32_t maximum_approximate_steps_per_second =
        options.maximum_approximate_steps_per_second;
    const std::uint32_t trajectory_sample_every_cycles =
        options.trajectory_sample_every_cycles;
    const std::uint32_t output_queue_capacity_rows =
        options.output_queue_capacity_rows;
    const std::uint32_t output_flush_every_rows =
        options.output_flush_every_rows;
    const bool duration_was_specified = options.duration_was_specified;
    const bool cycles_were_specified = options.cycles_were_specified;
    const bool offline_newton_was_specified =
        options.offline_newton_was_specified;
    if (!live_result_endpoint.empty() && engineering_output.empty()) {
        throw std::invalid_argument(
            "--live-result-endpoint requires --engineering-output");
    }
    if (!live_result_endpoint.empty() && live_result_token.empty()) {
        throw std::invalid_argument(
            "--live-result-endpoint requires PTS_LIVE_RESULT_TOKEN");
    }

    const auto model_run_started =
        std::chrono::steady_clock::now();
    const auto package = read_binary_file(artifact_file, "binary model package");
    const auto compiled = pts::model::load_model_package_for_runtime(package);
    const auto solver_document =
        pts::model::read_json_document(solver_file);
    if (!solver_document.contains("mode") ||
        !solver_document.at("mode").is_string()) {
        throw std::invalid_argument("solver settings require a string mode");
    }
    const std::string solver_mode =
        solver_document.at("mode").get<std::string>();
    const bool realtime_paced = run_mode == "realtime";
    const bool continue_converged_deadline_overruns =
        deadline_miss_policy == "continue";
    const bool guarded_approximation_requested =
        realtime_nonlinear_policy == "guarded-approximate";
    const auto requested_speed_mode =
        pts::runtime::parse_simulation_speed_mode(simulation_speed);
    pts::runtime::SimulationSpeedController speed_controller(
        requested_speed_mode,
        25U);
    if (realtime_paced &&
        (solver_mode != "RT" || offline_ignore_deadline)) {
        throw std::invalid_argument(
            "--run-mode realtime requires RT solver settings with "
            "deadline enforcement enabled");
    }
    if (continue_converged_deadline_overruns && !realtime_paced) {
        throw std::invalid_argument(
            "--deadline-miss-policy continue requires "
            "--run-mode realtime");
    }
    if (!std::isfinite(maximum_realtime_lag_s) ||
        maximum_realtime_lag_s <= 0.0) {
        throw std::invalid_argument(
            "maximum real-time lag must be positive and finite");
    }
    if (guarded_approximation_requested && !realtime_paced) {
        throw std::invalid_argument(
            "--realtime-nonlinear-policy guarded-approximate requires "
            "--run-mode realtime");
    }
    auto settings = solver_mode == "RT"
        ? pts::model::compile_rt_solver_settings(solver_document)
        : pts::model::compile_reference_solver_settings(solver_document);
    const double base_step_s = settings.outer_step_s;
    const double configured_deadline_s = settings.deadline_s;
    if (guarded_approximation_requested) {
        settings.realtime_nonlinear_policy =
            pts::solver::RealtimeNonlinearPolicy::
                guarded_approximate;
        settings.nonlinear_soft_deadline_s =
            0.75 * configured_deadline_s;
        settings.approximate_residual_tolerance =
            10.0 * settings.residual_tolerance;
        settings.approximate_increment_tolerance =
            10.0 * settings.increment_tolerance;
        settings.approximate_maximum_residual_ratio = 0.98;
        settings.approximate_minimum_damping = 0.125;
        settings.valid_domain_relative_margin = 1.0e-8;
    }
    if (offline_ignore_deadline) {
        // This switch separates numerical/physical trajectory
        // validation from real-time scheduling validation.  It does
        // not change the outer step, nonlinear budgets, tolerances,
        // or the default stop-and-rollback contract.
        settings.deadline_s = 24.0 * 60.0 * 60.0;
    }
    if (offline_newton_was_specified) {
        if (!offline_ignore_deadline) {
            throw std::invalid_argument(
                "--offline-max-newton-iterations requires "
                "--offline-ignore-deadline");
        }
        settings.max_newton_iterations =
            offline_max_newton_iterations;
        std::uint32_t total_bounded_substeps = 0U;
        for (std::size_t attempt = 0U;
             attempt < settings.allowed_substep_count;
             ++attempt) {
            total_bounded_substeps +=
                settings.allowed_substeps[attempt];
        }
        settings.max_linear_solves = std::max(
            settings.max_linear_solves,
            offline_max_newton_iterations *
                total_bounded_substeps);
    }
    if (jacobian_audit_on_failure &&
        !offline_ignore_deadline) {
        throw std::invalid_argument(
            "--jacobian-audit-on-failure requires "
            "--offline-ignore-deadline");
    }
    if (core_allocation_policy == "role-based" &&
        pinned_physical_cores < 4U) {
        throw std::invalid_argument(
            "--core-allocation-policy role-based requires "
            "--pin-physical-cores 4 or greater");
    }
    if (core_allocation_policy != "shared" &&
        core_allocation_policy != "role-based") {
        throw std::invalid_argument(
            "core allocation policy must be shared or role-based");
    }
    settings.enable_internal_block_predictor =
        device_internal_presolve;
    settings.enable_static_condensation =
        device_static_condensation;
    settings.enable_linear_solver_profiling =
        linear_solver_profile;
    settings.enable_jacobian_audit_on_failure =
        jacobian_audit_on_failure;
    std::optional<pts::model::CompiledBoundaryProgram> boundary_program;
    std::optional<pts::runtime::CompiledRuntimeProgram> runtime_program;
    std::optional<nlohmann::json> scenario_document;
    std::optional<nlohmann::json> operator_control_catalog;
    if (!scenario_file.empty()) {
        scenario_document = pts::model::read_json_document(scenario_file);
        if (!scenario_document->contains("schema_version") ||
            (!scenario_document->at("schema_version").is_number_integer() &&
             !scenario_document->at("schema_version").is_number_unsigned())) {
            throw std::invalid_argument(
                "scenario requires an integer schema_version");
        }
        const auto scenario_version =
            scenario_document->at("schema_version").get<std::int64_t>();
        if (scenario_version == 1) {
            if (!operator_control_directory.empty()) {
                throw std::invalid_argument(
                    "--operator-control-dir requires a schema-v2 "
                    "runtime scenario");
            }
            boundary_program = pts::model::compile_boundary_program(
                compiled, *scenario_document);
        } else if (scenario_version == 2) {
            if (!operator_control_directory.empty()) {
                auto prepared =
                    pts::runtime::prepare_operator_controls(
                        compiled, *scenario_document);
                *scenario_document =
                    std::move(prepared.scenario_document);
                operator_control_catalog =
                    std::move(prepared.catalog);
            }
            runtime_program = pts::runtime::compile_runtime_program(
                compiled, *scenario_document);
            if (std::bit_cast<std::uint64_t>(runtime_program->sample_period_s()) !=
                std::bit_cast<std::uint64_t>(settings.outer_step_s)) {
                throw std::invalid_argument(
                    "runtime-program sample period must equal outer_step_s");
            }
        } else {
            throw std::invalid_argument(
                "scenario schema_version must be 1 or 2");
        }
        const double program_duration = runtime_program.has_value()
            ? runtime_program->duration_s()
            : boundary_program->duration_s();
        if (!duration_was_specified &&
            !cycles_were_specified) {
            duration_s = program_duration;
        } else if (
            duration_was_specified &&
            duration_s > program_duration) {
            throw std::invalid_argument(
                "duration-s may not exceed the scenario duration");
        }
    } else if (!compiled.boundary_ports.empty()) {
        throw std::invalid_argument(
            "compiled model has boundary ports and requires --scenario");
    } else if (!operator_control_directory.empty()) {
        throw std::invalid_argument(
            "--operator-control-dir requires --scenario with a "
            "schema-v2 runtime program");
    }
    const double exact_cycles = duration_s / settings.outer_step_s;
    const auto duration_cycle_count =
        static_cast<std::uint64_t>(std::llround(exact_cycles));
    if (duration_cycle_count == 0 ||
        std::abs(
            static_cast<double>(duration_cycle_count) -
            exact_cycles) > 1.0e-10) {
        throw std::invalid_argument(
            "duration-s must be a positive integer multiple of outer_step_s");
    }
    if (trajectory_output.empty()) {
        trajectory_output =
            std::filesystem::path("out") / compiled.model_id / "trajectory.csv";
    }
    if (status_report_output.empty()) {
        status_report_output = trajectory_output;
        status_report_output.replace_extension(".status.json");
    }
    if (diagnostic_package_directory.empty()) {
        diagnostic_package_directory = trajectory_output;
        diagnostic_package_directory.replace_extension(".diagnostic");
    }
    if (status_report_output.extension() != ".json") {
        throw std::invalid_argument(
            "status report output must use .json");
    }
    if (!engineering_output.empty() &&
        engineering_output.lexically_normal() ==
            trajectory_output.lexically_normal()) {
        throw std::invalid_argument(
            "engineering output must differ from the canonical trajectory path");
    }
    if (!timing_report_output.empty() &&
        timing_report_output.extension() != ".json") {
        throw std::invalid_argument(
            "timing report output must use .json");
    }
    if (!timing_report_output.empty() &&
        (timing_report_output.lexically_normal() ==
             trajectory_output.lexically_normal() ||
         (!engineering_output.empty() &&
          timing_report_output.lexically_normal() ==
              engineering_output.lexically_normal()) ||
         (!snapshot_output.empty() &&
          timing_report_output.lexically_normal() ==
              snapshot_output.lexically_normal()))) {
        throw std::invalid_argument(
            "timing report output must differ from trajectory, "
            "engineering, and snapshot outputs");
    }
    if (status_report_output.lexically_normal() ==
            trajectory_output.lexically_normal() ||
        (!engineering_output.empty() &&
         status_report_output.lexically_normal() ==
             engineering_output.lexically_normal()) ||
        (!timing_report_output.empty() &&
         status_report_output.lexically_normal() ==
             timing_report_output.lexically_normal()) ||
        (!snapshot_output.empty() &&
         status_report_output.lexically_normal() ==
             snapshot_output.lexically_normal())) {
        throw std::invalid_argument(
            "status report output must differ from trajectory, "
            "engineering, timing, and snapshot outputs");
    }
    if (std::filesystem::exists(diagnostic_package_directory) &&
        !std::filesystem::is_directory(
            diagnostic_package_directory)) {
        throw std::invalid_argument(
            "diagnostic package path exists and is not a directory");
    }
    if (diagnostic_package_directory.lexically_normal() ==
            trajectory_output.lexically_normal() ||
        diagnostic_package_directory.lexically_normal() ==
            status_report_output.lexically_normal() ||
        (!engineering_output.empty() &&
         diagnostic_package_directory.lexically_normal() ==
             engineering_output.lexically_normal()) ||
        (!timing_report_output.empty() &&
         diagnostic_package_directory.lexically_normal() ==
             timing_report_output.lexically_normal()) ||
        (!snapshot_output.empty() &&
         diagnostic_package_directory.lexically_normal() ==
             snapshot_output.lexically_normal())) {
        throw std::invalid_argument(
            "diagnostic package directory must differ from all "
            "file outputs");
    }
    const auto requested_priority =
        windows_priority_class == "high"
        ? pts::runtime::WindowsPriorityClass::high
        : pts::runtime::WindowsPriorityClass::normal;
    const auto requested_core_allocation =
        core_allocation_policy == "role-based"
        ? pts::runtime::WindowsCoreAllocationPolicy::role_based
        : pts::runtime::WindowsCoreAllocationPolicy::shared;
    // Establish process and coordinator affinity before any persistent solver,
    // output, control, or live-result worker is created.
    const pts::runtime::ScopedWindowsScheduling windows_scheduling({
        .priority_class = requested_priority,
        .pinned_physical_cores = pinned_physical_cores,
        .core_allocation_policy = requested_core_allocation,
    });
    const auto& scheduling_report = windows_scheduling.report();
    const std::uint64_t background_affinity_mask =
        scheduling_report.background_affinity_mask;
    pts::runtime::LatestTextFilePublisher status_publisher(
        status_report_output, background_affinity_mask);
    ensure_parent_directory(trajectory_output);
    std::ofstream stream(trajectory_output, std::ios::trunc);
    if (!stream) {
        throw std::runtime_error(
            "cannot create trajectory CSV: " + trajectory_output.string());
    }
    stream << std::setprecision(17);
    write_trajectory_header(stream, compiled);
    std::ofstream engineering_stream;
    // Engineering evaluation calls device models and their property
    // backends. In deferred-output mode it runs on the writer thread, so it
    // must not share mutable CoolProp AbstractState handles or device caches
    // with the real-time solver. Loading the package a second time creates an
    // equivalent, independently owned evaluation network for that thread.
    std::optional<pts::model::CompiledNetwork> engineering_output_model;
    std::optional<pts::model::EngineeringResultEvaluator>
        engineering_evaluator;
    if (!engineering_output.empty()) {
        ensure_parent_directory(engineering_output);
        engineering_stream.open(engineering_output, std::ios::trunc);
        if (!engineering_stream) {
            throw std::runtime_error(
                "cannot create engineering-result CSV: " +
                engineering_output.string());
        }
        engineering_stream << std::setprecision(17);
        write_engineering_header(engineering_stream, compiled);
        if (async_output) {
            engineering_output_model.emplace(
                pts::model::load_model_package_for_runtime(package));
        }
        const auto& engineering_network = engineering_output_model.has_value()
            ? engineering_output_model->network
            : compiled.network;
        engineering_evaluator.emplace(engineering_network);
    }
    std::optional<pts::runtime::LatestEngineeringFramePublisher>
        live_result_publisher;
    std::string live_result_connection_warning;
    if (!live_result_endpoint.empty()) {
        try {
            live_result_publisher.emplace(
                live_result_endpoint,
                live_result_token,
                make_engineering_header(compiled),
                background_affinity_mask);
        } catch (const std::exception& error) {
            live_result_connection_warning = error.what();
            report.warnings.push_back(
                "latest-only live result connection unavailable; "
                "continuing with engineering CSV fallback: " +
                std::string(error.what()));
        }
    }
    std::uint64_t live_result_sequence = 0U;
    const auto publish_live_engineering_row = [&](const std::string& row) {
        if (live_result_publisher.has_value()) {
            static_cast<void>(live_result_publisher->publish(
                live_result_sequence++, row));
        }
    };
    if (output_flush_every_rows > 0U) {
        stream.flush();
        if (engineering_stream.is_open()) {
            engineering_stream.flush();
        }
        if (!stream ||
            (engineering_stream.is_open() && !engineering_stream)) {
            throw std::runtime_error(
                "initial result header flush failed");
        }
    }
    constexpr std::size_t reserved_output_row_bytes = 64U * 1024U;
    std::optional<pts::runtime::BoundedAsyncTextWriter>
        trajectory_async_writer;
    std::optional<pts::runtime::BoundedAsyncTextWriter>
        engineering_async_writer;
    std::optional<pts::runtime::CommittedFrameQueue>
        committed_frame_queue;
    if (async_output) {
        trajectory_async_writer.emplace(
            stream,
            output_queue_capacity_rows,
            reserved_output_row_bytes,
            output_flush_every_rows,
            background_affinity_mask);
        if (engineering_stream.is_open()) {
            engineering_async_writer.emplace(
                engineering_stream,
                output_queue_capacity_rows,
                reserved_output_row_bytes,
                output_flush_every_rows,
                background_affinity_mask);
        }
    }
    std::uint32_t trajectory_rows_since_flush = 0U;
    std::uint32_t engineering_rows_since_flush = 0U;
    const auto flush_sync_output_if_due =
        [&](std::ostream& output_stream,
            std::uint32_t& rows_since_flush) {
            if (output_flush_every_rows == 0U) {
                return;
            }
            ++rows_since_flush;
            if (rows_since_flush < output_flush_every_rows) {
                return;
            }
            output_stream.flush();
            if (!output_stream) {
                throw std::runtime_error(
                    "synchronous text output periodic flush failed");
            }
            rows_since_flush = 0U;
        };
    const auto write_result_sample =
        [&](const double time_s,
            const pts::core::ModelState& current_state,
            const pts::core::ModelState& previous_state,
            const std::span<const double> equation_block_inputs,
            const std::span<const pts::solver::ThermalObservation> thermal_observations,
            const double interval_s,
            const pts::solver::NetworkStepResult& step_result,
            const pts::runtime::RunStatusCode runtime_status,
            const bool sample_fresh,
            const bool write_engineering,
            const bool delivery_required) {
            if (committed_frame_queue.has_value()) {
                return committed_frame_queue->publish({
                    .time_s = time_s,
                    .current_state = &current_state,
                    .previous_state = &previous_state,
                    .equation_block_inputs = equation_block_inputs,
                    .thermal_observations = thermal_observations,
                    .step_result = &step_result,
                    .runtime_status = runtime_status,
                    .interval_s = interval_s,
                    .sample_fresh = sample_fresh,
                    .write_engineering = write_engineering,
                    .delivery_required = delivery_required,
                });
            }
            write_trajectory_row(
                stream,
                time_s,
                current_state,
                step_result,
                runtime_status,
                sample_fresh);
            flush_sync_output_if_due(
                stream,
                trajectory_rows_since_flush);
            if (write_engineering) {
                std::string engineering_row = make_engineering_row(
                    time_s,
                    engineering_evaluator->evaluate(
                        current_state,
                        previous_state,
                        interval_s,
                        equation_block_inputs, thermal_observations));
                publish_live_engineering_row(engineering_row);
                engineering_stream << engineering_row;
                flush_sync_output_if_due(
                    engineering_stream,
                    engineering_rows_since_flush);
            }
            return true;
        };
    bool output_finished = false;
    const auto finish_output = [&]() {
        if (output_finished) {
            return;
        }
        if (committed_frame_queue.has_value()) {
            committed_frame_queue->close();
        }
        if (live_result_publisher.has_value()) {
            live_result_publisher->close();
        }
        if (trajectory_async_writer.has_value()) {
            trajectory_async_writer->close();
        } else {
            stream.flush();
        }
        if (engineering_async_writer.has_value()) {
            engineering_async_writer->close();
        } else if (engineering_stream.is_open()) {
            engineering_stream.flush();
        }
        if (!stream ||
            (engineering_stream.is_open() && !engineering_stream)) {
            throw std::runtime_error(
                "trajectory or engineering-result output flush failed");
        }
        output_finished = true;
    };

    pts::core::ModelState state = compiled.initial_state;
    const pts::runtime::SnapshotBinding snapshot_binding =
        pts::runtime::make_snapshot_binding(
            compiled,
            solver_document,
            scenario_document.has_value() ? &*scenario_document : nullptr,
            settings.outer_step_s);
    std::optional<pts::solver::NetworkStepperRuntimeState>
        restored_stepper_state;
    std::optional<pts::runtime::RuntimeProgramState>
        restored_runtime_program_state;
    if (!snapshot_input.empty()) {
        if (snapshot_input.extension() != ".simsnap") {
            throw std::invalid_argument("snapshot input must use .simsnap");
        }
        const std::optional<pts::runtime::RuntimeProgramSnapshotShape>
            runtime_shape = runtime_program.has_value()
            ? std::optional<pts::runtime::RuntimeProgramSnapshotShape>{{
                  runtime_program->input_count(),
                  runtime_program->controller_count(),
              }}
            : std::nullopt;
        const auto restored = pts::runtime::load_runtime_snapshot(
            read_binary_file(snapshot_input, "runtime snapshot"),
            snapshot_binding,
            compiled.network.nodes.size(),
            compiled.network.flows.size(),
            runtime_shape,
            compiled.network.heat_walls.size(),
            compiled.initial_state.device_values.size());
        if (!runtime_program.has_value() &&
            restored.runtime_program_state.has_value()) {
            throw std::invalid_argument(
                "runtime-program snapshot requires a schema-v2 runtime program");
        }
        state = restored.state;
        restored_stepper_state = restored.stepper_state;
        restored_runtime_program_state = restored.runtime_program_state;
    }
    if (!snapshot_output.empty() && snapshot_output.extension() != ".simsnap") {
        throw std::invalid_argument("snapshot output must use .simsnap");
    }
    if (!final_state_artifact_output.empty() &&
        final_state_artifact_output.extension() != ".simpkg") {
        throw std::invalid_argument(
            "final-state package output must use .simpkg");
    }
    const std::uint64_t start_cycle = state.committed_cycle;
    std::uint64_t cycle_count = duration_cycle_count;
    if (cycles_were_specified) {
        if (additional_cycles >
            std::numeric_limits<std::uint64_t>::max() - start_cycle) {
            throw std::invalid_argument(
                "requested additional cycle count overflows the cycle index");
        }
        cycle_count = start_cycle + additional_cycles;
        if (runtime_program.has_value() &&
            cycle_count > runtime_program->duration_cycles()) {
            throw std::invalid_argument(
                "additional cycles may not exceed the runtime-program duration");
        }
        if (boundary_program.has_value()) {
            const auto boundary_cycle_count =
                static_cast<std::uint64_t>(std::llround(
                    boundary_program->duration_s() /
                    settings.outer_step_s));
            if (cycle_count > boundary_cycle_count) {
                throw std::invalid_argument(
                    "additional cycles may not exceed the boundary-program duration");
            }
        }
    }
    if (start_cycle > cycle_count) {
        throw std::invalid_argument(
            "target duration precedes the restored snapshot cycle");
    }
    pts::solver::SolverParallelExecutionConfig parallel_execution;
    if (requested_core_allocation ==
        pts::runtime::WindowsCoreAllocationPolicy::role_based) {
        parallel_execution.maximum_lanes =
            1U + scheduling_report.compute_affinity_masks.size();
        parallel_execution.worker_affinity_masks =
            scheduling_report.compute_affinity_masks;
    }
    pts::solver::FiveEquationNetworkStepper stepper(
        compiled.network, std::move(parallel_execution));
    if (device_static_condensation) {
        stepper.configure_static_condensation_trial();
    }
    if (boundary_program.has_value()) {
        // Boundary rows are part of the fixed numeric equation structure.
        // Activate them before the one-time KLU factorization; later calls
        // only update their target values.
        boundary_program->apply(
            compiled,
            static_cast<double>(start_cycle) * settings.outer_step_s,
            stepper);
    } else if (runtime_program.has_value()) {
        // Runtime events and controllers must not be advanced during
        // initialization. Use the restored physical state only to declare
        // the same fixed boundary rows that prepare_cycle() will update.
        for (const pts::model::BoundaryPort& port : compiled.boundary_ports) {
            stepper.set_node_state_boundary(
                port.node_index, state.nodes.at(port.node_index));
            if (port.flow_index.has_value()) {
                stepper.set_flow_mass_boundary(
                    *port.flow_index,
                    state.flows.at(*port.flow_index).mass_flow_kg_s);
            }
        }
    }
    stepper.prepare(state, settings.outer_step_s);
    if (async_output) {
        committed_frame_queue.emplace(
            output_queue_capacity_rows,
            state,
            stepper.equation_block_inputs().size(),
            realtime_paced
                ? pts::runtime::FrameOverflowPolicy::reject_newest
                : pts::runtime::FrameOverflowPolicy::block,
            [&](const pts::runtime::CommittedResultFrame& frame) {
                trajectory_async_writer->write(
                    make_trajectory_row(
                        frame.time_s,
                        frame.current_state,
                        frame.step_result,
                        frame.runtime_status,
                        frame.sample_fresh));
                if (frame.write_engineering) {
                    std::string engineering_row = make_engineering_row(
                        frame.time_s,
                        engineering_evaluator->evaluate(
                            frame.current_state,
                            frame.previous_state,
                            frame.interval_s,
                            frame.equation_block_inputs, frame.thermal_observations));
                    publish_live_engineering_row(engineering_row);
                    engineering_async_writer->write(
                        std::move(engineering_row));
                }
            },
            background_affinity_mask,
            stepper.committed_thermal_observations().size());
    }
    if (restored_stepper_state.has_value()) {
        stepper.restore_runtime_state(*restored_stepper_state);
    }
    if (runtime_program.has_value() &&
        restored_runtime_program_state.has_value()) {
        runtime_program->restore_runtime_state(
            *restored_runtime_program_state, state.committed_cycle);
    } else if (runtime_program.has_value() && !snapshot_input.empty()) {
        throw std::invalid_argument(
            "schema-v2 runtime program requires a runtime-program snapshot");
    }
    std::unique_ptr<pts::runtime::OperatorCommandInbox>
        operator_command_inbox;
    std::unique_ptr<pts::runtime::ExecutionControlInbox>
        execution_control_inbox;
    std::uint64_t accepted_operator_commands = 0U;
    std::uint64_t rejected_operator_commands = 0U;
    if (operator_control_catalog.has_value()) {
        std::error_code directory_error;
        std::filesystem::create_directories(
            operator_control_directory, directory_error);
        if (directory_error) {
            throw std::runtime_error(
                "cannot create operator control directory: " +
                directory_error.message());
        }
        const std::filesystem::path command_file =
            operator_control_directory / "commands.jsonl";
        operator_command_inbox =
            std::make_unique<
                pts::runtime::OperatorCommandInbox>(
                command_file, 256U, background_affinity_mask);
        operator_command_inbox->start();
        append_runtime_speed_control(
            *operator_control_catalog,
            speed_controller.state().requested);
        (*operator_control_catalog)["sample_period_s"] =
            settings.outer_step_s;
        (*operator_control_catalog)["session_id"] =
            std::to_string(
                std::chrono::system_clock::now()
                    .time_since_epoch()
                    .count());
        (*operator_control_catalog)["run_mode"] = run_mode;
        (*operator_control_catalog)["simulation_speed"] =
            simulation_speed;
        (*operator_control_catalog)["scheduled_events"] =
            scenario_document.has_value()
                ? make_scheduled_action_catalog(*scenario_document)
                : nlohmann::json::array();
        (*operator_control_catalog)["command_file"] =
            std::filesystem::absolute(command_file).string();
        write_json_report(
            operator_control_directory / "catalog.json",
            *operator_control_catalog,
            "operator-control catalog");
    }
    if (!execution_control_file.empty()) {
        execution_control_inbox =
            std::make_unique<pts::runtime::ExecutionControlInbox>(
                execution_control_file, background_affinity_mask);
        execution_control_inbox->start();
    }
    const bool collect_timing = !timing_report_output.empty();
    auto execution_started = std::chrono::steady_clock::now();
    ModelRunPerformanceRecorder performance_recorder(
        {
            .timing_report_output = timing_report_output,
            .model_id = compiled.model_id,
            .run_mode = run_mode,
            .output_write_mode = output_write_mode,
            .deadline_miss_policy = deadline_miss_policy,
            .live_result_connection_warning = live_result_connection_warning,
            .realtime_paced = realtime_paced,
            .deadline_enforced = !offline_ignore_deadline,
            .async_output = async_output,
            .linear_solver_profile = linear_solver_profile,
            .device_static_condensation = device_static_condensation,
            .live_result_requested = !live_result_endpoint.empty(),
            .start_cycle = start_cycle,
            .target_cycle = cycle_count,
            .output_queue_capacity_rows = output_queue_capacity_rows,
            .output_flush_every_rows = output_flush_every_rows,
            .trajectory_sample_every_cycles =
                trajectory_sample_every_cycles,
            .maximum_consecutive_deadline_overruns =
                maximum_consecutive_deadline_overruns,
            .maximum_realtime_lag_s = maximum_realtime_lag_s,
            .base_step_s = base_step_s,
            .configured_deadline_s = configured_deadline_s,
            .execution_started = execution_started,
            .scheduling = scheduling_report,
        },
        compiled,
        stepper,
        static_cast<std::size_t>(cycle_count - start_cycle));
    const auto outer_period = std::chrono::duration_cast<
        std::chrono::nanoseconds>(
        std::chrono::duration<double>(settings.outer_step_s));
    const auto outer_deadline = std::chrono::duration_cast<
        std::chrono::nanoseconds>(
        std::chrono::duration<double>(configured_deadline_s));
    const auto maximum_realtime_lag = std::chrono::duration_cast<
        std::chrono::nanoseconds>(
        std::chrono::duration<double>(maximum_realtime_lag_s));
    std::optional<pts::runtime::WallClockPacer> wall_clock_pacer;
    std::uint64_t solver_macro_step_count = 0U;
    std::uint64_t speed_retry_count = 0U;
    std::uint64_t execution_slot_count = 0U;
    std::uint64_t deadline_overrun_count = 0U;
    std::uint64_t deadline_status_count = 0U;
    std::uint64_t continued_deadline_overrun_count = 0U;
    std::uint64_t deadline_recovery_progress_count = 0U;
    std::uint32_t consecutive_deadline_overruns = 0U;
    std::uint32_t maximum_observed_consecutive_deadline_overruns = 0U;
    std::uint32_t consecutive_unrecovering_deadline_overruns = 0U;
    std::uint32_t
        maximum_observed_consecutive_unrecovering_deadline_overruns = 0U;
    std::uint64_t absolute_timeline_catchup_cycles = 0U;
    double previous_release_lag_us = 0.0;
    double current_release_lag_us = 0.0;
    double maximum_release_lag_us = 0.0;
    bool absolute_timeline_catchup_active = false;
    bool last_release_lag_improving = false;
    std::deque<std::uint64_t> recent_process_cpu_cycles;
    DeadlineOverrunAssessment last_deadline_overrun_assessment;
    std::uint64_t approximate_step_count = 0U;
    std::uint32_t consecutive_approximate_steps = 0U;
    std::uint32_t maximum_observed_consecutive_approximate_steps = 0U;
    std::uint64_t numerical_boundary_projection_count = 0U;
    std::deque<std::uint64_t> approximate_step_cycles;
    bool solver_warning_active = false;
    std::uint64_t last_solver_warning_cycle = 0U;
    std::string last_solver_warning_code;
    std::string last_solver_warning_detail;
    double last_solver_warning_scaled_residual = 0.0;
    double last_solver_warning_normalized_increment = 0.0;
    double last_solver_warning_residual_ratio = 0.0;
    std::uint64_t internal_presolve_attempts = 0U;
    std::uint64_t internal_presolve_iterations = 0U;
    std::uint64_t internal_presolve_fallbacks = 0U;
    std::uint64_t static_condensation_attempts = 0U;
    std::uint64_t static_condensation_solves = 0U;
    std::uint64_t static_condensation_fallbacks = 0U;
    ModelRunStatusContext status_report_context{
        .model_id = compiled.model_id,
        .run_mode = run_mode,
        .deadline_miss_policy = deadline_miss_policy,
        .realtime_nonlinear_policy = realtime_nonlinear_policy,
        .guarded_approximation_enabled = guarded_approximation_requested,
        .guarded_approximation_soft_deadline_s =
            settings.nonlinear_soft_deadline_s,
        .maximum_consecutive_deadline_overruns =
            maximum_consecutive_deadline_overruns,
        .maximum_realtime_lag_s = maximum_realtime_lag_s,
        .maximum_consecutive_approximate_steps =
            maximum_consecutive_approximate_steps,
        .maximum_approximate_steps_per_second =
            maximum_approximate_steps_per_second,
        .start_cycle = start_cycle,
        .target_cycle = cycle_count,
        .base_step_s = base_step_s,
        .execution_started = execution_started,
        .trajectory_output = trajectory_output,
        .engineering_output = engineering_output,
        .timing_report_output = timing_report_output,
    };
    const auto emit_run_status =
        [&](const pts::runtime::RunStatusCode status,
            const bool sample_fresh,
            const std::uint64_t attempted_cycle,
            const std::string_view reason,
            const std::string_view detail,
            const std::filesystem::path& diagnostic_package,
            const pts::solver::NetworkStepResult* failure = nullptr) {
            const nlohmann::json report = make_model_run_status_report(
                status_report_context,
                {
                    .speed = speed_controller.state(),
                    .speed_retry_count = speed_retry_count,
                    .solver_macro_step_count = solver_macro_step_count,
                    .approximate_step_count = approximate_step_count,
                    .consecutive_approximate_steps =
                        consecutive_approximate_steps,
                    .maximum_observed_consecutive_approximate_steps =
                        maximum_observed_consecutive_approximate_steps,
                    .numerical_boundary_projection_count =
                        numerical_boundary_projection_count,
                    .solver_warning_active = solver_warning_active,
                    .last_solver_warning_cycle = last_solver_warning_cycle,
                    .last_solver_warning_code = last_solver_warning_code,
                    .last_solver_warning_detail = last_solver_warning_detail,
                    .last_solver_warning_scaled_residual =
                        last_solver_warning_scaled_residual,
                    .last_solver_warning_normalized_increment =
                        last_solver_warning_normalized_increment,
                    .last_solver_warning_residual_ratio =
                        last_solver_warning_residual_ratio,
                    .deadline_overrun_count = deadline_overrun_count,
                    .continued_deadline_overrun_count =
                        continued_deadline_overrun_count,
                    .deadline_recovery_progress_count =
                        deadline_recovery_progress_count,
                    .maximum_observed_consecutive_deadline_overruns =
                        maximum_observed_consecutive_deadline_overruns,
                    .maximum_observed_consecutive_unrecovering_deadline_overruns =
                        maximum_observed_consecutive_unrecovering_deadline_overruns,
                    .consecutive_unrecovering_deadline_overruns =
                        consecutive_unrecovering_deadline_overruns,
                    .absolute_timeline_catchup_cycles =
                        absolute_timeline_catchup_cycles,
                    .current_release_lag_us = current_release_lag_us,
                    .maximum_release_lag_us = maximum_release_lag_us,
                    .deadline_overrun_attribution =
                        to_string(last_deadline_overrun_assessment.attribution),
                    .deadline_baseline_median_process_cpu_cycles =
                        last_deadline_overrun_assessment
                            .baseline_median_process_cpu_cycles,
                    .deadline_baseline_p99_process_cpu_cycles =
                        last_deadline_overrun_assessment
                            .baseline_p99_process_cpu_cycles,
                    .deadline_process_cpu_cycle_ratio_to_median =
                        last_deadline_overrun_assessment
                            .process_cpu_cycle_ratio_to_median,
                    .status = status,
                    .sample_fresh = sample_fresh,
                    .committed_cycle = state.committed_cycle,
                    .attempted_cycle = attempted_cycle,
                    .reason = reason,
                    .detail = detail,
                    .solver_failure_kind = failure ? failure->failure_kind : pts::solver::NetworkFailureKind::none,
                    .last_trial_rejection_kind = failure ? failure->last_trial_rejection_kind : pts::solver::NonlinearTrialRejectionKind::none,
                    .diagnostic_package = diagnostic_package,
                });
            status_publisher.publish(report.dump(2) + '\n');
            return report;
        };
    const auto emit_timing_report =
        [&](const bool completed,
            const std::string_view failure_reason) {
            if (!collect_timing) {
                return;
            }
            // Include all result work in the runtime wall-clock view before
            // the reporting layer takes its read-only statistics snapshot.
            finish_output();
            performance_recorder.write_report({
                .completed = completed,
                .failure_reason = failure_reason,
                .committed_cycle = state.committed_cycle,
                .speed = speed_controller.state(),
                .speed_retry_count = speed_retry_count,
                .solver_macro_step_count = solver_macro_step_count,
                .execution_slot_count = execution_slot_count,
                .deadline_overrun_count = deadline_overrun_count,
                .deadline_status_count = deadline_status_count,
                .continued_deadline_overrun_count =
                    continued_deadline_overrun_count,
                .deadline_recovery_progress_count =
                    deadline_recovery_progress_count,
                .maximum_observed_consecutive_deadline_overruns =
                    maximum_observed_consecutive_deadline_overruns,
                .maximum_observed_consecutive_unrecovering_deadline_overruns =
                    maximum_observed_consecutive_unrecovering_deadline_overruns,
                .absolute_timeline_catchup_cycles =
                    absolute_timeline_catchup_cycles,
                .deadline_overrun_attribution =
                    to_string(last_deadline_overrun_assessment.attribution),
                .deadline_baseline_median_process_cpu_cycles =
                    last_deadline_overrun_assessment
                        .baseline_median_process_cpu_cycles,
                .deadline_baseline_p99_process_cpu_cycles =
                    last_deadline_overrun_assessment
                        .baseline_p99_process_cpu_cycles,
                .deadline_process_cpu_cycle_ratio_to_median =
                    last_deadline_overrun_assessment
                        .process_cpu_cycle_ratio_to_median,
                .maximum_release_lag_us = maximum_release_lag_us,
                .trajectory_output = trajectory_async_writer.has_value()
                    ? trajectory_async_writer->statistics()
                    : pts::runtime::AsyncTextWriterStatistics{},
                .engineering_output = engineering_async_writer.has_value()
                    ? engineering_async_writer->statistics()
                    : pts::runtime::AsyncTextWriterStatistics{},
                .committed_frames = committed_frame_queue.has_value()
                    ? committed_frame_queue->statistics()
                    : pts::runtime::CommittedFrameQueueStatistics{},
                .live_result = live_result_publisher.has_value()
                    ? live_result_publisher->statistics()
                    : pts::runtime::
                          LatestEngineeringFramePublisherStatistics{},
                .runtime_status = status_publisher.statistics(),
            });
        };
    pts::core::ModelState previous_for_engineering = state;
    const auto initial_publication_started = collect_timing
        ? std::chrono::steady_clock::now()
        : std::chrono::steady_clock::time_point{};
    static_cast<void>(write_result_sample(
        static_cast<double>(start_cycle) * settings.outer_step_s,
        state,
        state,
        stepper.equation_block_inputs(),
        stepper.committed_thermal_observations(),
        base_step_s,
        pts::solver::NetworkStepResult{},
        pts::runtime::RunStatusCode::running,
        true,
        engineering_evaluator.has_value(),
        true));
    if (collect_timing) {
        performance_recorder.record_committed_frame_publication(
            std::chrono::duration<double, std::micro>(
                std::chrono::steady_clock::now() -
                initial_publication_started).count());
    }
    emit_run_status(
        pts::runtime::RunStatusCode::running,
        true,
        start_cycle,
        {},
        {},
        {});
    double maximum_cycle_us = 0.0;
    std::uint32_t maximum_newton = 0;
    pts::runtime::SimulationRuntime simulation_runtime(
        compiled,
        state,
        stepper,
        base_step_s,
        boundary_program.has_value() ? &*boundary_program : nullptr,
        runtime_program.has_value() ? &*runtime_program : nullptr);
    auto outer_cycle_checkpoint = simulation_runtime.checkpoint();
    const auto emit_failure_artifacts =
        [&](const pts::runtime::RunStatusCode stop_status,
            const std::uint64_t attempted_cycle,
            const std::string_view reason,
            const std::string_view detail,
            const pts::solver::NetworkStepResult& result,
            const double outer_wall_us,
            const double coordination_thread_cpu_time_us,
            const std::uint64_t process_cpu_cycle_delta,
            const double release_lateness,
            const double publication_lateness) {
            const nlohmann::json status = emit_run_status(
                stop_status,
                false,
                attempted_cycle,
                reason,
                detail,
                diagnostic_package_directory,
                &result);
            const auto failure_stepper_state = stepper.runtime_state();
            const auto failure_runtime_program_state =
                runtime_program.has_value()
                ? std::optional{runtime_program->runtime_state()}
                : std::nullopt;
            write_model_run_failure_package({
                .directory = diagnostic_package_directory,
                .compiled = compiled,
                .committed_state = state,
                .stepper_state = failure_stepper_state,
                .runtime_program_state = failure_runtime_program_state,
                .solver_document = solver_document,
                .scenario_document = scenario_document.has_value()
                    ? &*scenario_document
                    : nullptr,
                .snapshot_binding = snapshot_binding,
                .result = result,
                .scheduling_report = scheduling_report,
                .status_report = status,
                .stop_status = stop_status,
                .attempted_cycle = attempted_cycle,
                .outer_step_s = settings.outer_step_s,
                .reason = reason,
                .detail = detail,
                .outer_wall_time_us = outer_wall_us,
                .coordination_thread_cpu_time_us =
                    coordination_thread_cpu_time_us,
                .process_cpu_cycle_delta = process_cpu_cycle_delta,
                .release_lateness_us = release_lateness,
                .publication_lateness_us = publication_lateness,
                .deadline_miss_policy = deadline_miss_policy,
                .maximum_consecutive_deadline_overruns =
                    maximum_consecutive_deadline_overruns,
                .maximum_realtime_lag_s = maximum_realtime_lag_s,
                .maximum_release_lag_us = maximum_release_lag_us,
                .absolute_timeline_catchup_cycles =
                    absolute_timeline_catchup_cycles,
                .deadline_overrun_attribution =
                    to_string(last_deadline_overrun_assessment.attribution),
                .deadline_baseline_median_process_cpu_cycles =
                    last_deadline_overrun_assessment
                        .baseline_median_process_cpu_cycles,
                .deadline_baseline_p99_process_cpu_cycles =
                    last_deadline_overrun_assessment
                        .baseline_p99_process_cpu_cycles,
                .deadline_process_cpu_cycle_ratio_to_median =
                    last_deadline_overrun_assessment
                        .process_cpu_cycle_ratio_to_median,
                .deadline_overrun_count = deadline_overrun_count,
                .continued_deadline_overrun_count =
                    continued_deadline_overrun_count,
                .deadline_recovery_progress_count =
                    deadline_recovery_progress_count,
                .consecutive_deadline_overruns =
                    consecutive_deadline_overruns,
                .consecutive_unrecovering_deadline_overruns =
                    consecutive_unrecovering_deadline_overruns,
                .maximum_observed_consecutive_unrecovering_deadline_overruns =
                    maximum_observed_consecutive_unrecovering_deadline_overruns,
                .release_lag_improving = last_release_lag_improving,
            });
            status_publisher.close();
        };
    const auto restore_outer_cycle_checkpoint = [&]() {
        simulation_runtime.restore(outer_cycle_checkpoint);
    };
    execution_started = std::chrono::steady_clock::now();
    status_report_context.execution_started = execution_started;
    performance_recorder.set_execution_started(execution_started);
    if (realtime_paced) {
        wall_clock_pacer.emplace(outer_period, outer_deadline);
    }
    const auto interval_increment =
        [](const std::uint32_t active_multiplier,
            const std::uint64_t remaining_cycles) {
            constexpr std::array<std::uint32_t, 5U> increments{
                20U, 10U, 5U, 2U, 1U};
            for (const std::uint32_t increment : increments) {
                if (increment <= active_multiplier &&
                    increment <= remaining_cycles) {
                    return increment;
                }
            }
            return 1U;
        };
    bool result_recording_overflow_active = false;
    while (state.committed_cycle < cycle_count) {
        std::optional<std::chrono::steady_clock::time_point> pause_started;
        while (execution_control_inbox != nullptr &&
               execution_control_inbox->paused()) {
            if (!pause_started.has_value()) {
                pause_started = std::chrono::steady_clock::now();
                emit_run_status(
                    pts::runtime::RunStatusCode::running,
                    true,
                    state.committed_cycle,
                    "OPERATOR_PAUSED",
                    "simulation is paused at a committed outer-cycle boundary",
                    {});
            }
            std::this_thread::sleep_for(std::chrono::milliseconds(20));
        }
        if (pause_started.has_value()) {
            const auto resumed = std::chrono::steady_clock::now();
            execution_started += resumed - *pause_started;
            status_report_context.execution_started = execution_started;
            performance_recorder.set_execution_started(execution_started);
            if (wall_clock_pacer.has_value()) {
                wall_clock_pacer->rebase(execution_slot_count);
            }
            emit_run_status(
                pts::runtime::RunStatusCode::running,
                true,
                state.committed_cycle,
                "OPERATOR_RESUMED",
                "simulation resumed with a rebased wall-clock schedule",
                {});
        }
        const auto command_dispatch_started = collect_timing
            ? std::chrono::steady_clock::now()
            : std::chrono::steady_clock::time_point{};
        const auto requested_speed_before_commands =
            speed_controller.state().requested;
        const auto active_speed_before_commands =
            speed_controller.state().active;
        if (operator_command_inbox != nullptr) {
            for (const auto& command :
                 operator_command_inbox->drain()) {
                try {
                    if (command.input_id ==
                        dynamic_simulation_speed_input_id) {
                        speed_controller.set_requested(
                            pts::runtime::
                                simulation_speed_mode_from_multiplier(
                                    command.value));
                        ++accepted_operator_commands;
                        continue;
                    }
                    if (runtime_program->stage_input(
                            command.input_id,
                            command.value,
                            command.sequence)) {
                        ++accepted_operator_commands;
                    } else {
                        ++rejected_operator_commands;
                    }
                } catch (const std::exception&) {
                    ++rejected_operator_commands;
                }
            }
        }
        if (speed_controller.state().requested !=
                requested_speed_before_commands ||
            speed_controller.state().active !=
                active_speed_before_commands) {
            const bool target_is_active =
                speed_controller.state().requested ==
                speed_controller.state().active;
            std::ostringstream detail;
            detail << "requested="
                   << pts::runtime::to_string(
                          speed_controller.state().requested)
                   << ", active="
                   << pts::runtime::to_string(
                          speed_controller.state().active);
            emit_run_status(
                pts::runtime::RunStatusCode::running,
                true,
                state.committed_cycle,
                target_is_active
                    ? "SIMULATION_SPEED_REQUEST_APPLIED"
                    : "SIMULATION_SPEED_RAMPING",
                detail.str(),
                {});
        }
        const double command_dispatch_us = collect_timing
            ? std::chrono::duration<double, std::micro>(
                  std::chrono::steady_clock::now() -
                  command_dispatch_started).count()
            : 0.0;
        const std::uint64_t cycle = state.committed_cycle;
        std::uint32_t cycle_increment = interval_increment(
            pts::runtime::speed_multiplier(
                speed_controller.state().active),
            cycle_count - cycle);
        std::uint64_t end_cycle = cycle + cycle_increment;
        if (runtime_program.has_value()) {
            const auto next_event =
                runtime_program->next_scheduled_event_cycle();
            if (next_event.has_value() &&
                *next_event > cycle &&
                *next_event < end_cycle) {
                end_cycle = *next_event;
                cycle_increment = static_cast<std::uint32_t>(
                    end_cycle - cycle);
            }
        }
        auto attempt_settings = settings;
        attempt_settings.outer_step_s =
            base_step_s * static_cast<double>(cycle_increment);
        attempt_settings.committed_cycle_increment = cycle_increment;
        const bool guarded_approximation_active =
            guarded_approximation_requested &&
            realtime_paced &&
            speed_controller.state().active ==
                pts::runtime::SimulationSpeedMode::realtime;
        if (!guarded_approximation_active) {
            attempt_settings.realtime_nonlinear_policy =
                pts::solver::RealtimeNonlinearPolicy::strict;
        } else {
            constexpr std::uint64_t base_cycles_per_second = 50U;
            while (!approximate_step_cycles.empty() &&
                   approximate_step_cycles.front() +
                           base_cycles_per_second <=
                       end_cycle) {
                approximate_step_cycles.pop_front();
            }
            attempt_settings.guarded_approximation_budget_available =
                consecutive_approximate_steps <
                    maximum_consecutive_approximate_steps &&
                approximate_step_cycles.size() <
                    maximum_approximate_steps_per_second;
        }
        const bool realtime_floor_with_deadline_recovery =
            continue_converged_deadline_overruns &&
            realtime_paced &&
            speed_controller.state().active ==
                pts::runtime::SimulationSpeedMode::realtime;
        if (realtime_floor_with_deadline_recovery) {
            // A converged and physically valid cycle may be committed after
            // its solver deadline so the outer absolute clock can apply the
            // configured consecutive-overrun policy. This adds no second
            // wall-clock threshold: nonconverged cycles exhaust the existing
            // bounded Newton, linear-solve, line-search, and substep attempts.
            attempt_settings.allow_converged_deadline_overrun = true;
        }
        const auto outer_checkpoint_started = collect_timing
            ? std::chrono::steady_clock::now()
            : std::chrono::steady_clock::time_point{};
        outer_cycle_checkpoint = simulation_runtime.checkpoint();
        if (engineering_evaluator.has_value()) {
            previous_for_engineering = state;
        }
        const double outer_checkpoint_us = collect_timing
            ? std::chrono::duration<double, std::micro>(
                  std::chrono::steady_clock::now() -
                  outer_checkpoint_started).count()
            : 0.0;
        std::optional<pts::runtime::WallClockCycleSchedule>
            wall_clock_schedule;
        double release_lateness = 0.0;
        double publication_lateness = 0.0;
        double pacing_wait_us = 0.0;
        bool release_deadline_missed = false;
        bool absolute_timeline_recovered_this_cycle = false;
        if (wall_clock_pacer.has_value()) {
            wall_clock_schedule = wall_clock_pacer->schedule(
                execution_slot_count);
            const auto wait_started =
                std::chrono::steady_clock::now();
            wall_clock_pacer->wait_for_release(*wall_clock_schedule);
            const auto released = std::chrono::steady_clock::now();
            pacing_wait_us +=
                std::chrono::duration<double, std::micro>(
                    released - wait_started).count();
            release_lateness = std::max(
                0.0,
                std::chrono::duration<double, std::micro>(
                    released - wall_clock_schedule->release).count());
            previous_release_lag_us = current_release_lag_us;
            current_release_lag_us = release_lateness;
            maximum_release_lag_us = std::max(
                maximum_release_lag_us, current_release_lag_us);
            const auto release_lag = std::max(
                std::chrono::steady_clock::duration::zero(),
                released - wall_clock_schedule->release);
            release_deadline_missed =
                realtime_floor_with_deadline_recovery
                ? release_lag > maximum_realtime_lag
                : released > wall_clock_schedule->deadline;
            if (absolute_timeline_catchup_active) {
                const auto recovery_tolerance = outer_period / 10;
                if (release_lag <= recovery_tolerance) {
                    absolute_timeline_catchup_active = false;
                    absolute_timeline_recovered_this_cycle = true;
                } else {
                    ++absolute_timeline_catchup_cycles;
                }
            }
        }
        std::uint64_t cpu_started = 0U;
        std::uint64_t process_cpu_cycles_started = 0U;
        const auto wall_started = std::chrono::steady_clock::now();
        const bool collect_process_cpu_cycles = collect_timing || realtime_paced;
        if (collect_timing) {
            cpu_started =
                pts::runtime::current_thread_cpu_time_100ns();
        }
        if (collect_process_cpu_cycles) {
            process_cpu_cycles_started =
                pts::runtime::current_process_cpu_cycle_time();
        }
        pts::solver::NetworkStepResult result;
        pts::runtime::RuntimeIntervalTiming runtime_interval_timing;
        std::string runtime_exception_detail;
        if (release_deadline_missed) {
            result.report.status =
                pts::runtime::StepStatus::deadline_miss;
            result.report.reason =
                realtime_floor_with_deadline_recovery
                ? "CUMULATIVE_REALTIME_LAG_LIMIT_EXCEEDED"
                : "CYCLE_RELEASE_DEADLINE_MISSED";
            result.report.cycle = state.committed_cycle;
        } else {
            auto interval_attempt = simulation_runtime.advance_interval(
                cycle,
                end_cycle,
                attempt_settings,
                collect_timing);
            result = std::move(interval_attempt.result);
            runtime_interval_timing = interval_attempt.timing;
            runtime_exception_detail =
                std::move(interval_attempt.exception_detail);
        }
        const auto wall_finished = std::chrono::steady_clock::now();
        const std::uint64_t cpu_finished = collect_timing
            ? pts::runtime::current_thread_cpu_time_100ns()
            : cpu_started;
        const std::uint64_t process_cpu_cycles_finished =
            collect_process_cpu_cycles
            ? pts::runtime::current_process_cpu_cycle_time()
            : process_cpu_cycles_started;
        const double coordination_thread_cpu_time_us =
            static_cast<double>(cpu_finished - cpu_started) * 0.1;
        const std::uint64_t process_cpu_cycle_delta =
            process_cpu_cycles_finished - process_cpu_cycles_started;
        ++execution_slot_count;
        result.report.elapsed =
            result.report.elapsed == std::chrono::nanoseconds::zero()
            ? std::chrono::duration_cast<std::chrono::nanoseconds>(
                  wall_finished - wall_started)
            : result.report.elapsed;
        const double wall_us =
            std::chrono::duration<double, std::micro>(
                wall_finished - wall_started).count();
        bool outer_deadline_missed = realtime_paced
            ? wall_finished > wall_clock_schedule->deadline
            : wall_us > configured_deadline_s * 1.0e6;
        outer_deadline_missed =
            outer_deadline_missed && !offline_ignore_deadline;
        if (outer_deadline_missed) {
            ++deadline_overrun_count;
            const bool numerically_converged =
                result.report.status == pts::runtime::StepStatus::committed ||
                (result.newton_iterations > 0U &&
                 result.report.residual_norms.scaled_infinity <=
                     attempt_settings.residual_tolerance &&
                 result.accepted_normalized_increment <=
                     attempt_settings.increment_tolerance);
            const std::vector<std::uint64_t> process_cpu_baseline(
                recent_process_cpu_cycles.begin(),
                recent_process_cpu_cycles.end());
            last_deadline_overrun_assessment = assess_deadline_overrun(
                process_cpu_baseline,
                process_cpu_cycle_delta,
                numerically_converged || release_deadline_missed);
            if (release_deadline_missed) {
                last_deadline_overrun_assessment.attribution =
                    DeadlineOverrunAttribution::windows_scheduling_or_wait;
            }
        }
        if (process_cpu_cycle_delta > 0U) {
            recent_process_cpu_cycles.push_back(process_cpu_cycle_delta);
            if (recent_process_cpu_cycles.size() > 512U) {
                recent_process_cpu_cycles.pop_front();
            }
        }
        bool continue_after_deadline_overrun = false;
        last_release_lag_improving = false;
        if (outer_deadline_missed &&
            result.report.status ==
                pts::runtime::StepStatus::committed &&
            realtime_floor_with_deadline_recovery) {
            ++consecutive_deadline_overruns;
            maximum_observed_consecutive_deadline_overruns =
                std::max(
                    maximum_observed_consecutive_deadline_overruns,
                    consecutive_deadline_overruns);
            const DeadlineRecoveryAssessment recovery =
                assess_deadline_recovery(
                    last_deadline_overrun_assessment.attribution,
                    absolute_timeline_catchup_active,
                    previous_release_lag_us,
                    current_release_lag_us,
                    std::chrono::duration<double, std::micro>(
                        outer_period / 10).count(),
                    consecutive_unrecovering_deadline_overruns,
                    maximum_consecutive_deadline_overruns);
            last_release_lag_improving =
                recovery.release_lag_improving;
            consecutive_unrecovering_deadline_overruns =
                recovery.consecutive_unrecovering_overruns;
            maximum_observed_consecutive_unrecovering_deadline_overruns =
                std::max(
                    maximum_observed_consecutive_unrecovering_deadline_overruns,
                    consecutive_unrecovering_deadline_overruns);
            continue_after_deadline_overrun = recovery.continue_run;
            if (last_release_lag_improving) {
                ++deadline_recovery_progress_count;
            }
            if (continue_after_deadline_overrun) {
                ++continued_deadline_overrun_count;
            }
        } else if (!outer_deadline_missed) {
            consecutive_deadline_overruns = 0U;
            consecutive_unrecovering_deadline_overruns = 0U;
        }
        if (result.report.status ==
            pts::runtime::StepStatus::deadline_miss) {
            ++deadline_status_count;
        }
        internal_presolve_attempts +=
            result.internal_block_solve_attempts;
        internal_presolve_iterations +=
            result.internal_block_solve_iterations;
        internal_presolve_fallbacks +=
            result.internal_block_solve_fallbacks;
        static_condensation_attempts +=
            result.static_condensation_attempts;
        static_condensation_solves +=
            result.static_condensation_solves;
        static_condensation_fallbacks +=
            result.static_condensation_fallbacks;
        if (collect_timing || linear_solver_profile) {
            performance_recorder.record_solver_attempt(
                end_cycle,
                result,
                {
                    .outer_started_steady_ns =
                        std::chrono::duration_cast<std::chrono::nanoseconds>(
                            wall_started.time_since_epoch()).count(),
                    .outer_wall_time_us = wall_us,
                    .operator_command_dispatch_time_us = command_dispatch_us,
                    .outer_checkpoint_time_us = outer_checkpoint_us,
                    .runtime_checkpoint_time_us =
                        std::chrono::duration<double, std::micro>(
                            runtime_interval_timing.checkpoint).count(),
                    .control_prepare_time_us =
                        std::chrono::duration<double, std::micro>(
                            runtime_interval_timing.control_prepare).count(),
                    .solver_step_phase_time_us =
                        std::chrono::duration<double, std::micro>(
                            runtime_interval_timing.solver_step).count(),
                    .rollback_time_us =
                        std::chrono::duration<double, std::micro>(
                            runtime_interval_timing.rollback).count(),
                    .thread_cpu_time_us = coordination_thread_cpu_time_us,
                    .process_cpu_cycle_delta = process_cpu_cycle_delta,
                    .release_lateness_us = release_lateness,
                });
        }
        if (result.report.status !=
                pts::runtime::StepStatus::committed ||
            (outer_deadline_missed &&
             !continue_after_deadline_overrun)) {
            const auto rejected_speed =
                speed_controller.state().active;
            const bool retry_at_lower_speed =
                runtime_exception_detail.empty() &&
                speed_controller.reject_step();
            if (retry_at_lower_speed) {
                restore_outer_cycle_checkpoint();
                if (wall_clock_pacer.has_value()) {
                    wall_clock_pacer->rebase(execution_slot_count);
                }
                ++speed_retry_count;
                if (collect_timing) {
                    performance_recorder.record_publication_timing(
                        0.0,
                        pacing_wait_us);
                }
                std::ostringstream detail;
                detail << "retrying rejected "
                       << pts::runtime::to_string(rejected_speed)
                       << " macro step at "
                       << pts::runtime::to_string(
                              speed_controller.state().active);
                emit_run_status(
                    pts::runtime::RunStatusCode::running,
                    true,
                    end_cycle,
                    "SIMULATION_SPEED_FALLBACK_RETRY",
                    detail.str(),
                    {});
                continue;
            }
            const bool deadline_failure =
                outer_deadline_missed ||
                result.report.status ==
                    pts::runtime::StepStatus::deadline_miss;
            const auto stop_status = deadline_failure
                ? pts::runtime::RunStatusCode::stopped_deadline
                : pts::runtime::RunStatusCode::
                      stopped_solver_failure;
            std::string detail = runtime_exception_detail;
            if (detail.empty()) {
                detail = stepper.last_failure_detail();
            }
            if (outer_deadline_missed) {
                std::ostringstream attribution;
                attribution << "deadline attribution="
                            << to_string(
                                   last_deadline_overrun_assessment.attribution)
                            << ", process_cpu_cycles="
                            << process_cpu_cycle_delta
                            << ", baseline_median_process_cpu_cycles="
                            << last_deadline_overrun_assessment
                                   .baseline_median_process_cpu_cycles
                            << ", baseline_p99_process_cpu_cycles="
                            << last_deadline_overrun_assessment
                                   .baseline_p99_process_cpu_cycles
                            << ", cpu_cycle_ratio_to_median="
                            << last_deadline_overrun_assessment
                                   .process_cpu_cycle_ratio_to_median;
                attribution << ", release_lag_improving="
                            << std::boolalpha
                            << last_release_lag_improving
                            << ", consecutive_unrecovering="
                            << consecutive_unrecovering_deadline_overruns;
                if (!detail.empty()) {
                    detail += "; ";
                }
                detail += attribution.str();
            }
            std::string failure_reason(result.report.reason);
            if (outer_deadline_missed &&
                result.report.status ==
                    pts::runtime::StepStatus::committed) {
                failure_reason =
                    continue_converged_deadline_overruns &&
                        consecutive_unrecovering_deadline_overruns >
                            maximum_consecutive_deadline_overruns
                    ? "CONSECUTIVE_DEADLINE_OVERRUN_LIMIT_EXCEEDED"
                    : realtime_paced
                        ? "ABSOLUTE_CYCLE_DEADLINE_EXCEEDED"
                        : "OUTER_CYCLE_COMPUTE_DEADLINE_EXCEEDED";
            }
            restore_outer_cycle_checkpoint();
            const auto failure_publication_started = collect_timing
                ? std::chrono::steady_clock::now()
                : std::chrono::steady_clock::time_point{};
            static_cast<void>(write_result_sample(
                static_cast<double>(state.committed_cycle) *
                    settings.outer_step_s,
                state,
                state,
                stepper.equation_block_inputs(),
                stepper.committed_thermal_observations(),
                settings.outer_step_s,
                result,
                stop_status,
                false,
                false,
                true));
            if (collect_timing) {
                performance_recorder.record_committed_frame_publication(
                    std::chrono::duration<double, std::micro>(
                        std::chrono::steady_clock::now() -
                        failure_publication_started).count());
                performance_recorder.record_publication_timing(
                    publication_lateness,
                    pacing_wait_us);
            }
            finish_output();
            emit_failure_artifacts(
                stop_status,
                end_cycle,
                failure_reason,
                detail,
                result,
                wall_us,
                coordination_thread_cpu_time_us,
                process_cpu_cycle_delta,
                release_lateness,
                publication_lateness);
            emit_timing_report(false, failure_reason);
            throw std::runtime_error(
                "runtime stopped at cycle " +
                std::to_string(cycle) + ": " +
                std::string(pts::runtime::to_string(stop_status)) +
                " " + failure_reason +
                (detail.empty() ? std::string{} : ": " + detail));
        }
        ++solver_macro_step_count;
        numerical_boundary_projection_count +=
            result.numerical_boundary_projection_count;
        bool publish_solver_status = continue_after_deadline_overrun;
        std::string solver_status_reason = continue_after_deadline_overrun
            ? "DEADLINE_OVERRUN_CONTINUED"
            : std::string{};
        std::string solver_status_detail;
        if (continue_after_deadline_overrun) {
            absolute_timeline_catchup_active = true;
            std::ostringstream warning;
            warning << std::setprecision(10)
                    << "converged and physically valid cycle committed after "
                    << "the wall-clock deadline: cycle_wall_us="
                    << wall_us << ", process_cpu_cycles="
                    << process_cpu_cycle_delta << ", attribution="
                    << to_string(last_deadline_overrun_assessment.attribution)
                    << ", baseline_median_process_cpu_cycles="
                    << last_deadline_overrun_assessment
                           .baseline_median_process_cpu_cycles
                    << ", baseline_p99_process_cpu_cycles="
                    << last_deadline_overrun_assessment
                           .baseline_p99_process_cpu_cycles
                    << ", consecutive="
                    << consecutive_deadline_overruns << ", limit="
                    << maximum_consecutive_deadline_overruns
                    << ", release_lag_improving="
                    << std::boolalpha << last_release_lag_improving
                    << ", consecutive_unrecovering="
                    << consecutive_unrecovering_deadline_overruns
                    << ", release_lag_us=" << current_release_lag_us
                    << ", maximum_lag_us="
                    << maximum_realtime_lag_s * 1.0e6
                    << "; the next cycle remains on the original absolute "
                    << "timeline and runs immediately when behind";
            solver_status_detail = warning.str();
        }
        if (result.approximate_committed) {
            ++approximate_step_count;
            ++consecutive_approximate_steps;
            maximum_observed_consecutive_approximate_steps =
                std::max(
                    maximum_observed_consecutive_approximate_steps,
                    consecutive_approximate_steps);
            approximate_step_cycles.push_back(
                state.committed_cycle);
            solver_warning_active = true;
            last_solver_warning_cycle = state.committed_cycle;
            last_solver_warning_code =
                std::string(result.report.reason);
            last_solver_warning_scaled_residual =
                result.report.residual_norms.scaled_infinity;
            last_solver_warning_normalized_increment =
                result.accepted_normalized_increment;
            last_solver_warning_residual_ratio =
                result.residual_ratio_before_approximate_commit;
            std::ostringstream warning;
            warning << std::setprecision(10)
                    << "guarded approximate state committed: "
                    << "scaled_residual_inf="
                    << last_solver_warning_scaled_residual
                    << ", normalized_increment="
                    << last_solver_warning_normalized_increment
                    << ", residual_ratio="
                    << last_solver_warning_residual_ratio
                    << ", consecutive="
                    << consecutive_approximate_steps;
            last_solver_warning_detail = warning.str();
            publish_solver_status = true;
            solver_status_reason = last_solver_warning_code;
            solver_status_detail = last_solver_warning_detail;
        } else if (
            result.numerical_boundary_projection_count > 0U) {
            consecutive_approximate_steps = 0U;
            solver_warning_active = true;
            last_solver_warning_cycle = state.committed_cycle;
            last_solver_warning_code =
                "NUMERICAL_BOUNDARY_ADJUSTMENT";
            last_solver_warning_scaled_residual =
                result.report.residual_norms.scaled_infinity;
            last_solver_warning_normalized_increment =
                result.accepted_normalized_increment;
            last_solver_warning_residual_ratio = 0.0;
            last_solver_warning_detail =
                std::to_string(
                    result.numerical_boundary_projection_count) +
                " near-boundary trial values were projected to "
                "declared limits and revalidated";
            publish_solver_status = true;
            solver_status_reason = last_solver_warning_code;
            solver_status_detail = last_solver_warning_detail;
        } else {
            const bool recovered_from_warning =
                solver_warning_active;
            consecutive_approximate_steps = 0U;
            solver_warning_active = false;
            if (recovered_from_warning) {
                publish_solver_status = true;
                solver_status_reason =
                    "GUARDED_APPROXIMATION_RECOVERED";
            }
        }
        const std::uint32_t accepted_substeps =
            std::max(1U, result.substeps);
        const std::uint32_t preferred_substeps =
            settings.allowed_substeps[0U];
        const bool strained_step =
            result.substeps > preferred_substeps ||
            result.newton_iterations >
                4U * accepted_substeps ||
            result.line_search_trials >
                2U * std::max(1U, result.newton_iterations);
        const auto active_speed_before_acceptance =
            speed_controller.state().active;
        if (strained_step) {
            speed_controller.accept_strained_step();
        } else {
            const bool operator_ramp =
                speed_controller.state().operator_ramp_active;
            const bool strict_recovery_eligible =
                result.substeps == preferred_substeps &&
                result.newton_iterations <=
                    2U * accepted_substeps &&
                result.line_search_trials <=
                    result.newton_iterations + accepted_substeps;
            const bool operator_ramp_eligible =
                result.substeps == preferred_substeps &&
                result.newton_iterations <=
                    4U * accepted_substeps &&
                result.line_search_trials <=
                    2U * std::max(1U, result.newton_iterations);
            speed_controller.accept_stable_step(
                operator_ramp
                    ? operator_ramp_eligible
                    : strict_recovery_eligible);
        }
        if (!publish_solver_status &&
            speed_controller.state().active !=
                active_speed_before_acceptance) {
            publish_solver_status = true;
            solver_status_reason =
                pts::runtime::speed_multiplier(
                    speed_controller.state().active) <
                        pts::runtime::speed_multiplier(
                            active_speed_before_acceptance)
                    ? "SIMULATION_SPEED_FALLBACK_AFTER_STRAINED_STEP"
                    : speed_controller.state().active ==
                              speed_controller.state().requested
                        ? "SIMULATION_SPEED_TARGET_REACHED"
                        : "SIMULATION_SPEED_LEVEL_RECOVERED";
        }
        if (!publish_solver_status &&
            absolute_timeline_recovered_this_cycle) {
            publish_solver_status = true;
            solver_status_reason = "REALTIME_ABSOLUTE_TIMELINE_RECOVERED";
            std::ostringstream recovery;
            recovery << std::setprecision(10)
                     << "the fixed absolute real-time timeline was recovered "
                     << "without skipping a physical cycle: release_lag_us="
                     << current_release_lag_us
                     << ", maximum_observed_release_lag_us="
                     << maximum_release_lag_us;
            solver_status_detail = recovery.str();
        }
        if (wall_clock_pacer.has_value()) {
            const auto wait_started =
                std::chrono::steady_clock::now();
            wall_clock_pacer->wait_for_publication(
                *wall_clock_schedule);
            const auto published = std::chrono::steady_clock::now();
            pacing_wait_us +=
                std::chrono::duration<double, std::micro>(
                    published - wait_started).count();
            publication_lateness = std::max(
                0.0,
                std::chrono::duration<double, std::micro>(
                    published -
                    wall_clock_schedule->publication).count());
        }
        if (collect_timing) {
            performance_recorder.record_publication_timing(
                publication_lateness,
                pacing_wait_us);
        }
        if (publish_solver_status) {
            emit_run_status(
                pts::runtime::RunStatusCode::running,
                true,
                state.committed_cycle,
                solver_status_reason,
                solver_status_detail,
                {});
        }
        const double cycle_us =
            std::chrono::duration<double, std::micro>(result.report.elapsed).count();
        maximum_cycle_us = std::max(maximum_cycle_us, cycle_us);
        maximum_newton = std::max(maximum_newton, result.newton_iterations);
        // A macro step can advance by 2, 5, 10, or 20 base cycles.  Testing
        // only the committed-cycle remainder can permanently suppress output
        // after a live speed change: for example, 7586 + N * 5 never lands on
        // a multiple of five.  Publish whenever the accepted interval crosses
        // at least one sampling boundary instead.
        const std::uint64_t previous_sample_bucket =
            (cycle - start_cycle) / trajectory_sample_every_cycles;
        const std::uint64_t committed_sample_bucket =
            (state.committed_cycle - start_cycle) /
            trajectory_sample_every_cycles;
        const bool write_sample =
            committed_sample_bucket > previous_sample_bucket ||
            state.committed_cycle == cycle_count;
        if (write_sample) {
            const auto frame_publication_started = collect_timing
                ? std::chrono::steady_clock::now()
                : std::chrono::steady_clock::time_point{};
            const bool result_frame_published = write_result_sample(
                static_cast<double>(state.committed_cycle) *
                    base_step_s,
                state,
                previous_for_engineering,
                stepper.equation_block_inputs(),
                stepper.committed_thermal_observations(),
                attempt_settings.outer_step_s,
                result,
                state.committed_cycle == cycle_count
                    ? pts::runtime::RunStatusCode::completed
                    : pts::runtime::RunStatusCode::running,
                true,
                engineering_evaluator.has_value(),
                state.committed_cycle == cycle_count);
            if (collect_timing) {
                performance_recorder.record_committed_frame_publication(
                    std::chrono::duration<double, std::micro>(
                        std::chrono::steady_clock::now() -
                        frame_publication_started).count());
            }
            if (!result_frame_published &&
                !result_recording_overflow_active) {
                result_recording_overflow_active = true;
                emit_run_status(
                    pts::runtime::RunStatusCode::running,
                    true,
                    state.committed_cycle,
                    "RESULT_RECORDING_FRAME_REJECTED",
                    "the asynchronous result recorder was slower than the "
                    "real-time producer; this display/archive sample was "
                    "omitted without delaying the solver cycle",
                    {});
            } else if (result_frame_published &&
                       result_recording_overflow_active) {
                result_recording_overflow_active = false;
                emit_run_status(
                    pts::runtime::RunStatusCode::running,
                    true,
                    state.committed_cycle,
                    "RESULT_RECORDING_RECOVERED",
                    "the asynchronous result recorder has available capacity",
                    {});
            }
        }
    }
    if (operator_command_inbox != nullptr) {
        operator_command_inbox->stop();
    }
    if (execution_control_inbox != nullptr) {
        execution_control_inbox->stop();
    }
    finish_output();
    emit_run_status(
        pts::runtime::RunStatusCode::completed,
        true,
        cycle_count,
        "TARGET_CYCLE_REACHED",
        {},
        {});
    status_publisher.close();
    emit_timing_report(true, {});
    stream.close();
    if (engineering_stream.is_open()) {
        engineering_stream.close();
    }
    if (!snapshot_output.empty()) {
        const auto snapshot = runtime_program.has_value()
            ? pts::runtime::make_runtime_snapshot(
                  snapshot_binding,
                  state,
                  stepper.runtime_state(),
                  runtime_program->runtime_state())
            : pts::runtime::make_runtime_snapshot(
                  snapshot_binding, state, stepper.runtime_state());
        write_binary_file_atomically(
            snapshot_output, snapshot, "runtime snapshot");
    }
    if (!final_state_artifact_output.empty()) {
        auto final_state_compiled = compiled;
        final_state_compiled.initial_state = state;
        final_state_compiled = pts::model::load_model_ir(
            pts::model::make_model_ir(final_state_compiled));
        write_binary_file_atomically(
            final_state_artifact_output,
            pts::model::make_model_package(final_state_compiled),
            "final-state model package");
    }
    const double outer_period_us =
        settings.outer_step_s * 1.0e6;
    const double cycle_budget_percent =
        outer_period_us > 0.0
        ? maximum_cycle_us / outer_period_us * 100.0
        : 0.0;
    const double total_run_wall_s =
        std::chrono::duration<double>(
            std::chrono::steady_clock::now() -
            model_run_started).count();
    add_summary_field(report, "Model ID", compiled.model_id);
    add_summary_field(
        report,
        "Cycle range",
        std::to_string(start_cycle) + " -> " +
            std::to_string(cycle_count) + " (" +
            std::to_string(cycle_count - start_cycle) +
            " executed)");
    add_summary_field(
        report,
        "Simulated interval",
        fixed_value(
            static_cast<double>(start_cycle) *
                settings.outer_step_s,
            3,
            "s") +
            " -> " +
            fixed_value(
                static_cast<double>(cycle_count) *
                    settings.outer_step_s,
                3,
                "s"));
    add_summary_field(
        report,
        "Total wall time",
        fixed_value(total_run_wall_s, 3, "s"));
    add_summary_field(report, "Execution mode", run_mode);
    add_summary_field(
        report,
        "Simulation speed",
        "requested " +
            std::string(pts::runtime::to_string(
                speed_controller.state().requested)) +
            ", final " +
            std::string(pts::runtime::to_string(
                speed_controller.state().active)) +
            ", minimum " +
            std::string(pts::runtime::to_string(
                speed_controller.state().minimum_active)));
    add_summary_field(
        report,
        "Speed adjustment",
        std::to_string(speed_controller.state().fallback_count) +
            " fallbacks, " +
            std::to_string(speed_controller.state().recovery_count) +
            " recoveries, " +
            std::to_string(speed_retry_count) + " retried steps");
    add_summary_field(
        report,
        "Solver macro steps",
        std::to_string(solver_macro_step_count));
    add_summary_field(
        report,
        "Deadline check",
        offline_ignore_deadline
            ? "disabled (--offline-ignore-deadline)"
            : "enabled (" +
                  fixed_value(base_step_s * 1.0e3, 3, "ms") +
                  " execution slot, " +
                  deadline_miss_policy + " policy)");
    add_summary_field(
        report,
        "Deadline overruns",
        std::to_string(deadline_overrun_count) + " detected, " +
            std::to_string(continued_deadline_overrun_count) +
            " continued, " +
            std::to_string(deadline_recovery_progress_count) +
            " with improving lag; maximum consecutive " +
            std::to_string(
                maximum_observed_consecutive_deadline_overruns) +
            ", unrecovering " +
            std::to_string(
                maximum_observed_consecutive_unrecovering_deadline_overruns) +
            "/" + std::to_string(maximum_consecutive_deadline_overruns));
    if (realtime_paced) {
        add_summary_field(
            report,
            "Absolute timeline",
            std::to_string(absolute_timeline_catchup_cycles) +
                " catch-up cycles, maximum release lag " +
                fixed_value(maximum_release_lag_us / 1.0e3, 3, "ms") +
                ", limit " +
                fixed_value(maximum_realtime_lag_s * 1.0e3, 3, "ms"));
    }
    if (deadline_overrun_count > 0U) {
        add_summary_field(
            report,
            "Last deadline cause",
            std::string(to_string(
                last_deadline_overrun_assessment.attribution)) +
                ", CPU work ratio to median " +
                fixed_value(
                    last_deadline_overrun_assessment
                        .process_cpu_cycle_ratio_to_median,
                    3));
    }
    add_summary_field(
        report,
        "Nonlinear RT policy",
        realtime_nonlinear_policy +
            (guarded_approximation_requested
                 ? " (15 ms soft deadline)"
                 : ""));
    add_summary_field(
        report,
        "Approximate commits",
        std::to_string(approximate_step_count) +
            " accepted, maximum consecutive " +
            std::to_string(
                maximum_observed_consecutive_approximate_steps));
    add_summary_field(
        report,
        "Boundary adjustments",
        std::to_string(numerical_boundary_projection_count) +
            " near-limit values");
    add_summary_field(
        report,
        "Peak solver work",
        std::to_string(maximum_newton) +
            " Newton iterations");
    add_summary_field(
        report,
        "Peak cycle time",
        fixed_value(maximum_cycle_us / 1.0e3, 3, "ms") +
            " (" + fixed_value(cycle_budget_percent, 1) + "%" +
            " of " +
            fixed_value(base_step_s * 1.0e3, 3, "ms") +
            " execution slot)");
    add_summary_field(
        report,
        "Windows scheduling",
        scheduling_summary(scheduling_report));
    if (operator_command_inbox != nullptr) {
        const auto inbox_statistics =
            operator_command_inbox->statistics();
        add_summary_field(
            report,
            "Local operator control",
            std::to_string(accepted_operator_commands) +
                " accepted, " +
                std::to_string(rejected_operator_commands) +
                " rejected");
        add_summary_field(
            report,
            "Operator command input",
            std::to_string(inbox_statistics.parsed_commands) +
                " parsed, " +
                std::to_string(inbox_statistics.malformed_lines) +
                " malformed");
        add_summary_field(
            report,
            "Operator control dir",
            operator_control_directory.string());
    }
    if (trajectory_sample_every_cycles != 1U) {
        add_summary_field(
            report,
            "Result sampling",
            "every " +
                std::to_string(trajectory_sample_every_cycles) +
                " cycles");
    }
    if (output_write_mode != "sync") {
        add_summary_field(
            report,
            "Result writer",
            output_write_mode + ", queue capacity " +
                std::to_string(output_queue_capacity_rows) + " rows");
        const auto frame_statistics = committed_frame_queue->statistics();
        add_summary_field(
            report,
            "Committed result frames",
            std::to_string(frame_statistics.published_frames) +
                " published, " +
                std::to_string(frame_statistics.consumed_frames) +
                " consumed, " +
                std::to_string(frame_statistics.rejected_frames) +
                " omitted");
    }
    if (!live_result_endpoint.empty()) {
        if (live_result_publisher.has_value()) {
            const auto live_statistics =
                live_result_publisher->statistics();
            add_summary_field(
                report,
                "Latest live result stream",
                std::to_string(live_statistics.sent_frames) +
                    " sent, " +
                    std::to_string(live_statistics.overwritten_frames) +
                    " superseded, " +
                    std::to_string(
                        live_statistics.rejected_after_failure) +
                    " rejected after disconnect");
        } else {
            add_summary_field(
                report,
                "Latest live result stream",
                "unavailable; engineering CSV fallback remains active");
        }
    }
    if (output_flush_every_rows > 0U) {
        add_summary_field(
            report,
            "CSV live visibility",
            "flush every " +
                std::to_string(output_flush_every_rows) +
                " output rows");
    }
    if (device_internal_presolve ||
        internal_presolve_attempts != 0U ||
        internal_presolve_fallbacks != 0U) {
        add_summary_field(
            report,
            "Device internal presolve",
            std::to_string(internal_presolve_attempts) +
                " attempts, " +
                std::to_string(internal_presolve_iterations) +
                " iterations, " +
                std::to_string(internal_presolve_fallbacks) +
                " fallbacks");
    }
    if (device_static_condensation ||
        static_condensation_attempts != 0U ||
        static_condensation_fallbacks != 0U) {
        add_summary_field(
            report,
            "Device static reduction",
            std::to_string(static_condensation_attempts) +
                " attempts, " +
                std::to_string(static_condensation_solves) +
                " solves, " +
                std::to_string(static_condensation_fallbacks) +
                " fallbacks");
    }
    if (jacobian_audit_on_failure) {
        add_summary_field(
            report,
            "Jacobian check on failure", "enabled");
    }
    performance_recorder.append_summary(report);
    add_summary_field(
        report,
        "Trajectory CSV", trajectory_output.string());
    if (!engineering_output.empty()) {
        add_summary_field(
            report,
            "Engineering CSV", engineering_output.string());
    }
    add_summary_field(
        report,
        "Run status JSON", status_report_output.string());
    if (!snapshot_output.empty()) {
        add_summary_field(
            report,
            "Final snapshot", snapshot_output.string());
    }
    if (!final_state_artifact_output.empty()) {
        add_summary_field(
            report,
            "Final-state package",
            final_state_artifact_output.string());
    }
    return report;
}

}  // namespace pts::application

