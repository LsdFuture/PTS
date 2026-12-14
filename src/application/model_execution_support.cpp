#include "model_execution_internal.hpp"
#include "pts/devices/immersed_reboiler.hpp"
#include "pts/devices/deaerator.hpp"

#include <Windows.h>

#include <algorithm>
#include <bit>
#include <chrono>
#include <cmath>
#include <filesystem>
#include <fstream>
#include <iomanip>
#include <limits>
#include <numeric>
#include <optional>
#include <sstream>
#include <stdexcept>
#include <string>
#include <vector>

namespace pts::application {

namespace {

using Json = nlohmann::json;

std::string engineering_unit_for_program_parameter(
    const std::string_view parameter) {
    if (parameter.ends_with("pressure_pa")) {
        return "Pa";
    }
    if (parameter.ends_with("temperature_k")) {
        return "K";
    }
    if (parameter.ends_with("mass_flow_kg_s")) {
        return "kg/s";
    }
    if (parameter.ends_with("speed_rpm")) {
        return "rpm";
    }
    if (parameter.ends_with("torque_nm")) {
        return "N*m";
    }
    if (parameter.ends_with("power_w")) {
        return "W";
    }
    if (parameter.ends_with("enthalpy_j_kg")) {
        return "J/kg";
    }
    return {};
}

void append_program_transition(
    Json& events,
    const std::string_view program_kind,
    const std::string_view target_kind,
    const std::string& target_id,
    const std::string& parameter_id,
    const std::string& unit,
    const std::string& interpolation,
    const std::size_t segment_index,
    const double start_time_s,
    const double end_time_s,
    const double start_value,
    const double end_value,
    const std::string& display_title = {}) {
    if (start_value == end_value) {
        return;
    }
    const std::string stable_prefix =
        std::string{program_kind} + ":" + target_id + ":" +
        parameter_id + ":" + std::to_string(segment_index);
    Json common{
        {"program_kind", program_kind},
        {"target_kind", target_kind},
        {"target_id", target_id},
        {"parameter_id", parameter_id},
        {"input_id", target_id + "." + parameter_id},
        {"input_display_label", parameter_id},
        {"unit", unit},
        {"interpolation", interpolation},
    };
    if (!display_title.empty()) {
        common["control_display_title"] = display_title;
        common["target_display_name"] = display_title;
    }

    Json start = common;
    start.update({
        {"stable_id", stable_prefix + ":start"},
        {"event_kind", std::string{program_kind} + "_start"},
        {"event_time_s", start_time_s},
        {"from_value", start_value},
        {"value", end_value},
        {"transition_end_time_s", end_time_s},
    });
    events.push_back(std::move(start));

    Json finish = std::move(common);
    finish.update({
        {"stable_id", stable_prefix + ":end"},
        {"event_kind", std::string{program_kind} + "_end"},
        {"event_time_s", end_time_s},
        {"from_value", start_value},
        {"value", end_value},
        {"transition_start_time_s", start_time_s},
    });
    events.push_back(std::move(finish));
}

void append_boundary_program_events(
    Json& events,
    const Json& programs) {
    if (!programs.is_array()) {
        return;
    }
    for (const Json& program : programs) {
        if (!program.is_object() || !program.contains("points") ||
            !program.at("points").is_array()) {
            continue;
        }
        const std::string target_id = program.value("boundary_id", "");
        if (target_id.empty()) {
            continue;
        }
        const std::string interpolation =
            program.value("interpolation", "linear");
        const Json& points = program.at("points");
        for (std::size_t index = 0U; index + 1U < points.size(); ++index) {
            const Json& from = points.at(index);
            const Json& to = points.at(index + 1U);
            if (!from.is_object() || !to.is_object() ||
                !from.contains("time_s") || !to.contains("time_s") ||
                !from.at("time_s").is_number() ||
                !to.at("time_s").is_number()) {
                continue;
            }
            for (const auto& [parameter_id, target_value] : to.items()) {
                if (parameter_id == "time_s" ||
                    !target_value.is_number() ||
                    !from.contains(parameter_id) ||
                    !from.at(parameter_id).is_number()) {
                    continue;
                }
                append_program_transition(
                    events,
                    "boundary_program",
                    "boundary",
                    target_id,
                    parameter_id,
                    engineering_unit_for_program_parameter(parameter_id),
                    interpolation,
                    index,
                    from.at("time_s").get<double>(),
                    to.at("time_s").get<double>(),
                    from.at(parameter_id).get<double>(),
                    target_value.get<double>());
            }
        }
    }
}

void append_device_input_program_events(
    Json& events,
    const Json& programs) {
    if (!programs.is_array()) {
        return;
    }
    for (const Json& program : programs) {
        if (!program.is_object() || !program.contains("points") ||
            !program.at("points").is_array()) {
            continue;
        }
        const std::string target_id = program.value("device_id", "");
        const std::string parameter_id =
            program.value("device_input", "value");
        if (target_id.empty()) {
            continue;
        }
        const std::string interpolation =
            program.value("interpolation", "linear");
        const Json& points = program.at("points");
        for (std::size_t index = 0U; index + 1U < points.size(); ++index) {
            const Json& from = points.at(index);
            const Json& to = points.at(index + 1U);
            if (!from.is_object() || !to.is_object() ||
                !from.contains("time_s") || !to.contains("time_s") ||
                !from.contains("value") || !to.contains("value") ||
                !from.at("time_s").is_number() ||
                !to.at("time_s").is_number() ||
                !from.at("value").is_number() ||
                !to.at("value").is_number()) {
                continue;
            }
            append_program_transition(
                events,
                "device_input_program",
                "device",
                target_id,
                parameter_id,
                engineering_unit_for_program_parameter(parameter_id),
                interpolation,
                index,
                from.at("time_s").get<double>(),
                to.at("time_s").get<double>(),
                from.at("value").get<double>(),
                to.at("value").get<double>());
        }
    }
}

void append_controller_setpoint_program_events(
    Json& events,
    const Json& controllers,
    const Json& inputs) {
    if (!controllers.is_array()) {
        return;
    }
    for (const Json& controller : controllers) {
        if (!controller.is_object() ||
            !controller.contains("setpoint_program") ||
            !controller.at("setpoint_program").is_array()) {
            continue;
        }
        const std::string target_id = controller.value("id", "");
        if (target_id.empty()) {
            continue;
        }
        const std::string display_title =
            controller.value("display_name_zh", target_id);
        std::string unit;
        const std::string setpoint_input_id =
            controller.value("setpoint_input_id", "");
        if (!setpoint_input_id.empty() && inputs.is_array()) {
            const auto input = std::ranges::find_if(
                inputs,
                [&setpoint_input_id](const Json& candidate) {
                    return candidate.is_object() &&
                        candidate.value("id", "") == setpoint_input_id;
                });
            if (input != inputs.end()) {
                unit = input->value("unit", "");
            }
        }
        const Json& points = controller.at("setpoint_program");
        for (std::size_t index = 0U; index + 1U < points.size(); ++index) {
            const Json& from = points.at(index);
            const Json& to = points.at(index + 1U);
            if (!from.is_object() || !to.is_object() ||
                !from.contains("time_s") || !to.contains("time_s") ||
                !from.contains("value") || !to.contains("value") ||
                !from.at("time_s").is_number() ||
                !to.at("time_s").is_number() ||
                !from.at("value").is_number() ||
                !to.at("value").is_number()) {
                continue;
            }
            append_program_transition(
                events,
                "controller_setpoint_program",
                "controller",
                target_id,
                "setpoint",
                unit,
                "linear",
                index,
                from.at("time_s").get<double>(),
                to.at("time_s").get<double>(),
                from.at("value").get<double>(),
                to.at("value").get<double>(),
                display_title);
        }
    }
}

}  // namespace

std::string fixed_value(
    const double value,
    const int precision,
    const std::string_view unit) {
    std::ostringstream stream;
    stream << std::fixed << std::setprecision(precision) << value;
    if (!unit.empty()) {
        stream << ' ' << unit;
    }
    return stream.str();
}

std::string scientific_value(
    const double value,
    const int precision) {
    std::ostringstream stream;
    stream << std::scientific << std::setprecision(precision) << value;
    return stream.str();
}

std::string scheduling_summary(
    const pts::runtime::WindowsSchedulingReport& report) {
    std::ostringstream stream;
    stream << pts::runtime::to_string(report.priority_class) << " priority, "
           << pts::runtime::to_string(report.core_allocation_policy)
           << " core allocation, ";
    if (report.pinned_physical_cores == 0U) {
        stream << "automatic affinity";
    } else {
        stream << report.pinned_physical_cores << " physical cores, mask 0x"
               << std::hex << std::uppercase << report.affinity_mask;
        if (report.core_allocation_policy ==
            pts::runtime::WindowsCoreAllocationPolicy::role_based) {
            stream << " (coordinator 0x" << report.coordinator_affinity_mask
                   << ", compute=" << std::dec
                   << report.compute_affinity_masks.size()
                   << ", background 0x" << std::hex
                   << report.background_affinity_mask << ')';
        }
    }
    return stream.str();
}

std::string_view step_status_name(const pts::runtime::StepStatus status) {
    switch (status) {
    case pts::runtime::StepStatus::committed:
        return "COMMITTED";
    case pts::runtime::StepStatus::solver_failure:
        return "SOLVER_FAILURE";
    case pts::runtime::StepStatus::deadline_miss:
        return "DEADLINE_MISS";
    case pts::runtime::StepStatus::stopped:
        return "ENGINE_STOPPED";
    }
    return "UNKNOWN";
}

double percentile(
    const std::vector<double>& sorted,
    const double probability) {
    if (sorted.empty()) {
        return 0.0;
    }
    const std::size_t index = static_cast<std::size_t>(
        std::ceil(probability * static_cast<double>(sorted.size())) - 1.0);
    return sorted[std::min(index, sorted.size() - 1U)];
}

nlohmann::json timing_distribution(std::vector<double> samples) {
    if (samples.empty()) {
        return {
            {"sample_count", 0U},
            {"mean", 0.0},
            {"p50", 0.0},
            {"p99", 0.0},
            {"p999", 0.0},
            {"maximum", 0.0},
        };
    }
    std::ranges::sort(samples);
    const double mean =
        std::accumulate(samples.begin(), samples.end(), 0.0) /
        static_cast<double>(samples.size());
    return {
        {"sample_count", samples.size()},
        {"mean", mean},
        {"p50", percentile(samples, 0.5)},
        {"p99", percentile(samples, 0.99)},
        {"p999", percentile(samples, 0.999)},
        {"maximum", samples.back()},
    };
}

void append_runtime_speed_control(
    nlohmann::json& catalog,
    const pts::runtime::SimulationSpeedMode requested_speed_mode) {
    if (!catalog.contains("controls") || !catalog["controls"].is_array()) {
        catalog["controls"] = nlohmann::json::array();
    }
    catalog["controls"].push_back({
        {"id", "runtime:simulation_speed"},
        {"kind", "runtime_speed"},
        {"title", "simulation_execution"},
        {"target_kind", "runtime"},
        {"target_id", "simulation_execution"},
        {"fields",
         nlohmann::json::array({
             {
                 {"role", "simulation_speed"},
                 {"input_id", std::string(dynamic_simulation_speed_input_id)},
                 {"label", "target_simulation_speed"},
                 {"unit", "x"},
                 {"minimum", 1.0},
                 {"maximum", 20.0},
                 {"initial_value",
                  static_cast<double>(
                      pts::runtime::speed_multiplier(requested_speed_mode))},
                 {"options",
                  nlohmann::json::array({1.0, 2.0, 5.0, 10.0, 20.0})},
             },
         })},
    });
}

nlohmann::json make_scheduled_action_catalog(
    const nlohmann::json& scenario_document) {
    Json events = scenario_document.contains("events") &&
            scenario_document.at("events").is_array()
        ? scenario_document.at("events")
        : Json::array();
    if (!scenario_document.is_object()) {
        return events;
    }
    if (scenario_document.contains("boundary_programs")) {
        append_boundary_program_events(
            events, scenario_document.at("boundary_programs"));
    }
    if (scenario_document.contains("device_input_programs")) {
        append_device_input_program_events(
            events, scenario_document.at("device_input_programs"));
    }
    if (scenario_document.contains("controllers")) {
        const Json empty_inputs = Json::array();
        append_controller_setpoint_program_events(
            events,
            scenario_document.at("controllers"),
            scenario_document.contains("inputs")
                ? scenario_document.at("inputs")
                : empty_inputs);
    }
    return events;
}

void write_json_report(
    const std::filesystem::path& path,
    const nlohmann::json& report,
    const std::string_view description) {
    if (path.empty()) {
        return;
    }
    ensure_parent_directory(path);
    std::ofstream stream(path, std::ios::trunc);
    if (!stream) {
        throw std::runtime_error(
            "cannot create " + std::string(description) + ": " + path.string());
    }
    stream << report.dump(2) << '\n';
    if (!stream) {
        throw std::runtime_error(
            "cannot write " + std::string(description) + ": " + path.string());
    }
}

nlohmann::json committed_state_report(
    const pts::model::CompiledNetwork& compiled,
    const pts::core::ModelState& state) {
    nlohmann::json nodes = nlohmann::json::array();
    for (std::size_t index = 0U; index < state.nodes.size(); ++index) {
        const auto& node = state.nodes[index];
        nodes.push_back({
            {"id", compiled.pipe_segment_ids.at(index)},
            {"pressure_pa", node.pressure_pa},
            {"void_fraction", node.void_fraction},
            {"vapor_enthalpy_j_kg", node.vapor_enthalpy_j_kg},
            {"liquid_enthalpy_j_kg", node.liquid_enthalpy_j_kg},
        });
    }
    nlohmann::json flows = nlohmann::json::array();
    for (std::size_t index = 0U; index < state.flows.size(); ++index) {
        flows.push_back({
            {"id", compiled.flow_ids.at(index)},
            {"mass_flow_kg_s", state.flows[index].mass_flow_kg_s},
        });
    }
    nlohmann::json walls = nlohmann::json::array();
    for (std::size_t index = 0U; index < state.walls.size(); ++index) {
        walls.push_back({
            {"id", compiled.wall_ids.at(index)},
            {"temperature_k", state.walls[index].temperature_k},
        });
    }
    nlohmann::json devices = nlohmann::json::array();
    std::size_t device_value_begin = 0U;
    for (std::size_t block = 0U; block < compiled.device_ids.size(); ++block) {
        const auto& descriptor =
            compiled.network.equation_blocks.at(block)->descriptor();
        nlohmann::json values = nlohmann::json::object();
        for (std::size_t local = 0U; local < descriptor.variables.size(); ++local) {
            values[descriptor.variables[local].id] =
                state.device_values.at(device_value_begin + local);
        }
        devices.push_back({
            {"id", compiled.device_ids[block]},
            {"type", descriptor.type_id},
            {"values", std::move(values)},
        });
        device_value_begin += descriptor.variables.size();
    }
    return {
        {"schema_version", 1},
        {"model_id", compiled.model_id},
        {"committed_cycle", state.committed_cycle},
        {"pipe_segments", std::move(nodes)},
        {"flows", std::move(flows)},
        {"walls", std::move(walls)},
        {"devices", std::move(devices)},
    };
}

nlohmann::json nonlinear_iteration_report(
    const pts::solver::NetworkStepResult& result) {
    nlohmann::json history = nlohmann::json::array();
    for (std::size_t index = 0U;
         index < result.nonlinear_iteration_history_count;
         ++index) {
        const auto& iteration = result.nonlinear_iteration_history[index];
        history.push_back({
            {"substep_attempt", iteration.substep_attempt},
            {"iteration", iteration.iteration},
            {"scaled_residual_l2", iteration.residual_norms.scaled_l2},
            {"scaled_residual_infinity",
             iteration.residual_norms.scaled_infinity},
            {"linear_update_computed", iteration.linear_update_computed},
            {"normalized_increment", iteration.normalized_increment},
            {"accepted_update", iteration.accepted_update},
            {"accepted_damping", iteration.accepted_damping},
            {"best_trial_residual_infinity",
             iteration.best_trial_residual_infinity},
            {"converged", iteration.converged},
        });
    }
    return history;
}

nlohmann::json runtime_state_report(
    const pts::solver::NetworkStepperRuntimeState& stepper_state,
    const std::optional<pts::runtime::RuntimeProgramState>& program_state) {
    const auto phase_mode_name = [](const pts::solver::PhaseMode mode) {
        switch (mode) {
        case pts::solver::PhaseMode::two_phase:
            return "two_phase";
        case pts::solver::PhaseMode::liquid_only:
            return "liquid_only";
        case pts::solver::PhaseMode::vapor_only:
            return "vapor_only";
        }
        return "unknown";
    };
    nlohmann::json phase_modes = nlohmann::json::array();
    for (const auto mode : stepper_state.phase_modes) {
        phase_modes.push_back(phase_mode_name(mode));
    }
    nlohmann::json transition_targets = nlohmann::json::array();
    for (const auto mode : stepper_state.transition_targets) {
        transition_targets.push_back(phase_mode_name(mode));
    }
    nlohmann::json report{
        {"schema_version", 1},
        {"phase_modes", std::move(phase_modes)},
        {"transition_targets", std::move(transition_targets)},
        {"transition_counts", stepper_state.transition_counts},
        {"phase_mode_switch_count", stepper_state.phase_mode_switch_count},
    };
    if (!program_state.has_value()) {
        report["runtime_program"] = nullptr;
        return report;
    }
    nlohmann::json latches = nlohmann::json::array();
    for (std::size_t index = 0U;
         index < program_state->input_latches.size();
         ++index) {
        const auto& latch = program_state->input_latches[index];
        latches.push_back({
            {"index", index},
            {"value", latch.value},
            {"sequence", latch.sequence},
            {"pending", latch.pending},
            {"pending_value", latch.pending_value},
            {"pending_sequence", latch.pending_sequence},
        });
    }
    nlohmann::json controllers = nlohmann::json::array();
    for (std::size_t index = 0U;
         index < program_state->controllers.size();
         ++index) {
        const auto& controller = program_state->controllers[index];
        controllers.push_back({
            {"index", index},
            {"integral", controller.integral},
            {"held_output", controller.held_output},
            {"next_execution_cycle", controller.next_execution_cycle},
            {"execution_count", controller.execution_count},
        });
    }
    report["runtime_program"] = {
        {"next_event_index", program_state->next_event_index},
        {"input_latches", std::move(latches)},
        {"controllers", std::move(controllers)},
    };
    return report;
}

void ensure_parent_directory(const std::filesystem::path& output) {
    if (!output.has_parent_path()) {
        return;
    }
    std::error_code error;
    std::filesystem::create_directories(output.parent_path(), error);
    if (error) {
        throw std::runtime_error("cannot create output directory: " + error.message());
    }
}

std::vector<std::uint8_t> read_binary_file(
    const std::filesystem::path& path,
    const std::string_view description) {
    std::ifstream stream(path, std::ios::binary | std::ios::ate);
    if (!stream) {
        throw std::runtime_error(
            "cannot open " + std::string(description) + ": " + path.string());
    }
    const std::streampos end = stream.tellg();
    if (end <= 0 || static_cast<std::uint64_t>(end) >
                        std::numeric_limits<std::size_t>::max()) {
        throw std::runtime_error(std::string(description) + " has an invalid size");
    }
    std::vector<std::uint8_t> bytes(static_cast<std::size_t>(end));
    stream.seekg(0);
    stream.read(
        reinterpret_cast<char*>(bytes.data()),
        static_cast<std::streamsize>(bytes.size()));
    if (!stream) {
        throw std::runtime_error(
            "cannot read " + std::string(description) + ": " + path.string());
    }
    return bytes;
}

void write_binary_file_atomically(
    const std::filesystem::path& path,
    const std::span<const std::uint8_t> bytes,
    const std::string_view description) {
    ensure_parent_directory(path);
    std::filesystem::path temporary = path;
    temporary += ".tmp";
    std::error_code ignored;
    std::filesystem::remove(temporary, ignored);
    std::ofstream stream(temporary, std::ios::binary | std::ios::trunc);
    if (!stream) {
        throw std::runtime_error(
            "cannot create temporary " + std::string(description) + ": " +
            temporary.string());
    }
    stream.write(
        reinterpret_cast<const char*>(bytes.data()),
        static_cast<std::streamsize>(bytes.size()));
    stream.flush();
    if (!stream) {
        stream.close();
        std::filesystem::remove(temporary, ignored);
        throw std::runtime_error(
            "cannot write " + std::string(description) + ": " + path.string());
    }
    stream.close();
    if (MoveFileExW(
            temporary.c_str(),
            path.c_str(),
            MOVEFILE_REPLACE_EXISTING | MOVEFILE_WRITE_THROUGH) == FALSE) {
        const DWORD error = GetLastError();
        std::filesystem::remove(temporary, ignored);
        throw std::runtime_error(
            "cannot commit " + std::string(description) + ": Windows error " +
            std::to_string(error));
    }
}

void write_trajectory_header(
    std::ofstream& stream,
    const pts::model::CompiledNetwork& compiled) {
    stream << "time_s";
    for (const std::string& id : compiled.pipe_segment_ids) {
        stream << ',' << id << ".pressure_pa"
               << ',' << id << ".void_fraction"
               << ',' << id << ".vapor_enthalpy_j_kg"
               << ',' << id << ".liquid_enthalpy_j_kg";
    }
    for (const std::string& id : compiled.flow_ids) {
        stream << ',' << id << ".mass_flow_kg_s";
    }
    for (const std::string& id : compiled.wall_ids) {
        stream << ',' << id << ".temperature_k";
    }
    for (std::size_t block = 0U; block < compiled.device_ids.size(); ++block) {
        for (const pts::solver::EquationBlockVariableDefinition& variable :
             compiled.network.equation_blocks[block]->descriptor().variables) {
            stream << ',' << compiled.device_ids[block] << '.' << variable.id;
        }
    }
    stream << ",newton_iterations,linear_solves,line_search_trials,substeps,"
              "outer_vapor_inventory_courant,"
              "outer_liquid_inventory_courant,substep_vapor_inventory_courant,"
              "substep_liquid_inventory_courant,cycle_time_us,"
              "diagnostic_schema_version,outer_vapor_material_courant,"
              "outer_liquid_material_courant,substep_vapor_material_courant,"
              "substep_liquid_material_courant,"
              "outer_vapor_inventory_gross_exchange,"
              "outer_liquid_inventory_gross_exchange,"
              "substep_vapor_inventory_gross_exchange,"
              "substep_liquid_inventory_gross_exchange,"
              "outer_vapor_phase_source_number,"
              "outer_liquid_phase_source_number,"
              "substep_vapor_phase_source_number,"
              "substep_liquid_phase_source_number,"
              "outer_vapor_phase_depletion_number,"
               "outer_liquid_phase_depletion_number,"
               "substep_vapor_phase_depletion_number,"
               "substep_liquid_phase_depletion_number,"
               "solution_quality_code,guarded_approximation_trigger_code,"
               "scaled_residual_inf,normalized_increment,"
               "approximate_residual_ratio,"
               "numerical_boundary_projection_count,"
               "runtime_status_code,sample_fresh\n";
}

void write_trajectory_row(
    std::ostream& stream,
    const double time_s,
    const pts::core::ModelState& state,
    const pts::solver::NetworkStepResult& result,
    const pts::runtime::RunStatusCode runtime_status,
    const bool sample_fresh) {
    stream << time_s;
    for (const pts::core::NodeState& node : state.nodes) {
        stream << ',' << node.pressure_pa << ',' << node.void_fraction << ','
               << node.vapor_enthalpy_j_kg << ',' << node.liquid_enthalpy_j_kg;
    }
    for (const pts::core::FlowState& flow : state.flows) {
        stream << ',' << flow.mass_flow_kg_s;
    }
    for (const pts::core::WallState& wall : state.walls) {
        stream << ',' << wall.temperature_k;
    }
    for (const double value : state.device_values) {
        stream << ',' << value;
    }
    // The four legacy inventory_courant columns retain their schema-v1 gross
    // exchange semantics. Schema v2 appends unambiguous standard and source
    // diagnostics without silently changing existing output values.
    stream << ',' << result.newton_iterations << ',' << result.linear_solves << ','
           << result.line_search_trials << ',' << result.substeps << ','
           << result.maximum_outer_vapor_inventory_gross_exchange << ','
           << result.maximum_outer_liquid_inventory_gross_exchange << ','
           << result.maximum_substep_vapor_inventory_gross_exchange << ','
           << result.maximum_substep_liquid_inventory_gross_exchange << ','
           << std::chrono::duration<double, std::micro>(result.report.elapsed).count()
           << ",4,"
           << result.maximum_outer_vapor_material_courant << ','
           << result.maximum_outer_liquid_material_courant << ','
           << result.maximum_substep_vapor_material_courant << ','
           << result.maximum_substep_liquid_material_courant << ','
           << result.maximum_outer_vapor_inventory_gross_exchange << ','
           << result.maximum_outer_liquid_inventory_gross_exchange << ','
           << result.maximum_substep_vapor_inventory_gross_exchange << ','
           << result.maximum_substep_liquid_inventory_gross_exchange << ','
           << result.maximum_outer_vapor_phase_source_number << ','
           << result.maximum_outer_liquid_phase_source_number << ','
           << result.maximum_substep_vapor_phase_source_number << ','
           << result.maximum_substep_liquid_phase_source_number << ','
           << result.maximum_outer_vapor_phase_depletion_number << ','
           << result.maximum_outer_liquid_phase_depletion_number << ','
           << result.maximum_substep_vapor_phase_depletion_number << ','
           << result.maximum_substep_liquid_phase_depletion_number << ','
           << (result.approximate_committed ? 1U : 0U) << ','
           << static_cast<std::uint32_t>(
                  result.guarded_approximation_trigger) << ','
           << result.report.residual_norms.scaled_infinity << ','
           << result.accepted_normalized_increment << ','
           << result.residual_ratio_before_approximate_commit << ','
           << result.numerical_boundary_projection_count << ','
           << static_cast<std::uint32_t>(runtime_status) << ','
           << sample_fresh << '\n';
}

std::string make_trajectory_row(
    const double time_s,
    const pts::core::ModelState& state,
    const pts::solver::NetworkStepResult& result,
    const pts::runtime::RunStatusCode runtime_status,
    const bool sample_fresh) {
    std::ostringstream stream;
    stream << std::setprecision(17);
    write_trajectory_row(
        stream,
        time_s,
        state,
        result,
        runtime_status,
        sample_fresh);
    return stream.str();
}

void write_engineering_header(
    std::ostream& stream,
    const pts::model::CompiledNetwork& compiled) {
    stream << "time_s,engineering_schema_version";
    for (const std::string& id : compiled.pipe_segment_ids) {
        stream << ',' << id << ".pressure_pa"
               << ',' << id << ".vapor_volume_fraction"
               << ',' << id << ".vapor_mass_fraction"
               << ',' << id << ".vapor_present"
               << ',' << id << ".liquid_present"
               << ',' << id << ".saturation_temperature_k"
               << ',' << id << ".vapor_temperature_k"
               << ',' << id << ".liquid_temperature_k"
               << ',' << id << ".vapor_superheat_k"
               << ',' << id << ".liquid_subcooling_k"
               << ',' << id << ".phase_temperature_difference_k"
               << ',' << id << ".vapor_density_kg_m3"
               << ',' << id << ".liquid_density_kg_m3"
               << ',' << id << ".mixture_density_kg_m3"
               << ',' << id << ".vapor_mass_kg"
               << ',' << id << ".liquid_mass_kg"
               << ',' << id << ".total_mass_kg"
               << ',' << id << ".mixture_specific_enthalpy_j_kg";
    }
    for (const std::string& id : compiled.flow_ids) {
        stream << ',' << id << ".total_mass_flow_kg_s"
               << ',' << id << ".vapor_mass_flow_kg_s"
               << ',' << id << ".liquid_mass_flow_kg_s"
               << ',' << id << ".mass_flux_kg_m2_s"
               << ',' << id << ".mixture_volumetric_flux_m_s"
               << ',' << id << ".vapor_velocity_m_s"
               << ',' << id << ".liquid_velocity_m_s"
               << ',' << id << ".mixture_density_kg_m3"
               << ',' << id << ".mixture_dynamic_viscosity_pa_s"
               << ',' << id << ".reynolds_number"
               << ',' << id << ".darcy_friction_factor"
               << ',' << id << ".endpoint_pressure_difference_pa"
               << ',' << id << ".friction_local_pressure_loss_pa"
               << ',' << id << ".gravity_pressure_pa"
               << ',' << id << ".outer_cycle_inertia_pressure_pa"
               << ',' << id << ".modeled_pressure_difference_pa"
               << ',' << id << ".outer_momentum_balance_residual_pa"
               << ',' << id << ".distribution_parameter"
               << ',' << id << ".drift_velocity_m_s"
               << ',' << id << ".vapor_enthalpy_flow_w"
               << ',' << id << ".liquid_enthalpy_flow_w";
    }
    for (const std::string& id : compiled.wall_ids) {
        stream << ',' << id << ".temperature_k"
               << ',' << id << ".wall_to_vapor_heat_w"
               << ',' << id << ".wall_to_liquid_heat_w"
               << ',' << id << ".wall_to_fluid_heat_w"
               << ',' << id << ".stored_thermal_energy_j";
    }
    for (std::size_t block = 0U; block < compiled.device_ids.size(); ++block) {
        const std::string& id = compiled.device_ids[block];
        const std::string& type =
            compiled.network.equation_blocks[block]->descriptor().type_id;
        if(type=="reactor_point_kinetics_v1" || type=="heat_pipe_v1") {
            for(const auto& variable:compiled.network.equation_blocks[block]->descriptor().variables) stream << ',' << id << '.' << variable.id;
        } else if (type == "actuated_regulating_valve_v1") {
            stream << ',' << id << ".opening"
                   << ',' << id << ".inherent_relative_flow_coefficient"
                   << ',' << id << ".effective_relative_flow_coefficient"
                   << ',' << id << ".local_loss_coefficient"
                   << ',' << id << ".leakage_limited";
        } else if (type == "check_valve_v1") {
            stream << ',' << id << ".open"
                   << ',' << id << ".switch_count"
                   << ',' << id << ".endpoint_pressure_difference_pa"
                   << ',' << id << ".active_relative_flow_coefficient"
                   << ',' << id << ".local_loss_coefficient"
                   << ',' << id << ".opening_differential_pressure_pa"
                   << ',' << id << ".closing_differential_pressure_pa"
                   << ',' << id << ".water_hammer_pressure_pa"
                   << ',' << id << ".estimated_upstream_peak_pressure_pa"
                   << ',' << id << ".estimated_downstream_minimum_pressure_pa"
                   << ',' << id << ".closure_reverse_velocity_m_s";
        } else if (type == "double_inertia_torsional_shaft_v1") {
            stream << ',' << id << ".driver_speed_rad_s"
                   << ',' << id << ".load_speed_rad_s"
                   << ',' << id << ".driver_speed_rpm"
                   << ',' << id << ".load_speed_rpm"
                   << ',' << id << ".relative_angle_rad"
                   << ',' << id << ".speed_difference_rad_s"
                   << ',' << id << ".transmitted_torque_nm"
                   << ',' << id << ".elastic_energy_j"
                   << ',' << id << ".damping_loss_w"
                   << ',' << id << ".driver_side_transmitted_power_w"
                   << ',' << id << ".load_side_transmitted_power_w"
                   << ',' << id << ".brake_commanded"
                   << ',' << id << ".brake_locked"
                   << ',' << id << ".brake_engagement_speed_rpm"
                   << ',' << id << ".maximum_brake_torque_nm"
                   << ',' << id << ".driver_brake_reaction_torque_nm"
                   << ',' << id << ".load_brake_reaction_torque_nm"
                   << ',' << id << ".brake_reaction_power_w";
            if (!compiled.network.equation_blocks[block]->descriptor().engineering_measurements.empty())
                for (const auto& m:compiled.network.equation_blocks[block]->descriptor().engineering_measurements) stream << ',' << id << '.' << m.id;
        } else if (type == "electric_motor_v1" || type == "resistive_generator_v1") {
            for (const auto& m:compiled.network.equation_blocks[block]->descriptor().engineering_measurements)
                stream << ',' << id << '.' << m.id;
        } else if (type == "ideal_shaft_connection_v1") {
            stream << ',' << id << ".from_speed_rad_s"
                   << ',' << id << ".to_speed_rad_s"
                   << ',' << id << ".speed_mismatch_rad_s"
                   << ',' << id << ".transmitted_torque_nm"
                   << ',' << id << ".from_equation_torque_nm"
                   << ',' << id << ".to_equation_torque_nm"
                   << ',' << id << ".from_side_power_w"
                   << ',' << id << ".to_side_power_w"
                   << ',' << id << ".connection_power_balance_w";
        } else if (type ==
                       "single_phase_compressible_control_volume_v1" ||
                   type == "electric_heater_v1" || type == "single_phase_heat_receiver_v1") {
            stream << ',' << id << ".pressure_pa"
                   << ',' << id << ".specific_enthalpy_j_kg"
                   << ',' << id << ".temperature_k"
                   << ',' << id << ".density_kg_m3"
                   << ',' << id << ".specific_internal_energy_j_kg"
                   << ',' << id << ".stored_mass_kg"
                   << ',' << id << ".stored_internal_energy_j"
                   ;
            if(type!="single_phase_heat_receiver_v1") stream << ',' << id << (type=="electric_heater_v1" ? ".electrical_power_w" : ".external_heat_w");
            stream << ',' << id << ".mass_storage_rate_kg_s"
                   << ',' << id << ".internal_energy_storage_rate_w";
            if (type == "electric_heater_v1" || type=="single_phase_heat_receiver_v1") {
                stream << ',' << id << (type=="electric_heater_v1" ? ".useful_electrical_power_w" : ".structure_heat_input_w")
                       << ',' << id << ".structure_temperature_k"
                       << ',' << id << ".structure_heat_capacity_j_k"
                       << ',' << id
                       << ".structure_to_fluid_conductance_w_k"
                       << ',' << id << ".characteristic_mass_flow_kg_s"
                       << ',' << id
                       << ".heat_transfer_conductance_multiplier"
                       << ',' << id
                       << ".actual_structure_to_fluid_conductance_w_k"
                       << ',' << id << ".reynolds_number"
                       << ',' << id << ".prandtl_number"
                       << ',' << id << ".nusselt_number"
                       << ',' << id << ".structure_to_fluid_heat_w"
                       << ',' << id
                       << ".structure_stored_thermal_energy_j"
                       << ',' << id << ".structure_energy_storage_rate_w"
                       << ',' << id << ".thermal_balance_residual_w";
            }
        } else if (type ==
                   "single_phase_compressible_flow_connection_v1") {
            stream << ',' << id << ".mass_flow_kg_s"
                   << ',' << id << ".upwind_specific_enthalpy_j_kg"
                   << ',' << id << ".enthalpy_flow_w"
                   << ',' << id << ".from_pressure_pa"
                   << ',' << id << ".to_pressure_pa"
                   << ',' << id << ".from_temperature_k"
                   << ',' << id << ".to_temperature_k"
                   << ',' << id << ".endpoint_pressure_difference_pa"
                   << ',' << id << ".linear_resistance_pressure_loss_pa"
                   << ',' << id << ".outer_cycle_inertia_pressure_pa"
                   << ',' << id << ".momentum_balance_residual_pa";
            stream << ',' << id << ".regulating_valve_opening"
                   << ',' << id << ".valve_pressure_loss_pa";
        } else if (type == "compressible_gas_compressor_v1") {
            stream << ',' << id << ".total_mass_flow_kg_s"
                   << ',' << id << ".inlet_pressure_pa"
                   << ',' << id << ".outlet_pressure_pa"
                   << ',' << id << ".pressure_ratio"
                   << ',' << id << ".shaft_speed_rpm"
                   << ',' << id << ".transmitted_torque_nm"
                   << ',' << id << ".corrected_speed_ratio"
                   << ',' << id << ".corrected_mass_flow_ratio"
                   << ',' << id << ".isentropic_efficiency"
                   << ',' << id << ".mechanical_efficiency"
                   << ',' << id << ".isentropic_specific_work_j_kg"
                   << ',' << id << ".actual_specific_work_j_kg"
                   << ',' << id << ".outlet_enthalpy_j_kg"
                   << ',' << id << ".fluid_power_w"
                   << ',' << id << ".required_shaft_power_w"
                   << ',' << id << ".shaft_power_w"
                   << ',' << id << ".mechanical_loss_w"
                   << ',' << id << ".pressure_ratio_residual_pa"
                   << ',' << id << ".power_residual_w";
        } else if (type == "compressible_gas_turbine_v1") {
            stream << ',' << id << ".total_mass_flow_kg_s"
                   << ',' << id << ".inlet_pressure_pa"
                   << ',' << id << ".outlet_pressure_pa"
                   << ',' << id << ".pressure_ratio"
                   << ',' << id << ".shaft_speed_rpm"
                   << ',' << id << ".transmitted_torque_nm"
                   << ',' << id << ".corrected_speed_ratio"
                   << ',' << id << ".corrected_mass_flow_ratio"
                   << ',' << id << ".isentropic_efficiency"
                   << ',' << id << ".mechanical_efficiency"
                   << ',' << id << ".isentropic_specific_work_j_kg"
                   << ',' << id << ".actual_specific_work_j_kg"
                   << ',' << id << ".outlet_enthalpy_j_kg"
                   << ',' << id << ".fluid_power_w"
                   << ',' << id << ".delivered_shaft_power_w"
                   << ',' << id << ".shaft_power_w"
                   << ',' << id << ".mechanical_loss_w"
                   << ',' << id << ".pressure_ratio_residual_pa"
                   << ',' << id << ".power_residual_w";
        } else if (type == "immersed_reboiler_v1") {
            for(const auto quantity:pts::devices::immersed_reboiler_output_ids) stream << ',' << id << '.' << quantity;
        } else if (type == "two_phase_control_volume_v1") {
            stream << ',' << id << ".pressure_pa"
                   << ',' << id << ".vapor_volume_fraction"
                   << ',' << id << ".vapor_mass_fraction"
                   << ',' << id << ".phase_mode"
                   << ',' << id << ".vapor_present"
                   << ',' << id << ".liquid_present"
                   << ',' << id << ".vapor_wall_heat_w"
                   << ',' << id << ".liquid_wall_heat_w"
                   << ',' << id << ".wall_heat_w"
                   << ',' << id << ".vapor_enthalpy_j_kg"
                   << ',' << id << ".liquid_enthalpy_j_kg"
                   << ',' << id << ".vapor_temperature_k"
                   << ',' << id << ".liquid_temperature_k"
                   << ',' << id << ".vapor_density_kg_m3"
                   << ',' << id << ".liquid_density_kg_m3"
                   << ',' << id << ".vapor_mass_kg"
                   << ',' << id << ".liquid_mass_kg"
                   << ',' << id << ".total_mass_kg"
                   << ',' << id << ".vapor_internal_energy_j"
                   << ',' << id << ".liquid_internal_energy_j"
                   << ',' << id << ".total_internal_energy_j";
        } else if (type == "surge_tank_v1") {
            stream << ',' << id << ".cover_gas_pressure_pa"
                   << ',' << id << ".liquid_level_m"
                   << ',' << id << ".liquid_volume_m3"
                   << ',' << id << ".cover_gas_volume_m3"
                   << ',' << id << ".liquid_mass_kg"
                   << ',' << id << ".liquid_temperature_k"
                   << ',' << id << ".liquid_enthalpy_j_kg"
                   << ',' << id << ".liquid_density_kg_m3"
                   << ',' << id << ".liquid_internal_energy_j"
                   << ',' << id << ".liquid_mass_storage_rate_kg_s"
                   << ',' << id << ".liquid_energy_storage_rate_w"
                   << ',' << id << ".cover_gas_compression_power_w"
                   << ',' << id << ".cover_gas_law_residual_pa"
                   << ',' << id << ".minimum_port_pressure_pa"
                   << ',' << id << ".maximum_port_pressure_pa";
        } else if (type == "deaerator_v1" || type == "flash_tank_v1") {
            stream << ',' << id << ".pressure_pa"
                   << ',' << id << ".saturation_temperature_k"
                   << ',' << id << ".liquid_temperature_k"
                   << ',' << id << ".liquid_level_m"
                   << ',' << id << ".liquid_level_fraction"
                   << ',' << id << ".liquid_volume_m3"
                   << ',' << id << ".steam_volume_m3"
                   << ',' << id << ".liquid_mass_kg"
                   << ',' << id << ".steam_mass_kg"
                   << ',' << id << ".total_fluid_mass_kg"
                   << ',' << id << ".total_internal_energy_j"
                   << ',' << id << ".total_mass_storage_rate_kg_s"
                   << ',' << id << ".total_energy_storage_rate_w"
                   << ',' << id << ".liquid_mass_storage_rate_kg_s"
                   << ',' << id << ".steam_mass_storage_rate_kg_s"
                   << ',' << id << ".liquid_energy_storage_rate_w"
                   << ',' << id << ".steam_energy_storage_rate_w"
                   << ',' << id << ".phase_change_mass_flow_kg_s"
                   << ',' << id << ".direct_contact_heat_transfer_w"
                   << ',' << id << ".liquid_enthalpy_j_kg"
                   << ',' << id << ".vapor_enthalpy_j_kg"
                   << ',' << id
                   << ".equilibrium_liquid_enthalpy_residual_j_kg"
                   << ',' << id
                   << ".equilibrium_vapor_enthalpy_residual_j_kg";
            const auto* vessel = dynamic_cast<const pts::devices::DeaeratorEquationBlockDefinition*>(
                compiled.network.equation_blocks[block].get());
            if (vessel && vessel->parameters().liquid_outlet_elevation_m) {
                stream << ',' << id << ".liquid_outlet_pressure_pa"
                       << ',' << id << ".hydrostatic_pressure_pa";
            }
        } else if (type == "two_phase_flow_connection_v1") {
            stream << ',' << id << ".regulating_valve_opening"
                   << ',' << id
                   << ".regulating_valve_relative_flow_coefficient"
                   << ',' << id << ".effective_local_loss_coefficient"
                   << ',' << id << ".total_mass_flow_kg_s"
                   << ',' << id << ".vapor_mass_flow_kg_s"
                   << ',' << id << ".liquid_mass_flow_kg_s"
                   << ',' << id << ".mass_flux_kg_m2_s"
                   << ',' << id << ".mixture_volumetric_flux_m_s"
                   << ',' << id << ".vapor_velocity_m_s"
                   << ',' << id << ".liquid_velocity_m_s"
                   << ',' << id << ".mixture_density_kg_m3"
                   << ',' << id << ".mixture_dynamic_viscosity_pa_s"
                   << ',' << id << ".reynolds_number"
                   << ',' << id << ".darcy_friction_factor"
                   << ',' << id << ".endpoint_pressure_difference_pa"
                   << ',' << id << ".friction_local_pressure_loss_pa"
                   << ',' << id << ".gravity_pressure_pa"
                   << ',' << id << ".outer_cycle_inertia_pressure_pa"
                   << ',' << id << ".modeled_pressure_difference_pa"
                   << ',' << id << ".outer_momentum_balance_residual_pa"
                   << ',' << id << ".distribution_parameter"
                   << ',' << id << ".drift_velocity_m_s"
                   << ',' << id << ".vapor_enthalpy_flow_w"
                   << ',' << id << ".liquid_enthalpy_flow_w";
        } else if (type == "thermal_capacitance_v1") {
            stream << ',' << id << ".temperature_k"
                   << ',' << id << ".stored_thermal_energy_j";
        } else if (type == "finite_thermal_connection_v1") {
            stream << ',' << id << ".from_temperature_k"
                   << ',' << id << ".to_temperature_k"
                   << ',' << id << ".temperature_difference_k"
                   << ',' << id << ".heat_flow_w"
                   << ',' << id << ".constitutive_residual_w"
                   << ',' << id << ".conductance_w_k";
        } else if (type == "steam_turbine_stage_group_v1") {
            stream << ',' << id << ".admission_fraction"
                   << ',' << id << ".total_mass_flow_kg_s"
                   << ',' << id << ".capacity_mass_flow_kg_s"
                   << ',' << id << ".inlet_pressure_pa"
                   << ',' << id << ".outlet_pressure_pa"
                   << ',' << id << ".expansion_pressure_ratio"
                   << ',' << id << ".shaft_speed_rad_s"
                   << ',' << id << ".shaft_speed_rpm"
                   << ',' << id << ".transmitted_torque_nm"
                   << ',' << id << ".isentropic_enthalpy_drop_j_kg"
                   << ',' << id << ".actual_enthalpy_drop_j_kg"
                   << ',' << id << ".exhaust_enthalpy_j_kg"
                   << ',' << id << ".isentropic_efficiency"
                   << ',' << id << ".effective_isentropic_efficiency"
                   << ',' << id << ".wetness_efficiency_factor"
                   << ',' << id << ".mechanical_efficiency"
                   << ',' << id << ".fluid_power_w"
                   << ',' << id << ".shaft_power_w"
                   << ',' << id << ".mechanical_loss_w"
                   << ',' << id << ".mass_flow_residual_kg_s"
                   << ',' << id << ".power_residual_w"
                   << ',' << id << ".inlet_vapor_mass_fraction"
                   << ',' << id << ".outlet_vapor_mass_fraction"
                   << ',' << id << ".inlet_wet_steam_alarm_active";
        } else if (type == "moisture_separator_reheater_v1") {
            stream << ',' << id << ".wet_steam_inlet_pressure_pa"
                   << ',' << id << ".wet_steam_inlet_mass_flow_kg_s"
                   << ',' << id << ".wet_steam_inlet_vapor_mass_fraction"
                   << ',' << id << ".separated_drain_mass_flow_kg_s"
                   << ',' << id << ".reheated_steam_outlet_pressure_pa"
                   << ',' << id << ".reheated_steam_mass_flow_kg_s"
                   << ',' << id << ".reheated_steam_enthalpy_j_kg"
                   << ',' << id << ".reheated_steam_temperature_k"
                   << ',' << id << ".reheated_steam_vapor_mass_fraction"
                   << ',' << id << ".heating_steam_inlet_pressure_pa"
                   << ',' << id << ".heating_steam_mass_flow_kg_s"
                   << ',' << id << ".heating_steam_inlet_vapor_mass_fraction"
                   << ',' << id << ".heating_drain_outlet_pressure_pa"
                   << ',' << id << ".heating_drain_mass_flow_kg_s"
                   << ',' << id << ".heating_drain_enthalpy_j_kg"
                   << ',' << id << ".heating_drain_vapor_mass_fraction"
                   << ',' << id << ".reheat_heat_transfer_w"
                   << ',' << id << ".main_steam_capacity_mass_flow_kg_s"
                   << ',' << id << ".heating_steam_capacity_mass_flow_kg_s"
                   << ',' << id << ".main_steam_capacity_residual_kg_s"
                   << ',' << id << ".separator_residual_kg_s"
                   << ',' << id << ".main_steam_mass_balance_residual_kg_s"
                   << ',' << id << ".heating_steam_capacity_residual_kg_s"
                   << ',' << id << ".heating_steam_mass_balance_residual_kg_s"
                   << ',' << id << ".total_mass_balance_residual_kg_s"
                   << ',' << id << ".total_energy_balance_residual_w";
        } else if (type == "closed_feedwater_heater_v1") {
            stream << ',' << id << ".extraction_steam_inlet_pressure_pa"
                   << ',' << id << ".extraction_steam_mass_flow_kg_s"
                   << ',' << id << ".extraction_steam_vapor_mass_fraction"
                   << ',' << id << ".extraction_steam_temperature_k"
                   << ',' << id << ".drain_outlet_pressure_pa"
                   << ',' << id << ".drain_mass_flow_kg_s"
                   << ',' << id << ".drain_enthalpy_j_kg"
                   << ',' << id << ".drain_temperature_k"
                   << ',' << id << ".drain_vapor_mass_fraction"
                   << ',' << id << ".feedwater_inlet_mass_flow_kg_s"
                   << ',' << id << ".feedwater_outlet_mass_flow_kg_s"
                   << ',' << id << ".feedwater_inlet_enthalpy_j_kg"
                   << ',' << id << ".feedwater_outlet_enthalpy_j_kg"
                   << ',' << id << ".feedwater_inlet_temperature_k"
                   << ',' << id << ".feedwater_outlet_temperature_k"
                   << ',' << id << ".feedwater_outlet_liquid_mass_fraction"
                   << ',' << id << ".heat_transfer_w"
                   << ',' << id << ".terminal_temperature_difference_k"
                   << ',' << id << ".steam_capacity_mass_flow_kg_s"
                   << ',' << id << ".feedwater_capacity_mass_flow_kg_s"
                   << ',' << id << ".steam_capacity_residual_kg_s"
                   << ',' << id << ".steam_mass_balance_residual_kg_s"
                   << ',' << id << ".feedwater_capacity_residual_kg_s"
                   << ',' << id << ".feedwater_mass_balance_residual_kg_s"
                   << ',' << id << ".total_mass_balance_residual_kg_s"
                   << ',' << id << ".total_energy_balance_residual_w"
                   << ',' << id << ".dynamic_shell_enabled"
                   << ',' << id << ".shell_pressure_pa"
                   << ',' << id << ".shell_saturation_temperature_k"
                   << ',' << id << ".drain_liquid_level_m"
                   << ',' << id << ".drain_liquid_level_fraction"
                   << ',' << id << ".shell_liquid_mass_kg"
                   << ',' << id << ".shell_vapor_mass_kg"
                   << ',' << id << ".shell_total_fluid_mass_kg"
                   << ',' << id << ".shell_total_internal_energy_j"
                   << ',' << id << ".shell_total_mass_storage_rate_kg_s"
                   << ',' << id << ".shell_total_energy_storage_rate_w"
                   << ',' << id << ".shell_liquid_enthalpy_j_kg"
                   << ',' << id << ".shell_vapor_enthalpy_j_kg"
                   << ',' << id << ".condensation_mass_flow_kg_s"
                   << ',' << id << ".drain_valve_opening"
                   << ',' << id << ".drain_capacity_mass_flow_kg_s";
        } else if (type == "centrifugal_pump_v1") {
            stream << ',' << id << ".total_mass_flow_kg_s"
                   << ',' << id << ".volume_flow_m3_s"
                   << ',' << id << ".operating_quadrant"
                   << ',' << id << ".inlet_pressure_pa"
                   << ',' << id << ".outlet_pressure_pa"
                   << ',' << id << ".uncavitated_head_m"
                   << ',' << id << ".developed_head_m"
                   << ',' << id << ".pump_pressure_rise_pa"
                   << ',' << id << ".head_residual_pa"
                   << ',' << id << ".shaft_speed_rad_s"
                   << ',' << id << ".shaft_speed_rpm"
                   << ',' << id << ".transmitted_torque_nm"
                   << ',' << id << ".hydraulic_efficiency"
                   << ',' << id << ".outlet_liquid_enthalpy_j_kg"
                   << ',' << id << ".hydraulic_power_w"
                   << ',' << id << ".fluid_energy_power_w"
                   << ',' << id << ".shaft_power_w"
                   << ',' << id << ".efficiency_loss_w"
                   << ',' << id << ".power_residual_w"
                   << ',' << id << ".inlet_liquid_mass_fraction"
                   << ',' << id << ".outlet_liquid_mass_fraction"
                   << ',' << id << ".inlet_vapor_pressure_pa"
                   << ',' << id << ".available_npsh_m"
                   << ',' << id << ".required_npsh_m"
                   << ',' << id << ".cavitation_head_factor"
                   << ',' << id << ".cavitation_active"
                   << ',' << id << ".shaft_fluid_power_residual_w"
                   << ',' << id << ".inlet_liquid_enthalpy_flow_w"
                   << ',' << id << ".outlet_liquid_enthalpy_flow_w"
                   << ',' << id << ".energy_conversion_valid";
        } else if (type == "once_through_steam_generator_v1") {
            const std::size_t segments =
                (compiled.network.equation_blocks[block]
                     ->descriptor().variables.size() - 2U) / 5U;
            stream << ',' << id << ".segment_count"
                   << ',' << id << ".counter_current"
                   << ',' << id << ".primary_mass_flow_kg_s"
                   << ',' << id << ".feedwater_mass_flow_kg_s"
                   << ',' << id << ".steam_mass_flow_kg_s"
                   << ',' << id << ".primary_pressure_drop_pa"
                   << ',' << id << ".secondary_pressure_drop_pa"
                   << ',' << id << ".primary_inlet_enthalpy_j_kg"
                   << ',' << id << ".primary_outlet_enthalpy_j_kg"
                   << ',' << id << ".feedwater_enthalpy_j_kg"
                   << ',' << id << ".steam_enthalpy_j_kg"
                   << ',' << id << ".primary_inlet_temperature_k"
                   << ',' << id << ".primary_outlet_temperature_k"
                   << ',' << id << ".feedwater_temperature_k"
                   << ',' << id << ".steam_temperature_k"
                   << ',' << id << ".steam_vapor_mass_fraction"
                   << ',' << id << ".steam_void_fraction"
                   << ',' << id << ".primary_to_wall_heat_w"
                   << ',' << id << ".wall_to_secondary_heat_w"
                   << ',' << id
                   << ".secondary_effective_conductance_w_k"
                   << ',' << id << ".primary_effective_conductance_w_k"
                   << ',' << id << ".overall_effective_conductance_w_k"
                   << ',' << id
                   << ".primary_average_heat_transfer_coefficient_w_m2_k"
                   << ',' << id
                   << ".secondary_average_heat_transfer_coefficient_w_m2_k"
                   << ',' << id
                   << ".minimum_secondary_heat_transfer_multiplier"
                   << ',' << id
                   << ".maximum_secondary_heat_transfer_multiplier"
                   << ',' << id << ".wall_energy_storage_rate_w"
                   << ',' << id << ".feedwater_preheat_heat_w"
                   << ',' << id << ".evaporation_heat_w"
                   << ',' << id << ".superheater_heat_w"
                   << ',' << id << ".secondary_mass_balance_residual_kg_s"
                   << ',' << id << ".secondary_energy_balance_residual_w"
                   << ',' << id << ".heat_balance_residual_w"
                   << ',' << id << ".minimum_wall_temperature_k"
                   << ',' << id << ".maximum_wall_temperature_k"
                   << ',' << id << ".wall_heat_capacity_j_k";
            for (std::size_t segment = 0U; segment < segments; ++segment) {
                const std::string prefix =
                    id + ".secondary_segment_" +
                    std::to_string(segment + 1U);
                stream << ',' << prefix << ".pressure_pa"
                       << ',' << prefix << ".enthalpy_j_kg"
                       << ',' << prefix << ".temperature_k"
                       << ',' << prefix << ".vapor_mass_fraction"
                       << ',' << prefix << ".void_fraction"
                       << ',' << prefix << ".working_fluid_mass_kg"
                       << ',' << prefix << ".wall_to_fluid_heat_w"
                       << ',' << prefix << ".heat_transfer_multiplier";
            }
            for (std::size_t segment = 0U; segment < segments; ++segment) {
                const std::string prefix =
                    id + ".primary_segment_" +
                    std::to_string(segment + 1U);
                stream << ',' << prefix << ".outlet_enthalpy_j_kg"
                       << ',' << prefix << ".fluid_to_wall_heat_w"
                       << ',' << prefix << ".wall_temperature_k";
            }
        } else if (type == "two_stream_heat_exchanger_v1" ||
                   type == "drain_cooler_v1" ||
                   type == "multi_medium_recuperator_v1" ||
                   type == "multi_medium_heat_exchanger_v1") {
            stream << ',' << id << ".segment_count"
                   << ',' << id << ".counter_current"
                   << ',' << id << ".hot_mass_flow_kg_s"
                   << ',' << id << ".cold_mass_flow_kg_s"
                   << ',' << id << ".hot_pressure_drop_pa"
                   << ',' << id << ".cold_pressure_drop_pa"
                   << ',' << id << ".hot_inlet_enthalpy_j_kg"
                   << ',' << id << ".hot_outlet_enthalpy_j_kg"
                   << ',' << id << ".cold_inlet_enthalpy_j_kg"
                   << ',' << id << ".cold_outlet_enthalpy_j_kg"
                   << ',' << id << ".hot_inlet_temperature_k"
                   << ',' << id << ".hot_outlet_temperature_k"
                   << ',' << id << ".cold_inlet_temperature_k"
                   << ',' << id << ".cold_outlet_temperature_k"
                   << ',' << id << ".hot_side_heat_transfer_w"
                   << ',' << id << ".cold_side_heat_transfer_w"
                   << ',' << id << ".wall_energy_storage_rate_w"
                   << ',' << id << ".heat_balance_residual_w"
                   << ',' << id << ".minimum_wall_temperature_k"
                   << ',' << id << ".maximum_wall_temperature_k"
                   << ',' << id << ".hot_side_conductance_w_k"
                   << ',' << id << ".cold_side_conductance_w_k"
                   << ',' << id << ".overall_effective_conductance_w_k"
                   << ',' << id
                   << ".hot_average_heat_transfer_coefficient_w_m2_k"
                   << ',' << id
                   << ".cold_average_heat_transfer_coefficient_w_m2_k"
                   << ',' << id << ".hot_average_reynolds_number"
                   << ',' << id << ".cold_average_reynolds_number"
                   << ',' << id << ".hot_average_prandtl_number"
                   << ',' << id << ".cold_average_prandtl_number"
                   << ',' << id << ".hot_average_nusselt_number"
                   << ',' << id << ".cold_average_nusselt_number"
                   << ',' << id << ".wall_heat_capacity_j_k";
        } else if (type == "shell_and_tube_surface_condenser_v1") {
            stream << ',' << id << ".tube_pass_count"
                   << ',' << id << ".segments_per_pass"
                   << ',' << id << ".shell_pressure_pa"
                   << ',' << id << ".steam_partial_pressure_pa"
                   << ',' << id << ".noncondensable_partial_pressure_pa"
                   << ',' << id << ".noncondensable_gas_mass_kg"
                   << ',' << id << ".noncondensable_pressure_fraction"
                   << ',' << id
                   << ".noncondensable_heat_transfer_multiplier"
                   << ',' << id
                   << ".noncondensable_ingress_mass_flow_kg_s"
                   << ',' << id
                   << ".noncondensable_extraction_mass_flow_kg_s"
                   << ',' << id << ".saturation_temperature_k"
                   << ',' << id << ".hotwell_liquid_mass_kg"
                   << ',' << id << ".hotwell_level_m"
                   << ',' << id << ".shell_vapor_mass_kg"
                   << ',' << id << ".steam_mass_flow_kg_s"
                   << ',' << id << ".condensate_mass_flow_kg_s"
                   << ',' << id << ".cooling_water_mass_flow_kg_s"
                   << ',' << id << ".steam_pressure_drop_pa"
                   << ',' << id << ".condensate_pressure_drop_pa"
                   << ',' << id << ".cooling_water_pressure_drop_pa"
                   << ',' << id << ".inlet_steam_enthalpy_j_kg"
                   << ',' << id << ".condensate_enthalpy_j_kg"
                   << ',' << id << ".cooling_water_inlet_enthalpy_j_kg"
                   << ',' << id << ".cooling_water_outlet_enthalpy_j_kg"
                   << ',' << id << ".cooling_water_inlet_temperature_k"
                   << ',' << id << ".cooling_water_outlet_temperature_k"
                   << ',' << id << ".shell_to_wall_heat_w"
                   << ',' << id << ".steam_side_effective_conductance_w_k"
                   << ',' << id
                   << ".cooling_water_side_effective_conductance_w_k"
                   << ',' << id << ".overall_effective_conductance_w_k"
                   << ',' << id
                   << ".steam_side_average_heat_transfer_coefficient_w_m2_k"
                   << ',' << id
                   << ".cooling_water_side_average_heat_transfer_coefficient_w_m2_k"
                   << ',' << id
                   << ".minimum_steam_side_heat_transfer_multiplier"
                   << ',' << id
                   << ".maximum_steam_side_heat_transfer_multiplier"
                   << ',' << id
                   << ".minimum_cooling_water_side_heat_transfer_multiplier"
                   << ',' << id
                   << ".maximum_cooling_water_side_heat_transfer_multiplier"
                   << ',' << id
                   << ".cooling_water_side_average_reynolds_number"
                   << ',' << id
                   << ".cooling_water_side_average_prandtl_number"
                   << ',' << id
                   << ".cooling_water_side_average_nusselt_number"
                   << ',' << id << ".wall_to_cooling_water_heat_w"
                   << ',' << id << ".wall_energy_storage_rate_w"
                   << ',' << id << ".condensation_rate_kg_s"
                   << ',' << id << ".shell_mass_balance_residual_kg_s"
                   << ',' << id << ".shell_energy_balance_residual_w"
                   << ',' << id
                   << ".noncondensable_mass_balance_residual_kg_s"
                   << ',' << id << ".minimum_wall_temperature_k"
                   << ',' << id << ".maximum_wall_temperature_k"
                   << ',' << id << ".wall_heat_capacity_j_k";
        } else if (type == "steam_jet_air_ejector_v1" ||
                   type == "liquid_ring_vacuum_pump_v1") {
            stream << ',' << id << ".running_command"
                   << ',' << id
                   << ".suction_noncondensable_partial_pressure_pa"
                   << ',' << id << ".available_extraction_capacity_kg_s"
                   << ',' << id << ".extraction_mass_flow_kg_s"
                   << ',' << id << ".capacity_residual_kg_s"
                   << ',' << id << ".motive_steam_pressure_pa"
                   << ',' << id << ".motive_steam_capacity_multiplier"
                   << ',' << id << ".motive_steam_mass_flow_kg_s"
                   << ',' << id << ".motive_steam_specific_enthalpy_j_kg"
                   << ',' << id << ".condensate_return_mass_flow_kg_s"
                   << ',' << id
                   << ".condensate_return_specific_enthalpy_j_kg"
                   << ',' << id << ".ejector_heat_rejection_w"
                   << ',' << id << ".electrical_power_w"
                   << ',' << id << ".seal_water_mass_flow_kg_s";
        } else if (type ==
                   "pwr_u_tube_natural_circulation_steam_generator_v1") {
            stream << ',' << id << ".primary_segment_count"
                   << ',' << id << ".secondary_riser_segment_count"
                   << ',' << id << ".secondary_pressure_pa"
                   << ',' << id << ".saturation_temperature_k"
                   << ',' << id << ".secondary_liquid_mass_kg"
                   << ',' << id << ".secondary_vapor_mass_kg"
                   << ',' << id << ".secondary_total_working_fluid_mass_kg"
                   << ',' << id << ".preheater_liquid_mass_kg"
                   << ',' << id << ".preheater_liquid_enthalpy_j_kg"
                   << ',' << id << ".preheater_liquid_temperature_k"
                   << ',' << id << ".preheater_to_downcomer_mass_flow_kg_s"
                   << ',' << id << ".separator_liquid_mass_kg"
                   << ',' << id << ".separator_liquid_enthalpy_j_kg"
                   << ',' << id << ".separator_liquid_temperature_k"
                   << ',' << id
                   << ".riser_to_separator_liquid_mass_flow_kg_s"
                   << ',' << id
                   << ".separator_to_downcomer_liquid_mass_flow_kg_s"
                   << ',' << id << ".downcomer_liquid_mass_kg"
                   << ',' << id << ".downcomer_liquid_enthalpy_j_kg"
                   << ',' << id << ".downcomer_liquid_temperature_k"
                   << ',' << id << ".downcomer_liquid_density_kg_m3"
                   << ',' << id << ".downcomer_to_boiling_mass_flow_kg_s"
                   << ',' << id << ".separator_vapor_pressure_pa"
                   << ',' << id << ".separator_vapor_mass_kg"
                   << ',' << id << ".separator_vapor_enthalpy_j_kg"
                   << ',' << id << ".separator_vapor_temperature_k"
                   << ',' << id
                   << ".riser_to_separator_vapor_mass_flow_kg_s"
                   << ',' << id << ".true_level_m"
                   << ',' << id << ".indicated_level_m"
                   << ',' << id << ".primary_mass_flow_kg_s"
                   << ',' << id << ".feedwater_mass_flow_kg_s"
                   << ',' << id << ".steam_mass_flow_kg_s"
                   << ',' << id << ".blowdown_mass_flow_kg_s"
                   << ',' << id << ".circulation_mass_flow_kg_s"
                   << ',' << id << ".riser_void_fraction"
                   << ',' << id << ".minimum_riser_segment_void_fraction"
                   << ',' << id << ".maximum_riser_segment_void_fraction"
                   << ',' << id << ".riser_slip_ratio"
                   << ',' << id << ".riser_equilibrium_void_fraction"
                   << ',' << id << ".riser_outlet_quality"
                   << ',' << id << ".separator_liquid_removal_efficiency"
                   << ',' << id
                   << ".separator_equilibrium_vapor_mass_fraction"
                   << ',' << id << ".steam_vapor_mass_fraction"
                   << ',' << id << ".steam_liquid_carryover_mass_flow_kg_s"
                   << ',' << id << ".circulation_driving_head_pa"
                   << ',' << id << ".downcomer_static_head_pa"
                   << ',' << id << ".riser_static_head_pa"
                   << ',' << id << ".downcomer_pressure_drop_pa"
                   << ',' << id << ".lower_plenum_pressure_drop_pa"
                   << ',' << id << ".riser_pressure_drop_pa"
                   << ',' << id << ".circulation_friction_pressure_drop_pa"
                   << ',' << id << ".circulation_inertia_pressure_pa"
                   << ',' << id
                   << ".circulation_pressure_balance_residual_pa"
                   << ',' << id << ".downcomer_reynolds_number"
                   << ',' << id << ".downcomer_darcy_friction_factor"
                   << ',' << id << ".riser_reynolds_number"
                   << ',' << id << ".riser_darcy_friction_factor"
                   << ',' << id << ".primary_pressure_drop_pa"
                   << ',' << id << ".feedwater_pressure_drop_pa"
                   << ',' << id << ".steam_pressure_drop_pa"
                   << ',' << id << ".blowdown_pressure_drop_pa"
                   << ',' << id << ".primary_inlet_enthalpy_j_kg"
                   << ',' << id << ".primary_outlet_enthalpy_j_kg"
                   << ',' << id << ".feedwater_enthalpy_j_kg"
                   << ',' << id << ".steam_enthalpy_j_kg"
                   << ',' << id << ".blowdown_enthalpy_j_kg"
                   << ',' << id << ".primary_inlet_temperature_k"
                   << ',' << id << ".primary_outlet_temperature_k"
                   << ',' << id << ".primary_to_wall_heat_w"
                   << ',' << id << ".wall_to_secondary_heat_w"
                   << ',' << id << ".preheater_heat_w"
                   << ',' << id << ".boiling_region_heat_w"
                   << ',' << id << ".boiling_effective_conductance_w_k"
                   << ',' << id << ".secondary_effective_conductance_w_k"
                   << ',' << id << ".primary_effective_conductance_w_k"
                   << ',' << id << ".overall_effective_conductance_w_k"
                   << ',' << id
                   << ".primary_average_heat_transfer_coefficient_w_m2_k"
                   << ',' << id
                   << ".secondary_average_heat_transfer_coefficient_w_m2_k"
                   << ',' << id
                   << ".minimum_boiling_heat_transfer_multiplier"
                   << ',' << id
                   << ".maximum_boiling_heat_transfer_multiplier"
                   << ',' << id << ".wall_energy_storage_rate_w"
                   << ',' << id << ".evaporation_heat_w"
                   << ',' << id << ".evaporation_rate_kg_s"
                   << ',' << id << ".secondary_mass_balance_residual_kg_s"
                   << ',' << id << ".secondary_energy_balance_residual_w"
                   << ',' << id << ".preheater_mass_balance_residual_kg_s"
                   << ',' << id << ".preheater_energy_balance_residual_w"
                   << ',' << id << ".separator_mass_balance_residual_kg_s"
                   << ',' << id << ".separator_energy_balance_residual_w"
                   << ',' << id << ".downcomer_mass_balance_residual_kg_s"
                   << ',' << id << ".downcomer_energy_balance_residual_w"
                   << ',' << id
                   << ".separator_vapor_mass_balance_residual_kg_s"
                   << ',' << id
                   << ".separator_vapor_energy_balance_residual_w"
                   << ',' << id
                   << ".separator_carryover_response_residual"
                   << ',' << id << ".heat_balance_residual_w"
                   << ',' << id << ".minimum_wall_temperature_k"
                   << ',' << id << ".maximum_wall_temperature_k"
                   << ',' << id << ".wall_heat_capacity_j_k";
        } else {
            throw std::invalid_argument(
                "engineering output does not support this device type");
        }
    }
    stream << '\n';
}

std::string make_engineering_header(
    const pts::model::CompiledNetwork& compiled) {
    std::ostringstream stream;
    write_engineering_header(stream, compiled);
    return stream.str();
}

void write_engineering_row(
    std::ostream& stream,
    const double time_s,
    const pts::model::EngineeringResultFrame& frame) {
    stream << time_s << ",35";
    for (const pts::model::EngineeringNodeResult& node : frame.nodes) {
        stream << ',' << node.pressure_pa
               << ',' << node.vapor_volume_fraction
               << ',' << node.vapor_mass_fraction
               << ',' << node.vapor_present
               << ',' << node.liquid_present
               << ',' << node.saturation_temperature_k
               << ',' << node.vapor_temperature_k
               << ',' << node.liquid_temperature_k
               << ',' << node.vapor_superheat_k
               << ',' << node.liquid_subcooling_k
               << ',' << node.phase_temperature_difference_k
               << ',' << node.vapor_density_kg_m3
               << ',' << node.liquid_density_kg_m3
               << ',' << node.mixture_density_kg_m3
               << ',' << node.vapor_mass_kg
               << ',' << node.liquid_mass_kg
               << ',' << node.total_mass_kg
               << ',' << node.mixture_specific_enthalpy_j_kg;
    }
    for (const pts::model::EngineeringFlowResult& flow : frame.flows) {
        stream << ',' << flow.total_mass_flow_kg_s
               << ',' << flow.vapor_mass_flow_kg_s
               << ',' << flow.liquid_mass_flow_kg_s
               << ',' << flow.mass_flux_kg_m2_s
               << ',' << flow.mixture_volumetric_flux_m_s
               << ',' << flow.vapor_velocity_m_s
               << ',' << flow.liquid_velocity_m_s
               << ',' << flow.mixture_density_kg_m3
               << ',' << flow.mixture_dynamic_viscosity_pa_s
               << ',' << flow.reynolds_number
               << ',' << flow.darcy_friction_factor
               << ',' << flow.endpoint_pressure_difference_pa
               << ',' << flow.friction_local_pressure_loss_pa
               << ',' << flow.gravity_pressure_pa
               << ',' << flow.outer_cycle_inertia_pressure_pa
               << ',' << flow.modeled_pressure_difference_pa
               << ',' << flow.outer_momentum_balance_residual_pa
               << ',' << flow.distribution_parameter
               << ',' << flow.drift_velocity_m_s
               << ',' << flow.vapor_enthalpy_flow_w
               << ',' << flow.liquid_enthalpy_flow_w;
    }
    for (const pts::model::EngineeringWallResult& wall : frame.walls) {
        stream << ',' << wall.temperature_k
               << ',' << wall.wall_to_vapor_heat_w
               << ',' << wall.wall_to_liquid_heat_w
               << ',' << wall.wall_to_fluid_heat_w
               << ',' << wall.stored_thermal_energy_j;
    }
    for (const pts::model::EngineeringDeviceResult& device : frame.devices) {
        if (device.kind ==
            pts::model::EngineeringDeviceKind::actuated_regulating_valve) {
            stream << ',' << device.opening
                   << ',' << device.inherent_relative_flow_coefficient
                   << ',' << device.effective_relative_flow_coefficient
                   << ',' << device.local_loss_coefficient
                   << ',' << device.leakage_limited;
        } else if (device.kind ==
                   pts::model::EngineeringDeviceKind::check_valve) {
            stream << ',' << device.check_valve_open
                   << ',' << device.switch_count
                   << ',' << device.endpoint_pressure_difference_pa
                   << ',' << device.active_relative_flow_coefficient
                   << ',' << device.local_loss_coefficient
                   << ',' << device.opening_differential_pressure_pa
                   << ',' << device.closing_differential_pressure_pa
                   << ',' << device.water_hammer_pressure_pa
                   << ',' << device.estimated_upstream_peak_pressure_pa
                   << ',' << device.estimated_downstream_minimum_pressure_pa
                   << ',' << device.closure_reverse_velocity_m_s;
        } else if (device.kind ==
                   pts::model::EngineeringDeviceKind::
                       double_inertia_torsional_shaft) {
            stream << ',' << device.driver_speed_rad_s
                   << ',' << device.load_speed_rad_s
                   << ',' << device.driver_speed_rpm
                   << ',' << device.load_speed_rpm
                   << ',' << device.relative_angle_rad
                   << ',' << device.speed_difference_rad_s
                   << ',' << device.transmitted_torque_nm
                   << ',' << device.elastic_energy_j
                   << ',' << device.damping_loss_w
                   << ',' << device.driver_side_transmitted_power_w
                   << ',' << device.load_side_transmitted_power_w
                   << ',' << device.brake_commanded
                   << ',' << device.brake_locked
                   << ',' << device.brake_engagement_speed_rpm
                   << ',' << device.maximum_brake_torque_nm
                   << ',' << device.driver_brake_reaction_torque_nm
                   << ',' << device.load_brake_reaction_torque_nm
                   << ',' << device.brake_reaction_power_w;
            if (device.has_resistive_generator) for (double value:device.generator_electrical) stream << ',' << value;
        } else if (device.kind == model::EngineeringDeviceKind::electrical_machine) {
            for (double value:device.electrical_machine) stream << ',' << value;
        } else if (device.kind ==
                   pts::model::EngineeringDeviceKind::ideal_shaft_connection) {
            stream << ',' << device.from_speed_rad_s
                   << ',' << device.to_speed_rad_s
                   << ',' << device.speed_mismatch_rad_s
                   << ',' << device.transmitted_torque_nm
                   << ',' << device.from_equation_torque_nm
                   << ',' << device.to_equation_torque_nm
                   << ',' << device.from_side_power_w
                   << ',' << device.to_side_power_w
                   << ',' << device.connection_power_balance_w;
        } else if (device.kind == pts::model::EngineeringDeviceKind::
                       single_phase_compressible_control_volume ||
                   device.kind ==
                       pts::model::EngineeringDeviceKind::electric_heater || device.kind==pts::model::EngineeringDeviceKind::single_phase_heat_receiver) {
            stream << ',' << device.compressible_pressure_pa
                   << ',' << device.compressible_specific_enthalpy_j_kg
                   << ',' << device.compressible_temperature_k
                   << ',' << device.compressible_density_kg_m3
                   << ',' << device.
                        compressible_specific_internal_energy_j_kg
                   << ',' << device.compressible_stored_mass_kg
                   << ',' << device.compressible_stored_internal_energy_j;
            if(device.kind!=pts::model::EngineeringDeviceKind::single_phase_heat_receiver) stream << ',' << device.compressible_external_heat_w;
            stream << ',' << device.compressible_mass_storage_rate_kg_s
                   << ',' << device.
                        compressible_internal_energy_storage_rate_w;
            if (device.kind ==
                pts::model::EngineeringDeviceKind::electric_heater || device.kind==pts::model::EngineeringDeviceKind::single_phase_heat_receiver) {
                stream << ',' << (device.kind==pts::model::EngineeringDeviceKind::electric_heater ? device.electric_heater_useful_electrical_power_w : device.heat_receiver_structure_heat_input_w)
                       << ',' << device.
                            electric_heater_structure_temperature_k
                       << ',' << device.
                            electric_heater_structure_heat_capacity_j_k
                       << ',' << device.
                            electric_heater_structure_to_fluid_conductance_w_k
                       << ',' << device.
                            electric_heater_characteristic_mass_flow_kg_s
                       << ',' << device.
                            electric_heater_heat_transfer_conductance_multiplier
                       << ',' << device.
                            electric_heater_actual_structure_to_fluid_conductance_w_k
                       << ',' << device.electric_heater_reynolds_number
                       << ',' << device.electric_heater_prandtl_number
                       << ',' << device.electric_heater_nusselt_number
                       << ',' << device.
                            electric_heater_structure_to_fluid_heat_w
                       << ',' << device.
                            electric_heater_structure_stored_thermal_energy_j
                       << ',' << device.
                            electric_heater_structure_energy_storage_rate_w
                       << ',' << device.
                            electric_heater_thermal_balance_residual_w;
            }
        } else if(device.kind==pts::model::EngineeringDeviceKind::lumped_thermal) {
            for(const auto value:device.lumped_state) stream << ',' << value;
        } else if (device.kind == pts::model::EngineeringDeviceKind::
                       single_phase_compressible_flow_connection) {
            stream << ',' << device.compressible_mass_flow_kg_s
                   << ',' << device.
                        compressible_upwind_specific_enthalpy_j_kg
                   << ',' << device.compressible_enthalpy_flow_w
                   << ',' << device.compressible_from_pressure_pa
                   << ',' << device.compressible_to_pressure_pa
                   << ',' << device.compressible_from_temperature_k
                   << ',' << device.compressible_to_temperature_k
                   << ',' << device.
                        compressible_endpoint_pressure_difference_pa
                   << ',' << device.
                        compressible_linear_resistance_pressure_loss_pa
                   << ',' << device.
                        compressible_outer_cycle_inertia_pressure_pa
                   << ',' << device.
                        compressible_momentum_balance_residual_pa;
            stream << ',' << device.opening << ',' << device.compressible_valve_pressure_loss_pa;
        } else if (device.kind == pts::model::EngineeringDeviceKind::
                       compressible_gas_compressor) {
            stream << ',' << device.total_mass_flow_kg_s
                   << ',' << device.inlet_pressure_pa
                   << ',' << device.outlet_pressure_pa
                   << ',' << device.compressor_pressure_ratio
                   << ',' << device.shaft_speed_rpm
                   << ',' << device.transmitted_torque_nm
                   << ',' << device.compressor_corrected_speed_ratio
                   << ',' << device.compressor_corrected_mass_flow_ratio
                   << ',' << device.isentropic_efficiency
                   << ',' << device.mechanical_efficiency
                   << ',' << device.compressor_isentropic_specific_work_j_kg
                   << ',' << device.compressor_actual_specific_work_j_kg
                   << ',' << device.compressor_outlet_enthalpy_j_kg
                   << ',' << device.fluid_power_w
                   << ',' << device.compressor_required_shaft_power_w
                   << ',' << device.shaft_power_w
                   << ',' << device.mechanical_loss_w
                   << ',' << device.compressor_pressure_ratio_residual_pa
                   << ',' << device.power_residual_w;
        } else if (device.kind == pts::model::EngineeringDeviceKind::
                       compressible_gas_turbine) {
            stream << ',' << device.total_mass_flow_kg_s
                   << ',' << device.inlet_pressure_pa
                   << ',' << device.outlet_pressure_pa
                   << ',' << device.expansion_pressure_ratio
                   << ',' << device.shaft_speed_rpm
                   << ',' << device.transmitted_torque_nm
                   << ',' << device.gas_turbine_corrected_speed_ratio
                   << ',' << device.gas_turbine_corrected_mass_flow_ratio
                   << ',' << device.isentropic_efficiency
                   << ',' << device.mechanical_efficiency
                   << ',' << device.isentropic_enthalpy_drop_j_kg
                   << ',' << device.actual_enthalpy_drop_j_kg
                   << ',' << device.exhaust_enthalpy_j_kg
                   << ',' << device.fluid_power_w
                   << ',' << device.gas_turbine_delivered_shaft_power_w
                   << ',' << device.shaft_power_w
                   << ',' << device.mechanical_loss_w
                   << ',' << device.gas_turbine_pressure_ratio_residual_pa
                   << ',' << device.power_residual_w;
        } else if (device.kind == pts::model::EngineeringDeviceKind::immersed_reboiler) {
            for(const double value:device.reboiler_output) stream << ',' << value;
        } else if (device.kind ==
                   pts::model::EngineeringDeviceKind::two_phase_control_volume) {
            stream << ',' << device.pressure_pa
                   << ',' << device.vapor_volume_fraction
                   << ',' << device.vapor_mass_fraction
                   << ',' << device.phase_mode
                   << ',' << device.vapor_present
                   << ',' << device.liquid_present
                   << ',' << device.vapor_wall_heat_w
                   << ',' << device.liquid_wall_heat_w
                   << ',' << device.wall_heat_w
                   << ',' << device.vapor_enthalpy_j_kg
                   << ',' << device.liquid_enthalpy_j_kg
                   << ',' << device.vapor_temperature_k
                   << ',' << device.liquid_temperature_k
                   << ',' << device.vapor_density_kg_m3
                   << ',' << device.liquid_density_kg_m3
                   << ',' << device.vapor_mass_kg
                   << ',' << device.liquid_mass_kg
                   << ',' << device.total_mass_kg
                   << ',' << device.vapor_internal_energy_j
                   << ',' << device.liquid_internal_energy_j
                   << ',' << device.total_internal_energy_j;
        } else if (device.kind ==
                   pts::model::EngineeringDeviceKind::surge_tank) {
            stream << ',' << device.surge_tank_cover_gas_pressure_pa
                   << ',' << device.surge_tank_liquid_level_m
                   << ',' << device.surge_tank_liquid_volume_m3
                   << ',' << device.surge_tank_cover_gas_volume_m3
                   << ',' << device.surge_tank_liquid_mass_kg
                   << ',' << device.surge_tank_liquid_temperature_k
                   << ',' << device.surge_tank_liquid_enthalpy_j_kg
                   << ',' << device.surge_tank_liquid_density_kg_m3
                   << ',' << device.surge_tank_liquid_internal_energy_j
                   << ','
                   << device.surge_tank_liquid_mass_storage_rate_kg_s
                   << ','
                   << device.surge_tank_liquid_energy_storage_rate_w
                   << ','
                   << device.surge_tank_cover_gas_compression_power_w
                   << ','
                   << device.surge_tank_cover_gas_law_residual_pa
                   << ','
                   << device.surge_tank_minimum_port_pressure_pa
                   << ','
                   << device.surge_tank_maximum_port_pressure_pa;
        } else if (device.kind ==
                   pts::model::EngineeringDeviceKind::deaerator) {
            stream << ',' << device.deaerator_pressure_pa
                   << ',' << device.deaerator_saturation_temperature_k
                   << ',' << device.deaerator_liquid_temperature_k
                   << ',' << device.deaerator_liquid_level_m
                   << ',' << device.deaerator_liquid_level_fraction
                   << ',' << device.deaerator_liquid_volume_m3
                   << ',' << device.deaerator_steam_volume_m3
                   << ',' << device.deaerator_liquid_mass_kg
                   << ',' << device.deaerator_steam_mass_kg
                   << ',' << device.deaerator_total_fluid_mass_kg
                   << ',' << device.deaerator_total_internal_energy_j
                   << ',' << device.deaerator_total_mass_storage_rate_kg_s
                   << ',' << device.deaerator_total_energy_storage_rate_w
                   << ',' << device.deaerator_liquid_mass_storage_rate_kg_s
                   << ',' << device.deaerator_steam_mass_storage_rate_kg_s
                   << ',' << device.deaerator_liquid_energy_storage_rate_w
                   << ',' << device.deaerator_steam_energy_storage_rate_w
                   << ',' << device.deaerator_phase_change_mass_flow_kg_s
                   << ',' << device.deaerator_direct_contact_heat_transfer_w
                   << ',' << device.deaerator_liquid_enthalpy_j_kg
                   << ',' << device.deaerator_vapor_enthalpy_j_kg
                   << ','
                   << device
                          .deaerator_equilibrium_liquid_enthalpy_residual_j_kg
                   << ','
                   << device
                          .deaerator_equilibrium_vapor_enthalpy_residual_j_kg;
            if (device.deaerator_outlet_hydrostatic_enabled) {
                stream << ',' << device.deaerator_liquid_outlet_pressure_pa
                       << ',' << device.deaerator_hydrostatic_pressure_pa;
            }
        } else if (device.kind ==
                   pts::model::EngineeringDeviceKind::
                       two_phase_flow_connection) {
            stream << ',' << device.opening
                   << ',' << device.effective_relative_flow_coefficient
                   << ',' << device.local_loss_coefficient
                   << ',' << device.total_mass_flow_kg_s
                   << ',' << device.vapor_mass_flow_kg_s
                   << ',' << device.liquid_mass_flow_kg_s
                   << ',' << device.mass_flux_kg_m2_s
                   << ',' << device.mixture_volumetric_flux_m_s
                   << ',' << device.vapor_velocity_m_s
                   << ',' << device.liquid_velocity_m_s
                   << ',' << device.mixture_density_kg_m3
                   << ',' << device.mixture_dynamic_viscosity_pa_s
                   << ',' << device.reynolds_number
                   << ',' << device.darcy_friction_factor
                   << ',' << device.endpoint_pressure_difference_pa
                   << ',' << device.friction_local_pressure_loss_pa
                   << ',' << device.gravity_pressure_pa
                   << ',' << device.outer_cycle_inertia_pressure_pa
                   << ',' << device.modeled_pressure_difference_pa
                   << ',' << device.outer_momentum_balance_residual_pa
                   << ',' << device.distribution_parameter
                   << ',' << device.drift_velocity_m_s
                   << ',' << device.vapor_enthalpy_flow_w
                   << ',' << device.liquid_enthalpy_flow_w;
        } else if (device.kind ==
                   pts::model::EngineeringDeviceKind::thermal_capacitance) {
            stream << ',' << device.temperature_k
                   << ',' << device.stored_thermal_energy_j;
        } else if (device.kind ==
                   pts::model::EngineeringDeviceKind::finite_thermal_connection) {
            stream << ',' << device.from_temperature_k
                   << ',' << device.to_temperature_k
                   << ',' << device.temperature_difference_k
                   << ',' << device.heat_flow_w
                   << ',' << device.constitutive_residual_w
                   << ',' << device.conductance_w_k;
        } else if (device.kind ==
                   pts::model::EngineeringDeviceKind::
                       steam_turbine_stage_group) {
            stream << ',' << device.admission_fraction
                   << ',' << device.total_mass_flow_kg_s
                   << ',' << device.capacity_mass_flow_kg_s
                   << ',' << device.inlet_pressure_pa
                   << ',' << device.outlet_pressure_pa
                   << ',' << device.expansion_pressure_ratio
                   << ',' << device.shaft_speed_rad_s
                   << ',' << device.shaft_speed_rpm
                   << ',' << device.transmitted_torque_nm
                   << ',' << device.isentropic_enthalpy_drop_j_kg
                   << ',' << device.actual_enthalpy_drop_j_kg
                   << ',' << device.exhaust_enthalpy_j_kg
                   << ',' << device.isentropic_efficiency
                   << ',' << device.effective_isentropic_efficiency
                   << ',' << device.wetness_efficiency_factor
                   << ',' << device.mechanical_efficiency
                   << ',' << device.fluid_power_w
                   << ',' << device.shaft_power_w
                   << ',' << device.mechanical_loss_w
                   << ',' << device.mass_flow_residual_kg_s
                   << ',' << device.power_residual_w
                   << ',' << device.inlet_vapor_mass_fraction
                   << ',' << device.outlet_vapor_mass_fraction
                   << ',' << device.inlet_wet_steam_alarm_active;
        } else if (device.kind == pts::model::EngineeringDeviceKind::
                       moisture_separator_reheater) {
            stream << ',' << device.msr_wet_steam_inlet_pressure_pa
                   << ',' << device.msr_wet_steam_inlet_mass_flow_kg_s
                   << ',' << device.msr_wet_steam_inlet_vapor_mass_fraction
                   << ',' << device.msr_separated_drain_mass_flow_kg_s
                   << ',' << device.msr_reheated_steam_outlet_pressure_pa
                   << ',' << device.msr_reheated_steam_mass_flow_kg_s
                   << ',' << device.msr_reheated_steam_enthalpy_j_kg
                   << ',' << device.msr_reheated_steam_temperature_k
                   << ',' << device.msr_reheated_steam_vapor_mass_fraction
                   << ',' << device.msr_heating_steam_inlet_pressure_pa
                   << ',' << device.msr_heating_steam_mass_flow_kg_s
                   << ',' << device.msr_heating_steam_inlet_vapor_mass_fraction
                   << ',' << device.msr_heating_drain_outlet_pressure_pa
                   << ',' << device.msr_heating_drain_mass_flow_kg_s
                   << ',' << device.msr_heating_drain_enthalpy_j_kg
                   << ',' << device.msr_heating_drain_vapor_mass_fraction
                   << ',' << device.msr_reheat_heat_transfer_w
                   << ',' << device.msr_main_steam_capacity_mass_flow_kg_s
                   << ',' << device.msr_heating_steam_capacity_mass_flow_kg_s
                   << ',' << device.msr_main_steam_capacity_residual_kg_s
                   << ',' << device.msr_separator_residual_kg_s
                   << ',' << device.msr_main_steam_mass_balance_residual_kg_s
                   << ',' << device.msr_heating_steam_capacity_residual_kg_s
                   << ',' << device.msr_heating_steam_mass_balance_residual_kg_s
                   << ',' << device.msr_total_mass_balance_residual_kg_s
                   << ',' << device.msr_total_energy_balance_residual_w;
        } else if (device.kind == pts::model::EngineeringDeviceKind::
                       closed_feedwater_heater) {
            stream << ',' << device.fwh_extraction_steam_inlet_pressure_pa
                   << ',' << device.fwh_extraction_steam_mass_flow_kg_s
                   << ',' << device.fwh_extraction_steam_vapor_mass_fraction
                   << ',' << device.fwh_extraction_steam_temperature_k
                   << ',' << device.fwh_drain_outlet_pressure_pa
                   << ',' << device.fwh_drain_mass_flow_kg_s
                   << ',' << device.fwh_drain_enthalpy_j_kg
                   << ',' << device.fwh_drain_temperature_k
                   << ',' << device.fwh_drain_vapor_mass_fraction
                   << ',' << device.fwh_feedwater_inlet_mass_flow_kg_s
                   << ',' << device.fwh_feedwater_outlet_mass_flow_kg_s
                   << ',' << device.fwh_feedwater_inlet_enthalpy_j_kg
                   << ',' << device.fwh_feedwater_outlet_enthalpy_j_kg
                   << ',' << device.fwh_feedwater_inlet_temperature_k
                   << ',' << device.fwh_feedwater_outlet_temperature_k
                   << ',' << device.fwh_feedwater_outlet_liquid_mass_fraction
                   << ',' << device.fwh_heat_transfer_w
                   << ',' << device.fwh_terminal_temperature_difference_k
                   << ',' << device.fwh_steam_capacity_mass_flow_kg_s
                   << ',' << device.fwh_feedwater_capacity_mass_flow_kg_s
                   << ',' << device.fwh_steam_capacity_residual_kg_s
                   << ',' << device.fwh_steam_mass_balance_residual_kg_s
                   << ',' << device.fwh_feedwater_capacity_residual_kg_s
                   << ',' << device.fwh_feedwater_mass_balance_residual_kg_s
                   << ',' << device.fwh_total_mass_balance_residual_kg_s
                   << ',' << device.fwh_total_energy_balance_residual_w
                   << ',' << device.fwh_dynamic_shell_enabled
                   << ',' << device.fwh_shell_pressure_pa
                   << ',' << device.fwh_shell_saturation_temperature_k
                   << ',' << device.fwh_drain_liquid_level_m
                   << ',' << device.fwh_drain_liquid_level_fraction
                   << ',' << device.fwh_shell_liquid_mass_kg
                   << ',' << device.fwh_shell_vapor_mass_kg
                   << ',' << device.fwh_shell_total_fluid_mass_kg
                   << ',' << device.fwh_shell_total_internal_energy_j
                   << ',' << device.fwh_shell_total_mass_storage_rate_kg_s
                   << ',' << device.fwh_shell_total_energy_storage_rate_w
                   << ',' << device.fwh_shell_liquid_enthalpy_j_kg
                   << ',' << device.fwh_shell_vapor_enthalpy_j_kg
                   << ',' << device.fwh_condensation_mass_flow_kg_s
                   << ',' << device.fwh_drain_valve_opening
                   << ',' << device.fwh_drain_capacity_mass_flow_kg_s;
        } else if (device.kind ==
                   pts::model::EngineeringDeviceKind::centrifugal_pump) {
            stream << ',' << device.total_mass_flow_kg_s
                   << ',' << device.volume_flow_m3_s
                   << ',' << device.pump_operating_quadrant
                   << ',' << device.inlet_pressure_pa
                   << ',' << device.outlet_pressure_pa
                   << ',' << device.uncavitated_head_m
                   << ',' << device.developed_head_m
                   << ',' << device.pump_pressure_rise_pa
                   << ',' << device.head_residual_pa
                   << ',' << device.shaft_speed_rad_s
                   << ',' << device.shaft_speed_rpm
                   << ',' << device.transmitted_torque_nm
                   << ',' << device.hydraulic_efficiency
                   << ',' << device.outlet_liquid_enthalpy_j_kg
                   << ',' << device.hydraulic_power_w
                   << ',' << device.fluid_energy_power_w
                   << ',' << device.shaft_power_w
                   << ',' << device.efficiency_loss_w
                   << ',' << device.power_residual_w
                   << ',' << device.inlet_liquid_mass_fraction
                   << ',' << device.outlet_liquid_mass_fraction
                   << ',' << device.inlet_vapor_pressure_pa
                   << ',' << device.available_npsh_m
                   << ',' << device.required_npsh_m
                   << ',' << device.cavitation_head_factor
                   << ',' << device.cavitation_active
                   << ',' << device.pump_shaft_fluid_power_residual_w
                   << ',' << device.pump_inlet_liquid_enthalpy_flow_w
                   << ',' << device.pump_outlet_liquid_enthalpy_flow_w
                   << ',' << device.pump_energy_conversion_valid;
        } else if (device.kind == pts::model::EngineeringDeviceKind::
                       once_through_steam_generator) {
            stream << ',' << device.once_through_segment_count
                   << ',' << device.once_through_counter_current
                   << ',' << device.once_through_primary_mass_flow_kg_s
                   << ',' << device.once_through_feedwater_mass_flow_kg_s
                   << ',' << device.once_through_steam_mass_flow_kg_s
                   << ',' << device.once_through_primary_pressure_drop_pa
                   << ',' << device.once_through_secondary_pressure_drop_pa
                   << ',' << device.once_through_primary_inlet_enthalpy_j_kg
                   << ',' << device.once_through_primary_outlet_enthalpy_j_kg
                   << ',' << device.once_through_feedwater_enthalpy_j_kg
                   << ',' << device.once_through_steam_enthalpy_j_kg
                   << ',' << device.once_through_primary_inlet_temperature_k
                   << ',' << device.once_through_primary_outlet_temperature_k
                   << ',' << device.once_through_feedwater_temperature_k
                   << ',' << device.once_through_steam_temperature_k
                   << ',' << device.once_through_steam_vapor_mass_fraction
                   << ',' << device.once_through_steam_void_fraction
                   << ',' << device.once_through_primary_to_wall_heat_w
                   << ',' << device.once_through_wall_to_secondary_heat_w
                   << ',' << device.
                        once_through_secondary_effective_conductance_w_k
                   << ',' << device.
                        once_through_primary_effective_conductance_w_k
                   << ',' << device.
                        once_through_overall_effective_conductance_w_k
                   << ',' << device.
                        once_through_primary_average_heat_transfer_coefficient_w_m2_k
                   << ',' << device.
                        once_through_secondary_average_heat_transfer_coefficient_w_m2_k
                   << ',' << device.
                        once_through_minimum_secondary_heat_transfer_multiplier
                   << ',' << device.
                        once_through_maximum_secondary_heat_transfer_multiplier
                   << ',' << device.once_through_wall_energy_storage_rate_w
                   << ',' << device.once_through_feedwater_preheat_heat_w
                   << ',' << device.once_through_evaporation_heat_w
                   << ',' << device.once_through_superheater_heat_w
                   << ',' << device.
                        once_through_secondary_mass_balance_residual_kg_s
                   << ',' << device.
                        once_through_secondary_energy_balance_residual_w
                   << ',' << device.once_through_heat_balance_residual_w
                   << ',' << device.minimum_wall_temperature_k
                   << ',' << device.maximum_wall_temperature_k
                   << ',' << device.wall_heat_capacity_j_k;
            const std::size_t segments = static_cast<std::size_t>(
                device.once_through_segment_count);
            for (std::size_t segment = 0U; segment < segments; ++segment) {
                stream << ',' << device.once_through_segment_pressure_pa[segment]
                       << ',' << device.
                            once_through_segment_enthalpy_j_kg[segment]
                       << ',' << device.
                            once_through_segment_temperature_k[segment]
                       << ',' << device.
                            once_through_segment_vapor_mass_fraction[segment]
                       << ',' << device.
                            once_through_segment_void_fraction[segment]
                       << ',' << device.
                            once_through_segment_working_fluid_mass_kg[segment]
                       << ',' << device.once_through_segment_heat_w[segment]
                       << ',' << device.
                            once_through_segment_heat_transfer_multiplier[segment];
            }
            for (std::size_t segment = 0U; segment < segments; ++segment) {
                stream << ',' << device.
                            once_through_primary_segment_outlet_enthalpy_j_kg[
                                segment]
                       << ',' << device.
                            once_through_primary_segment_heat_w[segment]
                       << ',' << device.once_through_wall_temperature_k[segment];
            }
        } else if (device.kind == pts::model::EngineeringDeviceKind::
                       two_stream_heat_exchanger ||
                   device.kind == pts::model::EngineeringDeviceKind::
                       drain_cooler ||
                   device.kind == pts::model::EngineeringDeviceKind::
                       multi_medium_heat_exchanger) {
            stream << ',' << device.heat_exchanger_segment_count
                   << ',' << device.heat_exchanger_counter_current
                   << ',' << device.hot_mass_flow_kg_s
                   << ',' << device.cold_mass_flow_kg_s
                   << ',' << device.hot_pressure_drop_pa
                   << ',' << device.cold_pressure_drop_pa
                   << ',' << device.hot_inlet_enthalpy_j_kg
                   << ',' << device.hot_outlet_enthalpy_j_kg
                   << ',' << device.cold_inlet_enthalpy_j_kg
                   << ',' << device.cold_outlet_enthalpy_j_kg
                   << ',' << device.hot_inlet_temperature_k
                   << ',' << device.hot_outlet_temperature_k
                   << ',' << device.cold_inlet_temperature_k
                   << ',' << device.cold_outlet_temperature_k
                   << ',' << device.hot_side_heat_transfer_w
                   << ',' << device.cold_side_heat_transfer_w
                   << ',' << device.wall_energy_storage_rate_w
                   << ',' << device.heat_balance_residual_w
                   << ',' << device.minimum_wall_temperature_k
                   << ',' << device.maximum_wall_temperature_k
                   << ',' << device.hot_side_conductance_w_k
                   << ',' << device.cold_side_conductance_w_k
                   << ',' << device.overall_effective_conductance_w_k
                   << ',' << device.
                        hot_average_heat_transfer_coefficient_w_m2_k
                   << ',' << device.
                        cold_average_heat_transfer_coefficient_w_m2_k
                   << ',' << device.hot_average_reynolds_number
                   << ',' << device.cold_average_reynolds_number
                   << ',' << device.hot_average_prandtl_number
                   << ',' << device.cold_average_prandtl_number
                   << ',' << device.hot_average_nusselt_number
                   << ',' << device.cold_average_nusselt_number
                   << ',' << device.wall_heat_capacity_j_k;
        } else if (device.kind == pts::model::EngineeringDeviceKind::
                       shell_and_tube_surface_condenser) {
            stream << ',' << device.condenser_tube_pass_count
                   << ',' << device.condenser_segments_per_pass
                   << ',' << device.condenser_shell_pressure_pa
                   << ',' << device.condenser_steam_partial_pressure_pa
                   << ',' << device.
                        condenser_noncondensable_partial_pressure_pa
                   << ',' << device.condenser_noncondensable_gas_mass_kg
                   << ',' << device.
                        condenser_noncondensable_pressure_fraction
                   << ',' << device.
                        condenser_noncondensable_heat_transfer_multiplier
                   << ',' << device.
                        condenser_noncondensable_ingress_mass_flow_kg_s
                   << ',' << device.
                        condenser_noncondensable_extraction_mass_flow_kg_s
                   << ',' << device.condenser_saturation_temperature_k
                   << ',' << device.condenser_hotwell_liquid_mass_kg
                   << ',' << device.condenser_hotwell_level_m
                   << ',' << device.condenser_shell_vapor_mass_kg
                   << ',' << device.condenser_steam_mass_flow_kg_s
                   << ',' << device.condenser_condensate_mass_flow_kg_s
                   << ',' << device.condenser_cooling_water_mass_flow_kg_s
                   << ',' << device.condenser_steam_pressure_drop_pa
                   << ',' << device.condenser_condensate_pressure_drop_pa
                   << ',' << device.condenser_cooling_water_pressure_drop_pa
                   << ',' << device.condenser_inlet_steam_enthalpy_j_kg
                   << ',' << device.condenser_condensate_enthalpy_j_kg
                   << ',' << device.condenser_cooling_water_inlet_enthalpy_j_kg
                   << ',' << device.condenser_cooling_water_outlet_enthalpy_j_kg
                   << ',' << device.condenser_cooling_water_inlet_temperature_k
                   << ',' << device.condenser_cooling_water_outlet_temperature_k
                   << ',' << device.condenser_shell_to_wall_heat_w
                   << ',' << device.
                        condenser_steam_side_effective_conductance_w_k
                   << ',' << device.
                        condenser_cooling_water_side_effective_conductance_w_k
                   << ',' << device.
                        condenser_overall_effective_conductance_w_k
                   << ',' << device.
                        condenser_steam_side_average_heat_transfer_coefficient_w_m2_k
                   << ',' << device.
                        condenser_cooling_water_side_average_heat_transfer_coefficient_w_m2_k
                   << ',' << device.
                        condenser_minimum_steam_side_heat_transfer_multiplier
                   << ',' << device.
                        condenser_maximum_steam_side_heat_transfer_multiplier
                   << ',' << device.
                        condenser_minimum_cooling_water_side_heat_transfer_multiplier
                   << ',' << device.
                        condenser_maximum_cooling_water_side_heat_transfer_multiplier
                   << ',' << device.
                        condenser_cooling_water_side_average_reynolds_number
                   << ',' << device.
                        condenser_cooling_water_side_average_prandtl_number
                   << ',' << device.
                        condenser_cooling_water_side_average_nusselt_number
                   << ',' << device.condenser_wall_to_cooling_water_heat_w
                   << ',' << device.condenser_wall_energy_storage_rate_w
                   << ',' << device.condenser_condensation_rate_kg_s
                   << ',' << device.condenser_shell_mass_balance_residual_kg_s
                   << ',' << device.condenser_shell_energy_balance_residual_w
                   << ',' << device.
                        condenser_noncondensable_mass_balance_residual_kg_s
                   << ',' << device.minimum_wall_temperature_k
                   << ',' << device.maximum_wall_temperature_k
                   << ',' << device.wall_heat_capacity_j_k;
        } else if (device.kind == pts::model::EngineeringDeviceKind::
                       steam_jet_air_ejector ||
                   device.kind == pts::model::EngineeringDeviceKind::
                       liquid_ring_vacuum_pump) {
            stream << ',' << device.air_removal_running_command
                   << ',' << device.
                        air_removal_suction_noncondensable_partial_pressure_pa
                   << ',' << device.
                        air_removal_available_extraction_capacity_kg_s
                   << ',' << device.air_removal_extraction_mass_flow_kg_s
                   << ',' << device.air_removal_capacity_residual_kg_s
                   << ',' << device.air_removal_motive_steam_pressure_pa
                   << ',' << device.
                        air_removal_motive_steam_capacity_multiplier
                   << ',' << device.air_removal_motive_steam_mass_flow_kg_s
                   << ',' << device.
                        air_removal_motive_steam_specific_enthalpy_j_kg
                   << ',' << device.
                        air_removal_condensate_return_mass_flow_kg_s
                   << ',' << device.
                        air_removal_condensate_return_specific_enthalpy_j_kg
                   << ',' << device.air_removal_ejector_heat_rejection_w
                   << ',' << device.air_removal_electrical_power_w
                   << ',' << device.air_removal_seal_water_mass_flow_kg_s;
        } else if (device.kind == pts::model::EngineeringDeviceKind::
                       pwr_u_tube_steam_generator) {
            stream << ',' << device.steam_generator_primary_segment_count
                   << ',' << device.
                        steam_generator_secondary_riser_segment_count
                   << ',' << device.steam_generator_secondary_pressure_pa
                   << ',' << device.steam_generator_saturation_temperature_k
                   << ',' << device.steam_generator_secondary_liquid_mass_kg
                   << ',' << device.steam_generator_secondary_vapor_mass_kg
                   << ',' << device.
                        steam_generator_secondary_total_working_fluid_mass_kg
                   << ',' << device.steam_generator_preheater_liquid_mass_kg
                   << ',' << device.
                        steam_generator_preheater_liquid_enthalpy_j_kg
                   << ',' << device.
                        steam_generator_preheater_liquid_temperature_k
                   << ',' << device.
                        steam_generator_preheater_to_downcomer_mass_flow_kg_s
                   << ',' << device.steam_generator_separator_liquid_mass_kg
                   << ',' << device.
                        steam_generator_separator_liquid_enthalpy_j_kg
                   << ',' << device.
                        steam_generator_separator_liquid_temperature_k
                   << ',' << device.
                        steam_generator_riser_to_separator_liquid_mass_flow_kg_s
                   << ',' << device.
                         steam_generator_separator_to_downcomer_liquid_mass_flow_kg_s
                   << ',' << device.steam_generator_downcomer_liquid_mass_kg
                   << ',' << device.
                        steam_generator_downcomer_liquid_enthalpy_j_kg
                   << ',' << device.
                        steam_generator_downcomer_liquid_temperature_k
                   << ',' << device.
                        steam_generator_downcomer_liquid_density_kg_m3
                   << ',' << device.
                        steam_generator_downcomer_to_boiling_mass_flow_kg_s
                   << ',' << device.
                        steam_generator_separator_vapor_pressure_pa
                   << ',' << device.steam_generator_separator_vapor_mass_kg
                   << ',' << device.
                        steam_generator_separator_vapor_enthalpy_j_kg
                   << ',' << device.
                        steam_generator_separator_vapor_temperature_k
                   << ',' << device.
                        steam_generator_riser_to_separator_vapor_mass_flow_kg_s
                   << ',' << device.steam_generator_true_level_m
                   << ',' << device.steam_generator_indicated_level_m
                   << ',' << device.steam_generator_primary_mass_flow_kg_s
                   << ',' << device.steam_generator_feedwater_mass_flow_kg_s
                   << ',' << device.steam_generator_steam_mass_flow_kg_s
                   << ',' << device.steam_generator_blowdown_mass_flow_kg_s
                   << ',' << device.steam_generator_circulation_mass_flow_kg_s
                   << ',' << device.steam_generator_riser_void_fraction
                   << ',' << device.
                        steam_generator_minimum_riser_segment_void_fraction
                   << ',' << device.
                        steam_generator_maximum_riser_segment_void_fraction
                   << ',' << device.steam_generator_riser_slip_ratio
                   << ',' << device.
                        steam_generator_riser_equilibrium_void_fraction
                   << ',' << device.steam_generator_riser_outlet_quality
                   << ',' << device.
                         steam_generator_separator_liquid_removal_efficiency
                   << ',' << device.
                        steam_generator_separator_equilibrium_vapor_mass_fraction
                   << ',' << device.steam_generator_steam_vapor_mass_fraction
                   << ',' << device.
                        steam_generator_steam_liquid_carryover_mass_flow_kg_s
                   << ',' << device.
                        steam_generator_circulation_driving_head_pa
                   << ',' << device.steam_generator_downcomer_static_head_pa
                   << ',' << device.steam_generator_riser_static_head_pa
                   << ',' << device.
                        steam_generator_downcomer_pressure_drop_pa
                   << ',' << device.
                        steam_generator_lower_plenum_pressure_drop_pa
                   << ',' << device.steam_generator_riser_pressure_drop_pa
                   << ',' << device.
                        steam_generator_circulation_friction_pressure_drop_pa
                   << ',' << device.
                        steam_generator_circulation_inertia_pressure_pa
                   << ',' << device.
                        steam_generator_circulation_pressure_balance_residual_pa
                   << ',' << device.
                        steam_generator_downcomer_reynolds_number
                   << ',' << device.
                        steam_generator_downcomer_darcy_friction_factor
                   << ',' << device.steam_generator_riser_reynolds_number
                   << ',' << device.
                        steam_generator_riser_darcy_friction_factor
                   << ',' << device.steam_generator_primary_pressure_drop_pa
                   << ',' << device.steam_generator_feedwater_pressure_drop_pa
                   << ',' << device.steam_generator_steam_pressure_drop_pa
                   << ',' << device.steam_generator_blowdown_pressure_drop_pa
                   << ',' << device.
                        steam_generator_primary_inlet_enthalpy_j_kg
                   << ',' << device.
                        steam_generator_primary_outlet_enthalpy_j_kg
                   << ',' << device.steam_generator_feedwater_enthalpy_j_kg
                   << ',' << device.steam_generator_steam_enthalpy_j_kg
                   << ',' << device.steam_generator_blowdown_enthalpy_j_kg
                   << ',' << device.
                        steam_generator_primary_inlet_temperature_k
                   << ',' << device.
                        steam_generator_primary_outlet_temperature_k
                   << ',' << device.steam_generator_primary_to_wall_heat_w
                   << ',' << device.
                        steam_generator_wall_to_secondary_heat_w
                   << ',' << device.steam_generator_preheater_heat_w
                   << ',' << device.steam_generator_boiling_region_heat_w
                   << ',' << device.
                        steam_generator_boiling_side_effective_conductance_w_k
                   << ',' << device.
                        steam_generator_secondary_side_effective_conductance_w_k
                   << ',' << device.
                        steam_generator_primary_side_effective_conductance_w_k
                   << ',' << device.
                        steam_generator_overall_effective_conductance_w_k
                   << ',' << device.
                        steam_generator_primary_average_heat_transfer_coefficient_w_m2_k
                   << ',' << device.
                        steam_generator_secondary_average_heat_transfer_coefficient_w_m2_k
                   << ',' << device.
                        steam_generator_minimum_boiling_heat_transfer_multiplier
                   << ',' << device.
                        steam_generator_maximum_boiling_heat_transfer_multiplier
                   << ',' << device.
                        steam_generator_wall_energy_storage_rate_w
                   << ',' << device.steam_generator_evaporation_heat_w
                   << ',' << device.steam_generator_evaporation_rate_kg_s
                   << ',' << device.
                        steam_generator_secondary_mass_balance_residual_kg_s
                   << ',' << device.
                        steam_generator_secondary_energy_balance_residual_w
                   << ',' << device.
                        steam_generator_preheater_mass_balance_residual_kg_s
                   << ',' << device.
                        steam_generator_preheater_energy_balance_residual_w
                   << ',' << device.
                        steam_generator_separator_mass_balance_residual_kg_s
                   << ',' << device.
                         steam_generator_separator_energy_balance_residual_w
                   << ',' << device.
                        steam_generator_downcomer_mass_balance_residual_kg_s
                   << ',' << device.
                        steam_generator_downcomer_energy_balance_residual_w
                   << ',' << device.
                        steam_generator_separator_vapor_mass_balance_residual_kg_s
                   << ',' << device.
                        steam_generator_separator_vapor_energy_balance_residual_w
                   << ',' << device.
                        steam_generator_separator_carryover_response_residual
                   << ',' << device.steam_generator_heat_balance_residual_w
                   << ',' << device.minimum_wall_temperature_k
                   << ',' << device.maximum_wall_temperature_k
                   << ',' << device.wall_heat_capacity_j_k;
        } else {
            throw std::invalid_argument(
                "engineering output does not support this device kind");
        }
    }
    stream << '\n';
}

std::string make_engineering_row(
    const double time_s,
    const pts::model::EngineeringResultFrame& frame) {
    std::ostringstream stream;
    stream << std::setprecision(17);
    write_engineering_row(stream, time_s, frame);
    return stream.str();
}

}  // namespace pts::application

