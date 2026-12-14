#pragma once

#include "pts/application/model_execution.hpp"
#include "pts/model/engineering_results.hpp"
#include "pts/model/minimal_compiler.hpp"
#include "pts/runtime/execution_control.hpp"
#include "pts/runtime/runtime_program.hpp"
#include "pts/runtime/simulation_speed.hpp"
#include "pts/runtime/windows_scheduling.hpp"
#include "pts/solver/five_equation_network.hpp"

#include <nlohmann/json.hpp>

#include <cstdint>
#include <filesystem>
#include <fstream>
#include <optional>
#include <ostream>
#include <span>
#include <string>
#include <string_view>
#include <vector>

namespace pts::application {

inline constexpr int invalid_or_failed = 2;
inline constexpr std::string_view dynamic_simulation_speed_input_id =
    "__operator_simulation_speed_multiplier";

[[nodiscard]] std::string fixed_value(
    double value,
    int precision,
    std::string_view unit = {});

[[nodiscard]] std::string scientific_value(double value, int precision);

[[nodiscard]] std::string scheduling_summary(
    const runtime::WindowsSchedulingReport& report);

[[nodiscard]] std::string_view step_status_name(runtime::StepStatus status);

[[nodiscard]] double percentile(
    const std::vector<double>& sorted,
    double probability);

[[nodiscard]] nlohmann::json timing_distribution(
    std::vector<double> samples);

void append_runtime_speed_control(
    nlohmann::json& catalog,
    runtime::SimulationSpeedMode requested_speed_mode);

[[nodiscard]] nlohmann::json make_scheduled_action_catalog(
    const nlohmann::json& scenario_document);

void write_json_report(
    const std::filesystem::path& path,
    const nlohmann::json& report,
    std::string_view description);

[[nodiscard]] nlohmann::json committed_state_report(
    const model::CompiledNetwork& compiled,
    const core::ModelState& state);

[[nodiscard]] nlohmann::json nonlinear_iteration_report(
    const solver::NetworkStepResult& result);

[[nodiscard]] nlohmann::json runtime_state_report(
    const solver::NetworkStepperRuntimeState& stepper_state,
    const std::optional<runtime::RuntimeProgramState>& program_state);

void ensure_parent_directory(const std::filesystem::path& output);

[[nodiscard]] std::vector<std::uint8_t> read_binary_file(
    const std::filesystem::path& path,
    std::string_view description);

void write_binary_file_atomically(
    const std::filesystem::path& path,
    std::span<const std::uint8_t> bytes,
    std::string_view description);

void write_trajectory_header(
    std::ofstream& stream,
    const model::CompiledNetwork& compiled);

void write_trajectory_row(
    std::ostream& stream,
    double time_s,
    const core::ModelState& state,
    const solver::NetworkStepResult& result,
    runtime::RunStatusCode runtime_status,
    bool sample_fresh);

[[nodiscard]] std::string make_trajectory_row(
    double time_s,
    const core::ModelState& state,
    const solver::NetworkStepResult& result,
    runtime::RunStatusCode runtime_status,
    bool sample_fresh);

void write_engineering_header(
    std::ostream& stream,
    const model::CompiledNetwork& compiled);

[[nodiscard]] std::string make_engineering_header(
    const model::CompiledNetwork& compiled);

void write_engineering_row(
    std::ostream& stream,
    double time_s,
    const model::EngineeringResultFrame& frame);

[[nodiscard]] std::string make_engineering_row(
    double time_s,
    const model::EngineeringResultFrame& frame);

}  // namespace pts::application

