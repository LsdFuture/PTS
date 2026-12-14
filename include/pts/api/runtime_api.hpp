#pragma once

#include "pts/runtime/simulation_speed.hpp"

#include <nlohmann/json.hpp>

#include <cstdint>
#include <filesystem>
#include <optional>
#include <string>
#include <string_view>
#include <vector>

namespace pts::api {

inline constexpr std::uint32_t current_runtime_api_schema_version = 1U;

enum class ExecutionTargetKind : std::uint32_t {
    local = 0U,
    remote = 1U,
};

enum class RunSessionState : std::uint32_t {
    created = 0U,
    validating = 1U,
    compiling = 2U,
    initializing = 3U,
    queued = 4U,
    running = 5U,
    stopping = 6U,
    completed = 7U,
    failed = 8U,
    cancelled = 9U,
};

[[nodiscard]] std::string_view to_string(ExecutionTargetKind kind) noexcept;
[[nodiscard]] ExecutionTargetKind parse_execution_target_kind(
    std::string_view text);
[[nodiscard]] std::string_view to_string(RunSessionState state) noexcept;
[[nodiscard]] RunSessionState parse_run_session_state(std::string_view text);

// The target identifies where the solver process is managed. It is orchestration
// metadata only: it is not part of the physical model or the real-time cycle.
struct ExecutionTarget {
    ExecutionTargetKind type{ExecutionTargetKind::local};
    std::string endpoint{"local"};
    std::optional<std::string> compute_profile;
};

// Link values are URI references. A desktop adapter may use relative files,
// while a web adapter may provide relative HTTP/SSE/WebSocket endpoints.
struct RunSessionLinks {
    std::string status;
    std::string events;
    std::string results;
    std::optional<std::string> commands;
};

// Artifact references are intentionally relative to the run-session root so a
// session can move between Windows, Linux, macOS, and a server object store.
struct RunSessionArtifacts {
    std::string trajectory;
    std::string engineering;
    std::string timing;
    std::string diagnostic;
};

struct RuntimeDiagnostic {
    std::string severity{"error"};
    std::string code;
    std::string path;
    std::string message;
};

struct RunSession {
    std::string session_id;
    ExecutionTarget execution_target;
    std::string model_id;
    std::string run_mode{"realtime"};
    runtime::SimulationSpeedMode requested_simulation_speed{
        runtime::SimulationSpeedMode::realtime};
    RunSessionState status{RunSessionState::created};
    double simulation_time_s{};
    bool operator_control{};
    RunSessionLinks links;
    RunSessionArtifacts artifacts;
    std::vector<RuntimeDiagnostic> diagnostics;
};

struct OperatorCommand {
    std::string session_id;
    std::string input_id;
    double value{};
    std::uint64_t sequence{};
    std::string source{"operator"};
};

[[nodiscard]] nlohmann::json make_runtime_api_contract();
[[nodiscard]] nlohmann::json make_run_session_document(
    const RunSession& session);
[[nodiscard]] RunSession parse_run_session_document(
    const nlohmann::json& document);
[[nodiscard]] nlohmann::json make_run_session_validation_report(
    const nlohmann::json& document);
[[nodiscard]] nlohmann::json make_operator_command_document(
    const OperatorCommand& command);
[[nodiscard]] OperatorCommand parse_operator_command_document(
    const nlohmann::json& document);

struct LocalRunLaunchRequest {
    std::filesystem::path sim_cli;
    std::filesystem::path initialized_package;
    std::filesystem::path solver_file;
    std::filesystem::path scenario_file;
    std::filesystem::path session_directory;
    double duration_s{1.0};
    std::string run_mode{"realtime"};
    runtime::SimulationSpeedMode simulation_speed{
        runtime::SimulationSpeedMode::realtime};
    bool operator_control{true};
};

// Arguments are returned as separate UTF-8 tokens. Callers must use a process
// API directly and must not join them into a PowerShell, cmd.exe, or shell line.
struct ProcessInvocation {
    std::filesystem::path executable;
    std::vector<std::string> arguments;
};

[[nodiscard]] ProcessInvocation make_local_run_invocation(
    const LocalRunLaunchRequest& request);

}  // namespace pts::api
