#include "pts/api/runtime_api.hpp"

#include <algorithm>
#include <cctype>
#include <cmath>
#include <stdexcept>
#include <unordered_set>
#include <utility>

namespace pts::api {
namespace {

using Json = nlohmann::json;

[[nodiscard]] bool blank(const std::string_view value) {
    return value.empty() ||
        std::ranges::all_of(value, [](const unsigned char character) {
            return std::isspace(character) != 0;
        });
}

[[nodiscard]] std::string path_token(const std::filesystem::path& path) {
    const std::u8string utf8 = path.generic_u8string();
    return {reinterpret_cast<const char*>(utf8.data()), utf8.size()};
}

[[nodiscard]] const Json& require_field(
    const Json& object,
    const std::string_view key,
    const std::string_view context) {
    if (!object.is_object() || !object.contains(key)) {
        throw std::invalid_argument(
            std::string(context) + " is missing required property: " +
            std::string(key));
    }
    return object.at(key);
}

[[nodiscard]] std::string require_string(
    const Json& object,
    const std::string_view key,
    const std::string_view context) {
    const Json& value = require_field(object, key, context);
    if (!value.is_string()) {
        throw std::invalid_argument(
            std::string(context) + "." + std::string(key) +
            " must be a string");
    }
    std::string result = value.get<std::string>();
    if (blank(result)) {
        throw std::invalid_argument(
            std::string(context) + "." + std::string(key) +
            " must not be blank");
    }
    return result;
}

void require_only_fields(
    const Json& object,
    const std::initializer_list<std::string_view> allowed,
    const std::string_view context) {
    if (!object.is_object()) {
        throw std::invalid_argument(
            std::string(context) + " must be an object");
    }
    const std::unordered_set<std::string_view> fields(allowed);
    for (const auto& [key, ignored] : object.items()) {
        static_cast<void>(ignored);
        if (!fields.contains(key)) {
            throw std::invalid_argument(
                std::string(context) + " has an unexpected property: " + key);
        }
    }
}

void require_reference(
    const std::string_view value,
    const std::string_view context) {
    if (blank(value)) {
        throw std::invalid_argument(
            std::string(context) + " must not be blank");
    }
    if (value.find('\\') != std::string_view::npos) {
        throw std::invalid_argument(
            std::string(context) +
            " must use URI-style forward slashes");
    }
}

[[nodiscard]] Json execution_target_document(const ExecutionTarget& target) {
    Json document{
        {"type", std::string(to_string(target.type))},
        {"endpoint", target.endpoint},
    };
    document["compute_profile"] = target.compute_profile.has_value()
        ? Json(*target.compute_profile)
        : Json(nullptr);
    return document;
}

[[nodiscard]] ExecutionTarget parse_execution_target(const Json& document) {
    require_only_fields(
        document, {"type", "endpoint", "compute_profile"},
        "execution_target");
    ExecutionTarget result;
    result.type = parse_execution_target_kind(
        require_string(document, "type", "execution_target"));
    result.endpoint =
        require_string(document, "endpoint", "execution_target");
    if (result.type == ExecutionTargetKind::local &&
        result.endpoint != "local") {
        throw std::invalid_argument(
            "execution_target.endpoint must be local for a local target");
    }
    if (result.type == ExecutionTargetKind::remote &&
        result.endpoint == "local") {
        throw std::invalid_argument(
            "a remote execution target requires a non-local endpoint URI");
    }
    if (document.contains("compute_profile") &&
        !document.at("compute_profile").is_null()) {
        if (!document.at("compute_profile").is_string()) {
            throw std::invalid_argument(
                "execution_target.compute_profile must be a string or null");
        }
        const std::string profile =
            document.at("compute_profile").get<std::string>();
        if (blank(profile)) {
            throw std::invalid_argument(
                "execution_target.compute_profile must not be blank");
        }
        result.compute_profile = profile;
    }
    return result;
}

[[nodiscard]] Json links_document(const RunSessionLinks& links) {
    require_reference(links.status, "links.status");
    require_reference(links.events, "links.events");
    require_reference(links.results, "links.results");
    Json document{
        {"status", links.status},
        {"events", links.events},
        {"results", links.results},
    };
    document["commands"] = links.commands.has_value()
        ? Json(*links.commands)
        : Json(nullptr);
    if (links.commands.has_value()) {
        require_reference(*links.commands, "links.commands");
    }
    return document;
}

[[nodiscard]] RunSessionLinks parse_links(const Json& document) {
    require_only_fields(
        document, {"status", "events", "results", "commands"}, "links");
    RunSessionLinks links{
        .status = require_string(document, "status", "links"),
        .events = require_string(document, "events", "links"),
        .results = require_string(document, "results", "links"),
    };
    require_reference(links.status, "links.status");
    require_reference(links.events, "links.events");
    require_reference(links.results, "links.results");
    if (document.contains("commands") && !document.at("commands").is_null()) {
        if (!document.at("commands").is_string()) {
            throw std::invalid_argument(
                "links.commands must be a string or null");
        }
        links.commands = document.at("commands").get<std::string>();
        require_reference(*links.commands, "links.commands");
    }
    return links;
}

[[nodiscard]] Json artifacts_document(const RunSessionArtifacts& artifacts) {
    require_reference(artifacts.trajectory, "artifacts.trajectory");
    require_reference(artifacts.engineering, "artifacts.engineering");
    require_reference(artifacts.timing, "artifacts.timing");
    require_reference(artifacts.diagnostic, "artifacts.diagnostic");
    return {
        {"trajectory", artifacts.trajectory},
        {"engineering", artifacts.engineering},
        {"timing", artifacts.timing},
        {"diagnostic", artifacts.diagnostic},
    };
}

[[nodiscard]] RunSessionArtifacts parse_artifacts(const Json& document) {
    require_only_fields(
        document,
        {"trajectory", "engineering", "timing", "diagnostic"},
        "artifacts");
    RunSessionArtifacts artifacts{
        .trajectory = require_string(document, "trajectory", "artifacts"),
        .engineering = require_string(document, "engineering", "artifacts"),
        .timing = require_string(document, "timing", "artifacts"),
        .diagnostic = require_string(document, "diagnostic", "artifacts"),
    };
    require_reference(artifacts.trajectory, "artifacts.trajectory");
    require_reference(artifacts.engineering, "artifacts.engineering");
    require_reference(artifacts.timing, "artifacts.timing");
    require_reference(artifacts.diagnostic, "artifacts.diagnostic");
    return artifacts;
}

[[nodiscard]] Json diagnostics_document(
    const std::vector<RuntimeDiagnostic>& diagnostics) {
    Json result = Json::array();
    for (const RuntimeDiagnostic& diagnostic : diagnostics) {
        if (diagnostic.severity != "info" &&
            diagnostic.severity != "warning" &&
            diagnostic.severity != "error") {
            throw std::invalid_argument(
                "diagnostic severity must be info, warning, or error");
        }
        if (blank(diagnostic.code) || blank(diagnostic.message)) {
            throw std::invalid_argument(
                "diagnostic code and message must not be blank");
        }
        result.push_back({
            {"severity", diagnostic.severity},
            {"code", diagnostic.code},
            {"path", diagnostic.path},
            {"message", diagnostic.message},
        });
    }
    return result;
}

[[nodiscard]] std::vector<RuntimeDiagnostic> parse_diagnostics(
    const Json& document) {
    if (!document.is_array()) {
        throw std::invalid_argument("diagnostics must be an array");
    }
    std::vector<RuntimeDiagnostic> result;
    result.reserve(document.size());
    for (const Json& entry : document) {
        require_only_fields(
            entry, {"severity", "code", "path", "message"},
            "diagnostic");
        RuntimeDiagnostic diagnostic{
            .severity = require_string(entry, "severity", "diagnostic"),
            .code = require_string(entry, "code", "diagnostic"),
            .path = entry.contains("path") && entry.at("path").is_string()
                ? entry.at("path").get<std::string>()
                : std::string{},
            .message = require_string(entry, "message", "diagnostic"),
        };
        if (entry.contains("path") && !entry.at("path").is_string()) {
            throw std::invalid_argument(
                "diagnostic.path must be a string");
        }
        if (diagnostic.severity != "info" &&
            diagnostic.severity != "warning" &&
            diagnostic.severity != "error") {
            throw std::invalid_argument(
                "diagnostic severity must be info, warning, or error");
        }
        result.push_back(std::move(diagnostic));
    }
    return result;
}

}  // namespace

std::string_view to_string(const ExecutionTargetKind kind) noexcept {
    switch (kind) {
    case ExecutionTargetKind::local:
        return "local";
    case ExecutionTargetKind::remote:
        return "remote";
    }
    return "unknown";
}

ExecutionTargetKind parse_execution_target_kind(const std::string_view text) {
    if (text == "local") {
        return ExecutionTargetKind::local;
    }
    if (text == "remote") {
        return ExecutionTargetKind::remote;
    }
    throw std::invalid_argument(
        "execution target type must be local or remote");
}

std::string_view to_string(const RunSessionState state) noexcept {
    switch (state) {
    case RunSessionState::created:
        return "created";
    case RunSessionState::validating:
        return "validating";
    case RunSessionState::compiling:
        return "compiling";
    case RunSessionState::initializing:
        return "initializing";
    case RunSessionState::queued:
        return "queued";
    case RunSessionState::running:
        return "running";
    case RunSessionState::stopping:
        return "stopping";
    case RunSessionState::completed:
        return "completed";
    case RunSessionState::failed:
        return "failed";
    case RunSessionState::cancelled:
        return "cancelled";
    }
    return "unknown";
}

RunSessionState parse_run_session_state(const std::string_view text) {
    constexpr std::pair<std::string_view, RunSessionState> values[] = {
        {"created", RunSessionState::created},
        {"validating", RunSessionState::validating},
        {"compiling", RunSessionState::compiling},
        {"initializing", RunSessionState::initializing},
        {"queued", RunSessionState::queued},
        {"running", RunSessionState::running},
        {"stopping", RunSessionState::stopping},
        {"completed", RunSessionState::completed},
        {"failed", RunSessionState::failed},
        {"cancelled", RunSessionState::cancelled},
    };
    const auto found = std::ranges::find_if(
        values, [text](const auto& value) { return value.first == text; });
    if (found != std::end(values)) {
        return found->second;
    }
    throw std::invalid_argument("unsupported run-session state");
}

Json make_runtime_api_contract() {
    return {
        {"schema_version", current_runtime_api_schema_version},
        {"contract_type", "pts_runtime_api_contract"},
        {"execution_target_types", {"local", "remote"}},
        {"run_session_states",
         {"created", "validating", "compiling", "initializing", "queued",
          "running", "stopping", "completed", "failed", "cancelled"}},
        {"simulation_speed_modes", {"realtime", "2x", "5x", "10x", "20x"}},
        {"operations",
         {
             {"list_projects", {"desktop", "web"}},
             {"create_project", {"desktop", "web"}},
             {"rename_project", {"desktop", "web"}},
             {"delete_project", {"desktop", "web"}},
             {"import_project", {"desktop"}},
             {"open_project", {"desktop", "web"}},
             {"save_project", {"desktop", "web"}},
             {"get_component_catalog", {"desktop", "web"}},
             {"validate_model", {"desktop", "web"}},
             {"compile_model", {"desktop", "web"}},
             {"initialize_model", {"desktop", "web"}},
             {"start_run", {"desktop", "web"}},
             {"list_runs", {"desktop", "web"}},
             {"open_run", {"desktop", "web"}},
             {"update_run_result", {"desktop", "web"}},
             {"delete_run_result", {"desktop", "web"}},
             {"export_run_result", {"desktop"}},
             {"get_run_history", {"desktop", "web"}},
             {"pause_run", {"desktop", "web"}},
             {"resume_run", {"desktop", "web"}},
             {"stop_run", {"desktop", "web"}},
             {"get_operator_catalog", {"desktop", "web"}},
             {"send_operator_command", {"desktop", "web"}},
             {"subscribe_status", {"desktop", "web"}},
             {"subscribe_results", {"desktop", "web"}},
         }},
        {"web_routes",
         Json::array({
             Json{{"method", "GET"}, {"path", "/api/v1/projects"},
                  {"operation", "list_projects"}},
             Json{{"method", "POST"}, {"path", "/api/v1/projects"},
                  {"operation", "create_project"}},
             Json{{"method", "PATCH"},
                  {"path", "/api/v1/projects/{project_id}"},
                  {"operation", "rename_project"}},
             Json{{"method", "DELETE"},
                  {"path", "/api/v1/projects/{project_id}"},
                  {"operation", "delete_project"}},
             Json{{"method", "GET"},
                  {"path", "/api/v1/projects/{project_id}"},
                  {"operation", "open_project"}},
             Json{{"method", "PUT"},
                  {"path", "/api/v1/projects/{project_id}"},
                  {"operation", "save_project"}},
             Json{{"method", "GET"}, {"path", "/api/v1/catalog"},
                  {"operation", "get_component_catalog"}},
             Json{{"method", "POST"}, {"path", "/api/v1/projects/validate"},
                  {"operation", "validate_model"}},
             Json{{"method", "POST"}, {"path", "/api/v1/models/compile"},
                  {"operation", "compile_model"}},
             Json{{"method", "POST"}, {"path", "/api/v1/models/initialize"},
                  {"operation", "initialize_model"}},
             Json{{"method", "POST"}, {"path", "/api/v1/runs"},
                  {"operation", "start_run"}},
             Json{{"method", "GET"}, {"path", "/api/v1/runs"},
                  {"operation", "list_runs"}},
             Json{{"method", "GET"},
                  {"path", "/api/v1/runs/{session_id}"},
                  {"operation", "open_run"}},
             Json{{"method", "PATCH"},
                  {"path", "/api/v1/runs/{session_id}"},
                  {"operation", "update_run_result"}},
             Json{{"method", "DELETE"},
                  {"path", "/api/v1/runs/{session_id}"},
                  {"operation", "delete_run_result"}},
             Json{{"method", "GET"},
                  {"path", "/api/v1/runs/{session_id}/history"},
                  {"operation", "get_run_history"}},
             Json{{"method", "POST"},
               {"path", "/api/v1/runs/{session_id}/pause"},
               {"operation", "pause_run"}},
             Json{{"method", "POST"},
               {"path", "/api/v1/runs/{session_id}/resume"},
               {"operation", "resume_run"}},
             Json{{"method", "POST"},
               {"path", "/api/v1/runs/{session_id}/stop"},
               {"operation", "stop_run"}},
             Json{{"method", "GET"},
               {"path", "/api/v1/runs/{session_id}/operator-catalog"},
               {"operation", "get_operator_catalog"}},
             Json{{"method", "POST"},
               {"path", "/api/v1/runs/{session_id}/commands"},
               {"operation", "send_operator_command"}},
             Json{{"method", "GET"},
               {"path", "/api/v1/runs/{session_id}/status"},
               {"operation", "subscribe_status"}},
             Json{{"method", "GET"},
               {"path", "/api/v1/runs/{session_id}/events"},
               {"operation", "subscribe_status"}},
             Json{{"method", "GET"},
               {"path", "/api/v1/runs/{session_id}/results"},
               {"operation", "subscribe_results"}},
         })},
        {"desktop_ipc_methods",
         {
             "pts.project.list",
             "pts.project.create",
             "pts.project.rename",
             "pts.project.delete",
             "pts.project.import",
             "pts.project.reveal",
             "pts.project.open",
             "pts.project.save",
             "pts.catalog.get",
             "pts.model.validate",
             "pts.model.compile",
             "pts.model.initialize",
             "pts.agent.status",
             "pts.agent.settings.get",
             "pts.agent.settings.update",
             "pts.agent.references.list",
             "pts.agent.references.import",
             "pts.agent.references.delete",
             "pts.agent.conversations.list",
             "pts.agent.conversations.open",
             "pts.agent.conversations.rename",
             "pts.agent.conversations.delete",
             "pts.agent.chat",
             "pts.agent.chatStream",
             "pts.run.start",
             "pts.run.list",
             "pts.run.open",
             "pts.run.updateResult",
             "pts.run.deleteResult",
             "pts.run.exportResult",
             "pts.run.analysis",
             "pts.run.history",
             "pts.run.pause",
             "pts.run.resume",
             "pts.run.stop",
             "pts.run.operatorCatalog",
             "pts.run.command",
             "pts.run.subscribeStatus",
             "pts.run.subscribeResults",
         }},
        {"local_session_layout",
         {
             {"manifest", "session.json"},
             {"result_metadata", "result-metadata.json"},
             {"status", "status.json"},
             {"events", "events.jsonl"},
             {"trajectory", "trajectory.csv"},
             {"engineering", "engineering.csv"},
             {"timing", "timing.json"},
             {"runtime_status", "runtime-status.json"},
             {"execution_control", "execution-control/control.json"},
             {"operator_control", "operator-control/"},
             {"diagnostic", "diagnostic/"},
         }},
        {"transports",
         {
             {"desktop", "electron_ipc"},
             {"web_request_response", "https_json"},
             {"web_status_events", "sse"},
             {"web_operator_control", "https_json_or_websocket"},
         }},
        {"documents",
         {
             {"project_list", "pts_project_list"},
             {"project", "pts_project"},
             {"model_operation_result", "pts_model_operation_result"},
             {"run_session", "pts_run_session"},
             {"run_session_list", "pts_run_session_list"},
             {"run_session_history", "pts_run_session_history"},
             {"operator_command", "pts_operator_command"},
             {"runtime_result_event", "pts_runtime_result_event"},
         }},
        {"separation_rules",
         {
             "the_client_never_executes_solver_equations",
             "execution_target_is_not_physical_model_data",
             "display_transport_never_blocks_the_realtime_cycle",
             "cli_arguments_are_spawned_as_tokens_without_a_shell",
         }},
    };
}

Json make_run_session_document(const RunSession& session) {
    if (blank(session.session_id) || blank(session.model_id)) {
        throw std::invalid_argument(
            "run session ID and model ID must not be blank");
    }
    if (session.run_mode != "fast" && session.run_mode != "realtime") {
        throw std::invalid_argument(
            "run session mode must be fast or realtime");
    }
    if (!std::isfinite(session.simulation_time_s) ||
        session.simulation_time_s < 0.0) {
        throw std::invalid_argument(
            "run session simulation_time_s must be finite and non-negative");
    }
    const Json target_document =
        execution_target_document(session.execution_target);
    static_cast<void>(parse_execution_target(target_document));
    Json document{
        {"schema_version", current_runtime_api_schema_version},
        {"document_type", "pts_run_session"},
        {"session_id", session.session_id},
        {"execution_target", target_document},
        {"model_id", session.model_id},
        {"run_mode", session.run_mode},
        {"requested_simulation_speed",
         std::string(runtime::to_string(session.requested_simulation_speed))},
        {"status", std::string(to_string(session.status))},
        {"simulation_time_s", session.simulation_time_s},
        {"operator_control", session.operator_control},
        {"links", links_document(session.links)},
        {"artifacts", artifacts_document(session.artifacts)},
        {"diagnostics", diagnostics_document(session.diagnostics)},
    };
    if (!session.operator_control) {
        document["links"]["commands"] = nullptr;
    } else if (!session.links.commands.has_value()) {
        throw std::invalid_argument(
            "operator-enabled run session requires links.commands");
    }
    return document;
}

RunSession parse_run_session_document(const Json& document) {
    require_only_fields(
        document,
        {"schema_version", "document_type", "session_id", "execution_target",
         "model_id", "run_mode", "requested_simulation_speed", "status",
         "simulation_time_s", "operator_control", "links", "artifacts",
         "diagnostics"},
        "run_session");
    const Json& schema = require_field(
        document, "schema_version", "run_session");
    if ((!schema.is_number_unsigned() && !schema.is_number_integer()) ||
        schema.get<std::int64_t>() !=
            static_cast<std::int64_t>(current_runtime_api_schema_version)) {
        throw std::invalid_argument(
            "unsupported run-session schema_version");
    }
    if (require_string(document, "document_type", "run_session") !=
        "pts_run_session") {
        throw std::invalid_argument(
            "run_session.document_type must be pts_run_session");
    }
    RunSession result;
    result.session_id = require_string(document, "session_id", "run_session");
    result.execution_target = parse_execution_target(
        require_field(document, "execution_target", "run_session"));
    result.model_id = require_string(document, "model_id", "run_session");
    result.run_mode = require_string(document, "run_mode", "run_session");
    if (result.run_mode != "fast" && result.run_mode != "realtime") {
        throw std::invalid_argument("run_session.run_mode must be fast or realtime");
    }
    result.requested_simulation_speed =
        runtime::parse_simulation_speed_mode(require_string(
            document, "requested_simulation_speed", "run_session"));
    result.status = parse_run_session_state(
        require_string(document, "status", "run_session"));
    const Json& simulation_time =
        require_field(document, "simulation_time_s", "run_session");
    if (!simulation_time.is_number()) {
        throw std::invalid_argument(
            "run_session.simulation_time_s must be a number");
    }
    result.simulation_time_s = simulation_time.get<double>();
    if (!std::isfinite(result.simulation_time_s) ||
        result.simulation_time_s < 0.0) {
        throw std::invalid_argument(
            "run_session.simulation_time_s must be finite and non-negative");
    }
    const Json& operator_control =
        require_field(document, "operator_control", "run_session");
    if (!operator_control.is_boolean()) {
        throw std::invalid_argument(
            "run_session.operator_control must be a boolean");
    }
    result.operator_control = operator_control.get<bool>();
    result.links = parse_links(require_field(document, "links", "run_session"));
    if (result.operator_control != result.links.commands.has_value()) {
        throw std::invalid_argument(
            "links.commands must be present exactly when operator_control is true");
    }
    result.artifacts = parse_artifacts(
        require_field(document, "artifacts", "run_session"));
    result.diagnostics = parse_diagnostics(
        require_field(document, "diagnostics", "run_session"));
    return result;
}

Json make_run_session_validation_report(const Json& document) {
    Json diagnostics = Json::array();
    try {
        static_cast<void>(parse_run_session_document(document));
    } catch (const std::exception& error) {
        diagnostics.push_back({
            {"severity", "error"},
            {"code", "RUNTIME_SESSION_INVALID"},
            {"path", "$"},
            {"message", error.what()},
        });
    }
    return {
        {"schema_version", 1},
        {"report_type", "pts_run_session_validation"},
        {"valid", diagnostics.empty()},
        {"diagnostics", std::move(diagnostics)},
    };
}

Json make_operator_command_document(const OperatorCommand& command) {
    if (blank(command.session_id) || blank(command.input_id) ||
        blank(command.source) || !std::isfinite(command.value)) {
        throw std::invalid_argument(
            "operator command requires non-blank IDs/source and a finite value");
    }
    return {
        {"schema_version", current_runtime_api_schema_version},
        {"document_type", "pts_operator_command"},
        {"session_id", command.session_id},
        {"input_id", command.input_id},
        {"value", command.value},
        {"sequence", command.sequence},
        {"source", command.source},
    };
}

OperatorCommand parse_operator_command_document(const Json& document) {
    require_only_fields(
        document,
        {"schema_version", "document_type", "session_id", "input_id",
         "value", "sequence", "source"},
        "operator_command");
    const Json& schema = require_field(
        document, "schema_version", "operator_command");
    if ((!schema.is_number_unsigned() && !schema.is_number_integer()) ||
        schema.get<std::int64_t>() !=
            static_cast<std::int64_t>(current_runtime_api_schema_version)) {
        throw std::invalid_argument(
            "unsupported operator-command schema_version");
    }
    if (require_string(document, "document_type", "operator_command") !=
        "pts_operator_command") {
        throw std::invalid_argument(
            "operator_command.document_type must be pts_operator_command");
    }
    const Json& value = require_field(document, "value", "operator_command");
    if (!value.is_number()) {
        throw std::invalid_argument("operator_command.value must be a number");
    }
    const Json& sequence =
        require_field(document, "sequence", "operator_command");
    if ((!sequence.is_number_unsigned() && !sequence.is_number_integer()) ||
        (sequence.is_number_integer() && sequence.get<std::int64_t>() < 0)) {
        throw std::invalid_argument(
            "operator_command.sequence must be a non-negative integer");
    }
    OperatorCommand result{
        .session_id = require_string(
            document, "session_id", "operator_command"),
        .input_id = require_string(document, "input_id", "operator_command"),
        .value = value.get<double>(),
        .sequence = sequence.get<std::uint64_t>(),
        .source = require_string(document, "source", "operator_command"),
    };
    if (!std::isfinite(result.value)) {
        throw std::invalid_argument("operator_command.value must be finite");
    }
    return result;
}

ProcessInvocation make_local_run_invocation(
    const LocalRunLaunchRequest& request) {
    if (request.sim_cli.empty() || request.initialized_package.empty() ||
        request.solver_file.empty() || request.session_directory.empty()) {
        throw std::invalid_argument(
            "local run requires sim-cli, package, solver, and session paths");
    }
    if (!std::isfinite(request.duration_s) || request.duration_s <= 0.0) {
        throw std::invalid_argument(
            "local run duration must be finite and positive");
    }
    if (request.run_mode != "fast" && request.run_mode != "realtime") {
        throw std::invalid_argument("local run mode must be fast or realtime");
    }

    const auto output = request.session_directory / "trajectory.csv";
    const auto engineering = request.session_directory / "engineering.csv";
    const auto status = request.session_directory / "runtime-status.json";
    const auto timing = request.session_directory / "timing.json";
    const auto diagnostics = request.session_directory / "diagnostic";
    std::vector<std::string> arguments{
        "model",
        "run",
        path_token(request.initialized_package),
        "--solver",
        path_token(request.solver_file),
    };
    if (!request.scenario_file.empty()) {
        arguments.insert(
            arguments.end(),
            {"--scenario", path_token(request.scenario_file)});
    }
    arguments.insert(
        arguments.end(),
        {
            "--duration-s",
            std::to_string(request.duration_s),
            "--run-mode",
            request.run_mode,
            "--simulation-speed",
            std::string(runtime::to_string(request.simulation_speed)),
            "--output",
            path_token(output),
            "--engineering-output",
            path_token(engineering),
            "--status-report-json",
            path_token(status),
            "--timing-report-json",
            path_token(timing),
            "--diagnostic-package-dir",
            path_token(diagnostics),
            "--output-write-mode",
            "async",
            "--output-flush-every-rows",
            "5",
        });
    if (request.operator_control) {
        arguments.insert(
            arguments.end(),
            {"--operator-control-dir",
             path_token(request.session_directory / "operator-control")});
    }
    return {
        .executable = request.sim_cli,
        .arguments = std::move(arguments),
    };
}

}  // namespace pts::api
