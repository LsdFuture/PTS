#pragma once

#include "pts/application/model_execution.hpp"

#include <filesystem>
#include <string>

namespace pts::application {

struct ModelCompileRequest {
    std::filesystem::path model_file;
    std::filesystem::path initial_file;
    std::filesystem::path output;
};

struct ModelCatalogRequest {
    std::filesystem::path output;
};

struct RuntimeContractRequest {
    std::filesystem::path output;
};

struct RuntimeSessionValidateRequest {
    std::filesystem::path session_file;
    std::filesystem::path output;
};

struct ModelValidateRequest {
    std::filesystem::path model_file;
    std::filesystem::path initial_file;
    std::filesystem::path output;
};

struct ModelLayoutValidateRequest {
    std::filesystem::path layout_file;
    std::filesystem::path model_file;
    std::filesystem::path output;
};

struct ModelLayoutCreateRequest {
    std::filesystem::path model_file;
    std::filesystem::path output;
    double grid_size_px{20.0};
    bool snap_to_grid{true};
};

struct ModelLayoutMigrateRequest {
    std::filesystem::path layout_file;
    std::filesystem::path model_file;
    std::filesystem::path output;
};

struct ModelInspectRequest {
    std::filesystem::path artifact_file;
    std::filesystem::path output;
};

struct CommandResult {
    int exit_code{};
    OperationReport report;
    // Machine-readable commands may emit their JSON document directly when
    // no output path was requested.  The transport adapter owns the stream.
    std::string standard_document;
    bool document_is_error{};
};

[[nodiscard]] CommandResult compile_model(const ModelCompileRequest& request);
[[nodiscard]] CommandResult write_model_catalog(
    const ModelCatalogRequest& request);
[[nodiscard]] CommandResult write_runtime_contract(
    const RuntimeContractRequest& request);
[[nodiscard]] CommandResult validate_runtime_session(
    const RuntimeSessionValidateRequest& request);
[[nodiscard]] CommandResult validate_model(const ModelValidateRequest& request);
[[nodiscard]] CommandResult validate_model_layout(
    const ModelLayoutValidateRequest& request);
[[nodiscard]] CommandResult create_model_layout(
    const ModelLayoutCreateRequest& request);
[[nodiscard]] CommandResult migrate_model_layout(
    const ModelLayoutMigrateRequest& request);
[[nodiscard]] CommandResult inspect_model(const ModelInspectRequest& request);

}  // namespace pts::application
