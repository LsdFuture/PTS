#pragma once

#include "pts/application/model_execution.hpp"
#include "pts/application/model_services.hpp"

namespace pts::cli::detail {

inline constexpr int invalid_or_failed = 2;

using ModelCompileOptions = application::ModelCompileRequest;
using ModelCatalogOptions = application::ModelCatalogRequest;
using RuntimeContractOptions = application::RuntimeContractRequest;
using RuntimeSessionValidateOptions =
    application::RuntimeSessionValidateRequest;
using ModelValidateOptions = application::ModelValidateRequest;
using ModelLayoutValidateOptions = application::ModelLayoutValidateRequest;
using ModelLayoutCreateOptions = application::ModelLayoutCreateRequest;
using ModelLayoutMigrateOptions = application::ModelLayoutMigrateRequest;
using ModelInspectOptions = application::ModelInspectRequest;
using ModelInitializeOptions = application::ModelInitializeRequest;
using ModelRunOptions = application::ModelRunRequest;

[[nodiscard]] int execute_model_compile(const ModelCompileOptions& options);
[[nodiscard]] int execute_model_catalog(const ModelCatalogOptions& options);
[[nodiscard]] int execute_runtime_contract(
    const RuntimeContractOptions& options);
[[nodiscard]] int execute_runtime_session_validate(
    const RuntimeSessionValidateOptions& options);
[[nodiscard]] int execute_model_validate(const ModelValidateOptions& options);
[[nodiscard]] int execute_model_layout_validate(
    const ModelLayoutValidateOptions& options);
[[nodiscard]] int execute_model_layout_create(
    const ModelLayoutCreateOptions& options);
[[nodiscard]] int execute_model_layout_migrate(
    const ModelLayoutMigrateOptions& options);
[[nodiscard]] int execute_model_inspect(const ModelInspectOptions& options);
[[nodiscard]] int execute_model_initialize(
    const ModelInitializeOptions& options);
[[nodiscard]] int execute_model_run(ModelRunOptions options);

}  // namespace pts::cli::detail
