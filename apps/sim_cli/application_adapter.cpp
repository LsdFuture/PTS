#include "sim_cli_internal.hpp"

#include <iomanip>
#include <iostream>
#include <utility>

namespace pts::cli::detail {
namespace {

void print_operation_report(const application::OperationReport& report) {
    for (const auto& warning : report.warnings) {
        std::cerr << "WARNING: " << warning << '\n';
    }
    if (!report.headline.empty()) {
        std::cout << report.headline << '\n';
    }
    for (const auto& field : report.fields) {
        const auto flags = std::cout.flags();
        const char fill = std::cout.fill();
        std::cout << "  " << std::left << std::setw(24) << field.label
                  << ": " << field.value << '\n';
        std::cout.flags(flags);
        std::cout.fill(fill);
    }
}

int present_command_result(const application::CommandResult& result) {
    if (!result.standard_document.empty()) {
        auto& stream = result.document_is_error ? std::cerr : std::cout;
        stream << result.standard_document;
    }
    print_operation_report(result.report);
    return result.exit_code;
}

}  // namespace

int execute_model_compile(const ModelCompileOptions& options) {
    return present_command_result(application::compile_model(options));
}

int execute_model_catalog(const ModelCatalogOptions& options) {
    return present_command_result(application::write_model_catalog(options));
}

int execute_runtime_contract(const RuntimeContractOptions& options) {
    return present_command_result(application::write_runtime_contract(options));
}

int execute_runtime_session_validate(
    const RuntimeSessionValidateOptions& options) {
    return present_command_result(
        application::validate_runtime_session(options));
}

int execute_model_validate(const ModelValidateOptions& options) {
    return present_command_result(application::validate_model(options));
}

int execute_model_layout_validate(
    const ModelLayoutValidateOptions& options) {
    return present_command_result(
        application::validate_model_layout(options));
}

int execute_model_layout_create(const ModelLayoutCreateOptions& options) {
    return present_command_result(application::create_model_layout(options));
}

int execute_model_layout_migrate(
    const ModelLayoutMigrateOptions& options) {
    return present_command_result(application::migrate_model_layout(options));
}

int execute_model_inspect(const ModelInspectOptions& options) {
    return present_command_result(application::inspect_model(options));
}

int execute_model_initialize(const ModelInitializeOptions& options) {
    print_operation_report(application::initialize_model(options));
    return 0;
}

int execute_model_run(ModelRunOptions options) {
    print_operation_report(application::run_model(std::move(options)));
    return 0;
}

}  // namespace pts::cli::detail
