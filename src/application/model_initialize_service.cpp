#include "model_execution_internal.hpp"

#include "pts/model/boundary_program.hpp"
#include "pts/model/document_io.hpp"
#include "pts/model/minimal_compiler.hpp"
#include "pts/runtime/runtime_program_compiler.hpp"
#include "pts/solver/five_equation_network.hpp"

#include <bit>
#include <array>
#include <cmath>
#include <cstdint>
#include <optional>
#include <stdexcept>
#include <string>

namespace pts::application {
namespace {
std::string initial_residual_location(
    const pts::model::CompiledNetwork& compiled, std::size_t row) {
    constexpr std::array<const char*,4> node_equations{
        "vapor_mass", "liquid_mass", "vapor_energy", "liquid_energy"};
    const auto node_rows=4U*compiled.network.nodes.size();
    if(row<node_rows) return "pipe_segment="+compiled.pipe_segment_ids.at(row/4U)+
        " equation="+node_equations[row%4U];
    row-=node_rows;
    if(row<compiled.network.flows.size()) return "flow="+compiled.flow_ids.at(row)+" equation=momentum";
    row-=compiled.network.flows.size();
    if(row<compiled.network.heat_walls.size()) return "wall="+compiled.wall_ids.at(row)+" equation=energy";
    row-=compiled.network.heat_walls.size();
    for(std::size_t block=0;block<compiled.network.equation_blocks.size();++block) {
        const auto& descriptor=compiled.network.equation_blocks[block]->descriptor();
        if(row<descriptor.equation_count) {
            return "component="+compiled.device_ids.at(block)+" type="+descriptor.type_id+
                " equation="+(descriptor.equation_ids.size()==descriptor.equation_count
                    ?descriptor.equation_ids[row]:std::to_string(row));
        }
        row-=descriptor.equation_count;
    }
    return "equation_location=unavailable";
}
} // namespace

OperationReport initialize_model(const ModelInitializeRequest& options) {
    const std::filesystem::path& initialize_artifact_file =
        options.artifact_file;
    const std::filesystem::path& initialize_solver_file =
        options.solver_file;
    const std::filesystem::path& initialize_scenario_file =
        options.scenario_file;
    const std::filesystem::path& initialized_artifact_output =
        options.output;
    const std::filesystem::path& initialize_failed_iterate_output =
        options.failed_iterate_output;
    const double initialize_preconditioning_duration_s =
        options.preconditioning_duration_s;
    const double initialize_maximum_pseudo_step_s =
        options.maximum_pseudo_step_s;
    const std::uint32_t initialize_max_linear_solves =
        options.max_linear_solves;
    if (initialized_artifact_output.extension() != ".simpkg") {
        throw std::invalid_argument(
            "initialized model output must use .simpkg");
    }
    if (!initialize_failed_iterate_output.empty() &&
        initialize_failed_iterate_output.extension() != ".simpkg") {
        throw std::invalid_argument(
            "failed-iterate output must use .simpkg");
    }
    auto compiled = pts::model::load_model_package_for_runtime(
        read_binary_file(
            initialize_artifact_file, "binary model package"));
    const auto solver_document =
        pts::model::read_json_document(initialize_solver_file);
    if (!solver_document.contains("mode") ||
        !solver_document.at("mode").is_string()) {
        throw std::invalid_argument(
            "solver settings require a string mode");
    }
    const std::string solver_mode =
        solver_document.at("mode").get<std::string>();
    const auto runtime_settings = solver_mode == "RT"
        ? pts::model::compile_rt_solver_settings(solver_document)
        : pts::model::compile_reference_solver_settings(solver_document);

    std::optional<pts::model::CompiledBoundaryProgram> boundary_program;
    std::optional<pts::runtime::CompiledRuntimeProgram> runtime_program;
    if (!initialize_scenario_file.empty()) {
        const auto scenario =
            pts::model::read_json_document(initialize_scenario_file);
        if (!scenario.contains("schema_version") ||
            (!scenario.at("schema_version").is_number_integer() &&
             !scenario.at("schema_version").is_number_unsigned())) {
            throw std::invalid_argument(
                "model initialize scenario requires an integer schema_version");
        }
        const auto version =
            scenario.at("schema_version").get<std::int64_t>();
        if (version == 1) {
            boundary_program =
                pts::model::compile_boundary_program(compiled, scenario);
        } else if (version == 2) {
            runtime_program =
                pts::runtime::compile_runtime_program(compiled, scenario);
            if (std::bit_cast<std::uint64_t>(
                    runtime_program->sample_period_s()) !=
                std::bit_cast<std::uint64_t>(
                    runtime_settings.outer_step_s)) {
                throw std::invalid_argument(
                    "runtime-program sample period must equal outer_step_s");
            }
        } else {
            throw std::invalid_argument(
                "model initialize scenario schema_version must be 1 or 2");
        }
    } else if (!compiled.boundary_ports.empty()) {
        throw std::invalid_argument(
            "compiled model has boundary ports and initialize requires --scenario");
    }

    pts::core::ModelState initialized_state = compiled.initial_state;
    pts::solver::FiveEquationNetworkStepper stepper(compiled.network);
    if (boundary_program.has_value()) {
        boundary_program->apply(compiled, 0.0, stepper);
    } else if (runtime_program.has_value()) {
        runtime_program->declare_initial_boundaries(compiled, stepper);
    }
    stepper.prepare(initialized_state, runtime_settings.outer_step_s);
    if (runtime_program.has_value()) {
        runtime_program->apply_initial_conditions(compiled, stepper);
    }
    pts::solver::SteadyStateInitializationSettings initialization_settings;
    initialization_settings.preconditioning_duration_s =
        initialize_preconditioning_duration_s;
    initialization_settings.maximum_pseudo_step_s =
        initialize_maximum_pseudo_step_s;
    initialization_settings.max_linear_solves =
        initialize_max_linear_solves;
    if (initialize_preconditioning_duration_s > 0.0) {
        const auto settling_steps = static_cast<std::uint32_t>(
            std::ceil(initialize_preconditioning_duration_s / 0.005));
        initialization_settings.max_linear_solves +=
            96U * settling_steps;
    }
    // A state accepted by the selected runtime solver is a valid
    // initialization target for that model.  Requiring the generic
    // initializer default to be tighter than the case-specific
    // runtime tolerance can reject an otherwise executable state.
    initialization_settings.residual_tolerance =
        runtime_settings.residual_tolerance;
    const auto result = stepper.initialize_steady_state(
        initialized_state, initialization_settings);
    if (!result.converged) {
        if (!initialize_failed_iterate_output.empty()) {
            compiled.initial_state = initialized_state;
            compiled = pts::model::load_model_ir(
                pts::model::make_model_ir(compiled));
            write_binary_file_atomically(
                initialize_failed_iterate_output,
                pts::model::make_model_package(compiled),
                "failed steady-state iterate package");
        }
        const std::string detail = stepper.last_failure_detail().empty()
            ? std::string{}
            : ": " + stepper.last_failure_detail();
        throw std::runtime_error(
            "consistent initialization failed (" + result.reason +
            ", iterations=" + std::to_string(result.iterations) +
            ", scaled_residual_inf=" +
            std::to_string(result.residual_norms.scaled_infinity) +
            ", pseudo_step_s=" +
            std::to_string(result.final_pseudo_step_s) +
            ", largest_residual_row=" +
            std::to_string(result.largest_scaled_residual_row) +
            " (" + initial_residual_location(compiled, result.largest_scaled_residual_row) + ")" +
            ", largest_unscaled_residual=" +
            std::to_string(result.largest_unscaled_residual) +
            ", scope=fixed_time_zero_inputs, controllers_held="+
            std::to_string(runtime_program.has_value()?runtime_program->controller_count():0U)+")" +
            detail);
    }

    // Rebuild the normalized source documents from the solved IR so the
    // new package remains canonical and independently loadable.
    compiled.initial_state = initialized_state;
    compiled = pts::model::load_model_ir(
        pts::model::make_model_ir(compiled));
    write_binary_file_atomically(
        initialized_artifact_output,
        pts::model::make_model_package(compiled),
        "initialized model package");
    OperationReport report{.headline = "PASS model initialize"};
    add_summary_field(report, "Model ID", compiled.model_id);
    add_summary_field(report, "Initialization scope", "physical equations at fixed time-zero inputs");
    add_summary_field(report, "Global inventory constraint", "not imposed by this initializer");
    if(runtime_program.has_value() && runtime_program->controller_count()!=0U) {
        report.warnings.emplace_back(
            "初始化固定控制器的0秒输出，不求解控制目标或PI积分平衡；进入自动控制前须核验接续状态。");
    }
    add_summary_field(
        report,
        "Convergence",
        std::to_string(result.iterations) +
            " Newton iterations, " +
            std::to_string(result.linear_solves) + " linear solves");
    add_summary_field(
        report,
        "Scaled residual (inf)",
        scientific_value(
            result.residual_norms.scaled_infinity, 6));
    add_summary_field(
        report,
        "Final pseudo-time step",
        fixed_value(result.final_pseudo_step_s, 3, "s"));
    add_summary_field(
        report,
        "Initialized package",
        initialized_artifact_output.string());
    return report;
}

}  // namespace pts::application

