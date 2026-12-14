#include "model_execution_internal.hpp"

#include "pts/application/model_services.hpp"

#include "pts/api/runtime_api.hpp"
#include "pts/model/component_catalog.hpp"
#include "pts/model/document_io.hpp"
#include "pts/model/editor_layout.hpp"
#include "pts/model/engineering_input.hpp"
#include "pts/model/minimal_compiler.hpp"
#include "pts/model/source_validation.hpp"
#include "pts/devices/once_through_steam_generator.hpp"
#include "pts/devices/multi_medium_recuperator.hpp"
#include "pts/devices/pwr_u_tube_steam_generator.hpp"
#include "pts/devices/shell_and_tube_surface_condenser.hpp"
#include "pts/devices/two_stream_heat_exchanger.hpp"

#include <fstream>
#include <algorithm>
#include <iterator>
#include <optional>
#include <stdexcept>
#include <string>
#include <utility>

namespace pts::application {

CommandResult compile_model(const ModelCompileRequest& options) {
    const std::filesystem::path& model_file = options.model_file;
    const std::filesystem::path& initial_file = options.initial_file;
    const std::filesystem::path& artifact_output = options.output;
            const auto compiled = pts::model::compile_minimal_network(
                pts::model::read_json_document(model_file),
                pts::model::read_json_document(initial_file));
            if (artifact_output.extension() != ".simpkg") {
                throw std::invalid_argument("compiled model output must use .simpkg");
            }
            ensure_parent_directory(artifact_output);
            std::ofstream stream(artifact_output, std::ios::binary | std::ios::trunc);
            if (!stream) {
                throw std::runtime_error(
                    "cannot create compiled artifact: " + artifact_output.string());
            }
            const auto package = pts::model::make_model_package(compiled);
            stream.write(
                reinterpret_cast<const char*>(package.data()),
                static_cast<std::streamsize>(package.size()));
            if (!stream) {
                throw std::runtime_error(
                    "cannot write compiled model package: " + artifact_output.string());
            }
            stream.close();
            const std::size_t physical_device_count =
                compiled.network.equation_blocks.size() -
                compiled.connection_ids.size();
            CommandResult result{
                .report = {.headline = "PASS model compile"},
            };
            add_summary_field(result.report, "Model ID", compiled.model_id);
            add_summary_field(
                result.report,
                "Pipe network",
                std::to_string(compiled.network.nodes.size()) + " pipe segments, " +
                    std::to_string(compiled.network.flows.size()) +
                    " flow paths, " +
                    std::to_string(compiled.network.heat_walls.size()) +
                    " heat walls");
            add_summary_field(
                result.report,
                "Equipment",
                std::to_string(physical_device_count) + " devices, " +
                    std::to_string(compiled.connection_ids.size()) +
                    " connections");
            add_summary_field(
                result.report, "Model package", artifact_output.string());
            return result;
}

CommandResult write_model_catalog(const ModelCatalogRequest& options) {
    const nlohmann::json catalog = pts::model::make_model_component_catalog();
    const std::string serialized = catalog.dump(2) + "\n";
    if (options.output.empty()) {
        return {.standard_document = serialized};
    }

    ensure_parent_directory(options.output);
    std::ofstream stream(options.output, std::ios::trunc);
    if (!stream) {
        throw std::runtime_error(
            "cannot create model component catalog: " +
            options.output.string());
    }
    stream << serialized;
    if (!stream) {
        throw std::runtime_error(
            "cannot write model component catalog: " +
            options.output.string());
    }
    CommandResult result{.report = {.headline = "PASS model catalog"}};
    add_summary_field(
        result.report,
        "Schema version",
        std::to_string(catalog.at("schema_version").get<unsigned int>()));
    add_summary_field(
        result.report,
        "Available components",
        std::to_string(catalog.at("components").size()));
    add_summary_field(result.report, "Catalog", options.output.string());
    return result;
}

CommandResult write_runtime_contract(const RuntimeContractRequest& options) {
    const nlohmann::json contract = pts::api::make_runtime_api_contract();
    if (options.output.empty()) {
        return {.standard_document = contract.dump(2) + "\n"};
    }
    write_json_report(options.output, contract, "runtime API contract");
    CommandResult result{.report = {.headline = "PASS runtime contract"}};
    add_summary_field(
        result.report,
        "Schema version",
        std::to_string(contract.at("schema_version").get<unsigned int>()));
    add_summary_field(
        result.report, "Runtime API contract", options.output.string());
    return result;
}

CommandResult validate_runtime_session(
    const RuntimeSessionValidateRequest& options) {
    nlohmann::json report;
    try {
        report = pts::api::make_run_session_validation_report(
            pts::model::read_json_document(options.session_file));
    } catch (const std::exception& error) {
        report = {
            {"schema_version", 1},
            {"report_type", "pts_run_session_validation"},
            {"valid", false},
            {"diagnostics", nlohmann::json::array({
                nlohmann::json{
                    {"severity", "error"},
                    {"code", "INPUT_DOCUMENT_ERROR"},
                    {"path", "$"},
                    {"message", error.what()},
                },
            })},
        };
    }
    const bool valid = report.at("valid").get<bool>();
    CommandResult result{.exit_code = valid ? 0 : invalid_or_failed};
    if (options.output.empty()) {
        result.standard_document = report.dump(2) + "\n";
    } else {
        write_json_report(
            options.output, report, "run-session validation report");
        result.report.headline =
            std::string(valid ? "PASS" : "INVALID") +
            " runtime validate-session";
        add_summary_field(
            result.report, "Run session", options.session_file.string());
        add_summary_field(
            result.report, "Validation report", options.output.string());
    }
    return result;
}

CommandResult validate_model(const ModelValidateRequest& options) {
    nlohmann::json report;
    try {
        report = pts::model::make_model_source_validation_report(
            pts::model::read_json_document(options.model_file),
            pts::model::read_json_document(options.initial_file));
    } catch (const std::exception& error) {
        report = {
            {"schema_version", 1},
            {"report_type", "pts_model_source_validation"},
            {"valid", false},
            {"diagnostics", nlohmann::json::array({
                nlohmann::json{
                    {"severity", "error"},
                    {"code", "INPUT_DOCUMENT_ERROR"},
                    {"message", error.what()},
                },
            })},
        };
    }

    const bool valid = report.at("valid").get<bool>();
    CommandResult result{.exit_code = valid ? 0 : invalid_or_failed};
    if (options.output.empty()) {
        result.standard_document = report.dump(2) + "\n";
    } else {
        write_json_report(
            options.output, report, "model source validation report");
        result.report.headline =
            std::string(valid ? "PASS" : "INVALID") + " model validate";
        if (report.contains("model_id")) {
            add_summary_field(
                result.report,
                "Model ID", report.at("model_id").get<std::string>());
        }
        add_summary_field(
            result.report, "Validation report", options.output.string());
        if (!valid && !report.at("diagnostics").empty()) {
            add_summary_field(
                result.report,
                "Reason",
                report.at("diagnostics").at(0).at("message").get<std::string>());
        }
    }
    return result;
}

CommandResult validate_model_layout(const ModelLayoutValidateRequest& options) {
    nlohmann::json report;
    try {
        report = pts::model::make_editor_layout_validation_report(
            pts::model::read_json_document(options.layout_file),
            pts::model::read_json_document(options.model_file));
    } catch (const std::exception& error) {
        report = {
            {"schema_version", 1},
            {"report_type", "pts_model_editor_layout_validation"},
            {"valid", false},
            {"diagnostics", nlohmann::json::array({
                nlohmann::json{
                    {"severity", "error"},
                    {"code", "INPUT_DOCUMENT_ERROR"},
                    {"message", error.what()},
                },
            })},
        };
    }

    const bool valid = report.at("valid").get<bool>();
    CommandResult result{.exit_code = valid ? 0 : invalid_or_failed};
    if (options.output.empty()) {
        result.standard_document = report.dump(2) + "\n";
    } else {
        write_json_report(
            options.output, report, "model editor layout validation report");
        result.report.headline =
            std::string(valid ? "PASS" : "INVALID") +
            " model validate-layout";
        if (report.contains("model_id")) {
            add_summary_field(
                result.report,
                "Model ID", report.at("model_id").get<std::string>());
        }
        add_summary_field(
            result.report, "Layout", options.layout_file.string());
        add_summary_field(
            result.report, "Validation report", options.output.string());
        if (!valid && !report.at("diagnostics").empty()) {
            add_summary_field(
                result.report,
                "Reason",
                report.at("diagnostics").at(0).at("message").get<std::string>());
        }
    }
    return result;
}

CommandResult create_model_layout(const ModelLayoutCreateRequest& options) {
    const nlohmann::json model =
        pts::model::read_json_document(options.model_file);
    const nlohmann::json layout =
        pts::model::make_empty_editor_layout_document(
            model,
            {.grid_size_px = options.grid_size_px,
             .snap_to_grid = options.snap_to_grid});
    pts::model::save_editor_layout_document(options.output, layout, model);
    CommandResult result{.report = {.headline = "PASS model create-layout"}};
    add_summary_field(
        result.report,
        "Model ID", layout.at("model_id").get<std::string>());
    add_summary_field(result.report, "Layout", options.output.string());
    add_summary_field(
        result.report,
        "Canvas grid",
        fixed_value(options.grid_size_px, 1, "px") + ", snap " +
            (options.snap_to_grid ? "enabled" : "disabled"));
    return result;
}

CommandResult migrate_model_layout(const ModelLayoutMigrateRequest& options) {
    const nlohmann::json source =
        pts::model::read_json_document(options.layout_file);
    const nlohmann::json model =
        pts::model::read_json_document(options.model_file);
    const nlohmann::json migrated =
        pts::model::migrate_editor_layout_document(source);
    pts::model::save_editor_layout_document(options.output, migrated, model);
    CommandResult result{.report = {.headline = "PASS model migrate-layout"}};
    add_summary_field(
        result.report,
        "Schema version",
        std::to_string(source.at("schema_version").get<std::uint32_t>()) +
            " -> " +
            std::to_string(
                migrated.at("schema_version").get<std::uint32_t>()));
    add_summary_field(
        result.report,
        "Model ID", migrated.at("model_id").get<std::string>());
    add_summary_field(result.report, "Layout", options.output.string());
    return result;
}

CommandResult inspect_model(const ModelInspectRequest& options) {
    const std::filesystem::path& inspect_artifact_file = options.artifact_file;
    const std::filesystem::path& inspection_output = options.output;
            const auto compiled = pts::model::load_model_package(
                read_binary_file(inspect_artifact_file, "binary model package"));
            const std::size_t connection_count = compiled.connection_ids.size();
            const std::size_t block_count = compiled.network.equation_blocks.size();
            if (connection_count > block_count ||
                compiled.device_ids.size() != block_count) {
                throw std::runtime_error(
                    "compiled package has inconsistent device metadata");
            }
            const std::size_t physical_device_count =
                block_count - connection_count;
            const std::size_t degree_of_freedom_count =
                compiled.network.nodes.size() *
                    pts::solver::DofLayout::node_width +
                compiled.network.flows.size() +
                compiled.network.heat_walls.size() +
                compiled.initial_state.device_values.size();
            std::optional<pts::solver::StaticCondensationTrialStructure>
                static_condensation_structure;

            nlohmann::json devices = nlohmann::json::array();
            std::size_t internal_solve_candidate_count = 0U;
            std::size_t static_condensation_trial_count = 0U;
            std::size_t next_device_value = 0U;
            const auto two_phase_endpoint_pressure = [&compiled](
                const devices::TwoPhaseFluidEndpoint& endpoint) {
                return endpoint.kind ==
                        devices::TwoPhaseFluidEndpointKind::network_node
                    ? compiled.initial_state.nodes.at(
                          endpoint.node_index).pressure_pa
                    : compiled.initial_state.device_values.at(
                          endpoint.device_value_indices[0U]);
            };
            const auto compressible_endpoint_pressure = [&compiled](
                const devices::SinglePhaseCompressibleFluidEndpoint& endpoint) {
                return compiled.initial_state.device_values.at(
                    endpoint.device_value_indices[0U]);
            };
            for (std::size_t block = 0; block < block_count; ++block) {
                const auto& descriptor =
                    compiled.network.equation_blocks[block]->descriptor();
                try {
                nlohmann::json device{
                    {"id", compiled.device_ids[block]},
                    {"type_id", descriptor.type_id},
                    {"kind", block < physical_device_count
                         ? "physical_device"
                         : "physical_connection"},
                    {"variable_count", descriptor.variables.size()},
                    {"equation_count", descriptor.equation_count},
                    {"input_count", descriptor.inputs.size()},
                    {"port_count", descriptor.ports.size()},
                    {"control_measurement_count",
                     descriptor.control_measurements.size()},
                    {"control_measurements",
                     nlohmann::json::array()},
                    {"inputs", nlohmann::json::array()},
                    {"measurements", nlohmann::json::array()},
                    {"equation_ids", descriptor.equation_ids},
                    {"internal_solve_candidate",
                     descriptor.internal_solve_partition.has_value()},
                    {"initial_values", nlohmann::json::object()},
                };
                const std::size_t value_begin = next_device_value;
                for (std::size_t variable = 0U;
                     variable < descriptor.variables.size(); ++variable) {
                    device["initial_values"][descriptor.variables[variable].id] =
                        compiled.initial_state.device_values[value_begin + variable];
                }
                if (descriptor.type_id ==
                        "single_phase_compressible_control_volume_v1" ||
                    descriptor.type_id == "electric_heater_v1" ||
                    descriptor.type_id == "single_phase_heat_receiver_v1") {
                    const std::string& fluid_system_id =
                        compiled.device_fluid_system_ids[block];
                    const auto system = std::ranges::find_if(
                        compiled.fluid_systems,
                        [&fluid_system_id](const auto& item) {
                            return item.id == fluid_system_id;
                        });
                    if (system != compiled.fluid_systems.end()) {
                        const std::size_t system_index = static_cast<std::size_t>(
                            std::distance(compiled.fluid_systems.begin(), system));
                        const double pressure = device["initial_values"]["pressure_pa"];
                        const double enthalpy =
                            device["initial_values"]["specific_enthalpy_j_kg"];
                        device["initial_values"]["temperature_k"] =
                            compiled.property_backends[system_index]->evaluate({
                                .pressure_pa = pressure,
                                .specific_enthalpy_j_kg = enthalpy,
                            }).temperature_k;
                    }
                } else if (descriptor.type_id == "two_phase_control_volume_v1") {
                    if (!device["initial_values"].contains("void_fraction") &&
                        device["initial_values"].contains("vapor_volume_fraction")) {
                        device["initial_values"]["void_fraction"] =
                            device["initial_values"]["vapor_volume_fraction"];
                    }
                    const std::string& fluid_system_id =
                        compiled.device_fluid_system_ids[block];
                    const auto system = std::ranges::find_if(
                        compiled.fluid_systems,
                        [&fluid_system_id](const auto& item) {
                            return item.id == fluid_system_id;
                        });
                    const auto number_value = [&device](const char* key) {
                        return device["initial_values"].contains(key) &&
                            device["initial_values"][key].is_number();
                    };
                    if (system != compiled.fluid_systems.end() &&
                        number_value("pressure_pa") && number_value("void_fraction") &&
                        number_value("vapor_enthalpy_j_kg") &&
                        number_value("liquid_enthalpy_j_kg")) {
                        const std::size_t system_index = static_cast<std::size_t>(
                            std::distance(compiled.fluid_systems.begin(), system));
                        const auto& phase_properties =
                            *compiled.phase_property_backends[system_index];
                        const double pressure =
                            device["initial_values"]["pressure_pa"];
                        device["initial_values"]["vapor_temperature_k"] =
                            phase_properties.evaluate({
                                thermo::Phase::vapor, pressure,
                                static_cast<double>(device["initial_values"]["vapor_enthalpy_j_kg"]),
                            }).temperature_k;
                        device["initial_values"]["liquid_temperature_k"] =
                            phase_properties.evaluate({
                                thermo::Phase::liquid, pressure,
                                static_cast<double>(device["initial_values"]["liquid_enthalpy_j_kg"]),
                            }).temperature_k;
                    }
                } else if (descriptor.type_id == "surge_tank_v1") {
                    if (!device["initial_values"].contains("cover_gas_pressure_pa") &&
                        device["initial_values"].contains("cover_gas_pressure_state_pa")) {
                        device["initial_values"]["cover_gas_pressure_pa"] =
                            device["initial_values"]["cover_gas_pressure_state_pa"];
                    }
                    if (!device["initial_values"].contains("liquid_level_m") &&
                        device["initial_values"].contains("liquid_level_state_m")) {
                        device["initial_values"]["liquid_level_m"] =
                            device["initial_values"]["liquid_level_state_m"];
                    }
                    std::string fluid_system_id =
                        compiled.device_fluid_system_ids[block];
                    if (fluid_system_id.empty()) {
                        for (std::size_t candidate = 0U;
                             candidate < compiled.fluid_systems.size(); ++candidate) {
                            if (compiled.phase_property_backends[candidate] != nullptr) {
                                fluid_system_id =
                                    compiled.fluid_systems[candidate].id;
                                break;
                            }
                        }
                    }
                    const auto system = std::ranges::find_if(
                        compiled.fluid_systems,
                        [&fluid_system_id](const auto& item) {
                            return item.id == fluid_system_id;
                        });
                    const auto number_value = [&device](const char* key) {
                        return device["initial_values"].contains(key) &&
                            device["initial_values"][key].is_number();
                    };
                    if (system != compiled.fluid_systems.end() &&
                        number_value("cover_gas_pressure_pa") &&
                        number_value("liquid_enthalpy_j_kg")) {
                        const std::size_t system_index = static_cast<std::size_t>(
                            std::distance(compiled.fluid_systems.begin(), system));
                        device["initial_values"]["liquid_temperature_k"] =
                            compiled.property_backends[system_index]->evaluate({
                                .pressure_pa = static_cast<double>(device["initial_values"]["cover_gas_pressure_pa"]),
                                .specific_enthalpy_j_kg = static_cast<double>(device["initial_values"]["liquid_enthalpy_j_kg"]),
                            }).temperature_k;
                    }
                } else if (descriptor.type_id == "once_through_steam_generator_v1") {
                    const auto* generator = dynamic_cast<const devices::
                        OnceThroughSteamGeneratorEquationBlockDefinition*>(
                            compiled.network.equation_blocks[block].get());
                    if (generator != nullptr) {
                        const auto& parameters = generator->parameters();
                        const auto& phase_properties =
                            *parameters.feedwater_in.phase_property_backend;
                        const std::size_t count = parameters.segment_count;
                        const std::size_t pressure_begin = 1U + count + 1U;
                        const std::size_t enthalpy_begin = pressure_begin + count;
                        nlohmann::json states = nlohmann::json::array();
                        for (std::size_t segment = 0U; segment < count; ++segment) {
                            const double pressure = compiled.initial_state.device_values[
                                value_begin + pressure_begin + segment];
                            const double enthalpy = compiled.initial_state.device_values[
                                value_begin + enthalpy_begin + segment];
                            const auto saturation =
                                phase_properties.evaluate_saturation(pressure);
                            if (enthalpy <= saturation.liquid_enthalpy_j_kg) {
                                const auto liquid = phase_properties.evaluate({
                                    thermo::Phase::liquid, pressure, enthalpy});
                                states.push_back({
                                    {"state_basis", "pressure_temperature"},
                                    {"pressure_pa", pressure},
                                    {"temperature_k", liquid.temperature_k},
                                });
                            } else if (enthalpy >= saturation.vapor_enthalpy_j_kg) {
                                const auto vapor = phase_properties.evaluate({
                                    thermo::Phase::vapor, pressure, enthalpy});
                                states.push_back({
                                    {"state_basis", "pressure_temperature"},
                                    {"pressure_pa", pressure},
                                    {"temperature_k", vapor.temperature_k},
                                });
                            } else {
                                const double quality =
                                    (enthalpy - saturation.liquid_enthalpy_j_kg) /
                                    (saturation.vapor_enthalpy_j_kg -
                                     saturation.liquid_enthalpy_j_kg);
                                const double vapor_volume =
                                    quality / saturation.vapor_density_kg_m3;
                                const double liquid_volume =
                                    (1.0 - quality) /
                                    saturation.liquid_density_kg_m3;
                                states.push_back({
                                    {"state_basis", "pressure_void_fraction"},
                                    {"pressure_pa", pressure},
                                    {"void_fraction", vapor_volume /
                                        (vapor_volume + liquid_volume)},
                                });
                            }
                        }
                        device["initial_values"]["secondary_segment_states"] =
                            std::move(states);

                        const double primary_pressure = 0.5 * (
                            two_phase_endpoint_pressure(parameters.primary_in) +
                            two_phase_endpoint_pressure(parameters.primary_out));
                        nlohmann::json primary_temperatures =
                            nlohmann::json::array();
                        const std::size_t primary_enthalpy_begin =
                            3U * count + 2U;
                        for (std::size_t segment = 0U;
                             segment < count; ++segment) {
                            primary_temperatures.push_back(
                                phase_properties.evaluate({
                                    thermo::Phase::liquid,
                                    primary_pressure,
                                    compiled.initial_state.device_values[
                                        value_begin + primary_enthalpy_begin +
                                        segment],
                                }).temperature_k);
                        }
                        device["initial_values"]
                            ["primary_segment_outlet_temperature_k"] =
                                std::move(primary_temperatures);
                    }
                } else if (descriptor.type_id == "two_stream_heat_exchanger_v1" ||
                           descriptor.type_id == "drain_cooler_v1" ||
                           descriptor.type_id == "multi_medium_recuperator_v1" ||
                           descriptor.type_id == "multi_medium_heat_exchanger_v1") {
                    const std::size_t count =
                        (descriptor.variables.size() - 2U) / 3U;
                    nlohmann::json hot_temperatures = nlohmann::json::array();
                    nlohmann::json cold_temperatures = nlohmann::json::array();
                    if (const auto* water_exchanger = dynamic_cast<const devices::
                            TwoStreamHeatExchangerEquationBlockDefinition*>(
                                compiled.network.equation_blocks[block].get())) {
                        const auto& p = water_exchanger->parameters();
                        const double hot_pressure = 0.5 * (
                            two_phase_endpoint_pressure(p.hot_inlet) +
                            two_phase_endpoint_pressure(p.hot_outlet));
                        const double cold_pressure = 0.5 * (
                            two_phase_endpoint_pressure(p.cold_inlet) +
                            two_phase_endpoint_pressure(p.cold_outlet));
                        for (std::size_t segment = 0U; segment < count; ++segment) {
                            hot_temperatures.push_back(
                                p.hot_inlet.phase_property_backend->evaluate({
                                    thermo::Phase::liquid, hot_pressure,
                                    compiled.initial_state.device_values[
                                        value_begin + 2U + segment],
                                }).temperature_k);
                            cold_temperatures.push_back(
                                p.cold_inlet.phase_property_backend->evaluate({
                                    thermo::Phase::liquid, cold_pressure,
                                    compiled.initial_state.device_values[
                                        value_begin + 2U + count + segment],
                                }).temperature_k);
                        }
                    } else if (const auto* exchanger = dynamic_cast<const devices::
                            MultiMediumRecuperatorEquationBlockDefinition*>(
                                compiled.network.equation_blocks[block].get())) {
                        const auto& p = exchanger->parameters();
                        const double hot_pressure = 0.5 * (
                            compressible_endpoint_pressure(p.hot_inlet) +
                            compressible_endpoint_pressure(p.hot_outlet));
                        const double cold_pressure = 0.5 * (
                            compressible_endpoint_pressure(p.cold_inlet) +
                            compressible_endpoint_pressure(p.cold_outlet));
                        for (std::size_t segment = 0U; segment < count; ++segment) {
                            hot_temperatures.push_back(
                                p.model.hot_property_backend->evaluate({
                                    .pressure_pa = hot_pressure,
                                    .specific_enthalpy_j_kg =
                                        compiled.initial_state.device_values[
                                            value_begin + 2U + segment],
                                }).temperature_k);
                            cold_temperatures.push_back(
                                p.model.cold_property_backend->evaluate({
                                    .pressure_pa = cold_pressure,
                                    .specific_enthalpy_j_kg =
                                        compiled.initial_state.device_values[
                                            value_begin + 2U + count + segment],
                                }).temperature_k);
                        }
                    }
                    device["initial_values"]
                        ["hot_segment_outlet_temperature_k"] =
                            std::move(hot_temperatures);
                    device["initial_values"]
                        ["cold_segment_outlet_temperature_k"] =
                            std::move(cold_temperatures);
                } else if (descriptor.type_id ==
                           "shell_and_tube_surface_condenser_v1") {
                    const auto* condenser = dynamic_cast<const devices::
                        ShellAndTubeSurfaceCondenserEquationBlockDefinition*>(
                            compiled.network.equation_blocks[block].get());
                    const auto& p = condenser->parameters();
                    const std::size_t count =
                        p.tube_pass_count * p.segments_per_pass;
                    const std::size_t cooling_water_enthalpy_begin =
                        5U + (p.noncondensable_gas.has_value() ? 1U : 0U);
                    const double pressure = 0.5 * (
                        two_phase_endpoint_pressure(p.cooling_water_in) +
                        two_phase_endpoint_pressure(p.cooling_water_out));
                    nlohmann::json temperatures = nlohmann::json::array();
                    for (std::size_t segment = 0U; segment < count; ++segment) {
                        temperatures.push_back(
                            p.cooling_water_in.phase_property_backend->evaluate({
                                thermo::Phase::liquid, pressure,
                                compiled.initial_state.device_values[
                                    value_begin + cooling_water_enthalpy_begin +
                                    segment],
                            }).temperature_k);
                    }
                    device["initial_values"]
                        ["cooling_water_segment_outlet_temperature_k"] =
                            std::move(temperatures);
                } else if (descriptor.type_id ==
                           "pwr_u_tube_natural_circulation_steam_generator_v1") {
                    const auto* generator = dynamic_cast<const devices::
                        PwrUTubeSteamGeneratorEquationBlockDefinition*>(
                            compiled.network.equation_blocks[block].get());
                    const auto& p = generator->parameters();
                    const auto& secondary_properties =
                        *p.feedwater_in.phase_property_backend;
                    const double secondary_pressure =
                        compiled.initial_state.device_values[value_begin];
                    const double separator_pressure =
                        compiled.initial_state.device_values[value_begin + 8U];
                    device["initial_values"]["preheater_liquid_temperature_k"] =
                        secondary_properties.evaluate({
                            thermo::Phase::liquid, secondary_pressure,
                            compiled.initial_state.device_values[value_begin + 3U],
                        }).temperature_k;
                    device["initial_values"]["separator_liquid_temperature_k"] =
                        secondary_properties.evaluate({
                            thermo::Phase::liquid, secondary_pressure,
                            compiled.initial_state.device_values[value_begin + 5U],
                        }).temperature_k;
                    device["initial_values"]["downcomer_liquid_temperature_k"] =
                        secondary_properties.evaluate({
                            thermo::Phase::liquid, secondary_pressure,
                            compiled.initial_state.device_values[value_begin + 7U],
                        }).temperature_k;
                    device["initial_values"]["separator_vapor_temperature_k"] =
                        secondary_properties.evaluate({
                            thermo::Phase::vapor, separator_pressure,
                            compiled.initial_state.device_values[value_begin + 9U],
                        }).temperature_k;
                    const std::size_t primary_begin = 16U +
                        p.secondary_riser_segment_count;
                    const double primary_pressure = 0.5 * (
                        two_phase_endpoint_pressure(p.primary_in) +
                        two_phase_endpoint_pressure(p.primary_out));
                    nlohmann::json temperatures = nlohmann::json::array();
                    for (std::size_t segment = 0U;
                         segment < p.primary_segment_count; ++segment) {
                        temperatures.push_back(
                            p.primary_in.phase_property_backend->evaluate({
                            thermo::Phase::liquid, primary_pressure,
                            compiled.initial_state.device_values[
                                value_begin + primary_begin + segment],
                        }).temperature_k);
                    }
                    device["initial_values"]
                        ["primary_segment_outlet_temperature_k"] =
                            std::move(temperatures);
                }
                next_device_value += descriptor.variables.size();
                for (const auto& input : descriptor.inputs) {
                    device["inputs"].push_back({
                        {"id", input.id},
                        {"unit", input.unit},
                        {"nominal_scale", input.nominal_scale},
                        {"minimum", input.minimum},
                        {"maximum", input.maximum},
                    });
                }
                for (const auto& variable : descriptor.variables) {
                    std::string measurement_id = variable.id;
                    std::string unit = variable.unit;
                    double nominal_scale = variable.nominal_scale;
                    double minimum = variable.minimum;
                    double maximum = variable.maximum;
                    std::string source = "equation_variable";
                    if (descriptor.type_id ==
                            "double_inertia_torsional_shaft_v1" &&
                        (variable.id == "driver_speed_rad_s" ||
                         variable.id == "load_speed_rad_s")) {
                        measurement_id = variable.id == "driver_speed_rad_s"
                            ? "driver_speed_rpm"
                            : "load_speed_rpm";
                        unit = "rpm";
                        const double conversion =
                            pts::model::rotational_speed_rad_s_to_rpm(1.0);
                        nominal_scale *= conversion;
                        minimum *= conversion;
                        maximum *= conversion;
                        source = "engineering_alias";
                    }
                    device["measurements"].push_back({
                        {"id", measurement_id},
                        {"canonical_id", variable.id},
                        {"source", source},
                        {"unit", unit},
                        {"nominal_scale", nominal_scale},
                        {"minimum", minimum},
                        {"maximum", maximum},
                        {"direct_controller_compatible", true},
                        {"combined_controller_compatible", true},
                    });
                }
                for (const auto& measurement :
                     descriptor.control_measurements) {
                    device["control_measurements"].push_back({
                        {"id", measurement.id},
                        {"unit", measurement.unit},
                        {"minimum", measurement.minimum},
                        {"maximum", measurement.maximum},
                    });
                    device["measurements"].push_back({
                        {"id", measurement.id},
                        {"canonical_id", measurement.id},
                        {"source", "engineering_control_measurement"},
                        {"unit", measurement.unit},
                        {"minimum", measurement.minimum},
                        {"maximum", measurement.maximum},
                        {"direct_controller_compatible", false},
                        {"combined_controller_compatible", true},
                    });
                }
                if (descriptor.internal_solve_partition.has_value()) {
                    ++internal_solve_candidate_count;
                    const bool static_condensation_trial =
                        descriptor.internal_solve_partition->
                            static_condensation_trial_enabled;
                    device["static_condensation_trial"] =
                        static_condensation_trial;
                    if (static_condensation_trial) {
                        ++static_condensation_trial_count;
                    }
                    device["internal_solve_variable_count"] =
                        descriptor.internal_solve_partition->
                            variable_indices.size();
                    device["internal_solve_equation_count"] =
                        descriptor.internal_solve_partition->
                            equation_indices.size();
                }
                devices.push_back(std::move(device));
                } catch (const std::exception& error) {
                    throw std::runtime_error(
                        "cannot inspect initial state of equipment '" +
                        compiled.device_ids[block] + "' (" +
                        descriptor.type_id + "): " + error.what());
                }
            }
            nlohmann::json pipe_segment_initial_states = nlohmann::json::array();
            for (std::size_t node = 0U;
                 node < compiled.initial_state.nodes.size(); ++node) {
                const auto& state = compiled.initial_state.nodes[node];
                try {
                    pipe_segment_initial_states.push_back({
                        {"id", compiled.pipe_segment_ids[node]},
                        {"pressure_pa", state.pressure_pa},
                        {"void_fraction", state.void_fraction},
                        {"vapor_enthalpy_j_kg", state.vapor_enthalpy_j_kg},
                        {"liquid_enthalpy_j_kg", state.liquid_enthalpy_j_kg},
                        {"vapor_temperature_k",
                         phase_property_backend_for_node(compiled, node).evaluate({
                             thermo::Phase::vapor, state.pressure_pa,
                             state.vapor_enthalpy_j_kg}).temperature_k},
                        {"liquid_temperature_k",
                         phase_property_backend_for_node(compiled, node).evaluate({
                             thermo::Phase::liquid, state.pressure_pa,
                             state.liquid_enthalpy_j_kg}).temperature_k},
                    });
                } catch (const std::exception& error) {
                    throw std::runtime_error(
                        "cannot inspect initial state of pipe segment '" +
                        compiled.pipe_segment_ids[node] + "': " + error.what());
                }
            }
            if (static_condensation_trial_count != 0U) {
                pts::solver::FiveEquationNetworkStepper structure_stepper(
                    compiled.network);
                structure_stepper.configure_static_condensation_trial();
                static_condensation_structure =
                    structure_stepper.static_condensation_trial_structure();
            }
            nlohmann::json boundaries = nlohmann::json::array();
            for (const auto& boundary : compiled.boundary_ports) {
                nlohmann::json item{
                    {"id", boundary.id},
                    {"kind", boundary.kind ==
                            pts::model::BoundaryPortKind::prescribed_state
                         ? "prescribed_state"
                         : "prescribed_flow_state"},
                    {"pipe_segment_id", compiled.pipe_segment_ids.at(boundary.node_index)},
                };
                if (boundary.flow_index.has_value()) {
                    item["flow_id"] =
                        compiled.flow_ids.at(*boundary.flow_index);
                }
                boundaries.push_back(std::move(item));
            }
            nlohmann::json fluid_systems = nlohmann::json::array();
            for (const auto& system : compiled.fluid_systems) {
                fluid_systems.push_back({
                    {"id", system.id},
                    {"medium", std::string(
                        pts::solver::fluid_medium_id(system.medium))},
                    {"property_backend", system.property_backend_id},
                });
            }
            const std::string property_backend =
                compiled.fluid_systems.size() == 1U
                ? compiled.fluid_systems.front().property_backend_id
                : compiled.fluid_systems.empty() ? "unspecified" : "multiple";
            const pts::model::ModelPackResolution model_packs =
                pts::model::resolve_compiled_model_packs(compiled);
            nlohmann::json equation_system{
                {"degree_of_freedom_count", degree_of_freedom_count},
                {"equation_count", degree_of_freedom_count},
                {"device_scalar_count",
                 compiled.initial_state.device_values.size()},
                {"runtime_solve_mode", "monolithic_newton_klu"},
                {"internal_solve_candidate_count",
                 internal_solve_candidate_count},
                {"static_condensation_trial_count",
                 static_condensation_trial_count},
            };
            if (static_condensation_structure.has_value()) {
                equation_system["static_condensation_trial"] = {
                    {"full_dimension",
                     static_condensation_structure->full_dimension},
                    {"full_nonzero_count",
                     static_condensation_structure->full_nonzero_count},
                    {"internal_dimension",
                     static_condensation_structure->internal_dimension},
                    {"reduced_dimension",
                     static_condensation_structure->reduced_dimension},
                    {"reduced_nonzero_count",
                     static_condensation_structure->reduced_nonzero_count},
                };
            }
            const nlohmann::json report{
                {"schema_version", 2},
                {"model_id", compiled.model_id},
                {"property_backend", property_backend},
                {"model_packs",
                 pts::model::make_model_pack_resolution_document(model_packs)},
                {"fluid_systems", std::move(fluid_systems)},
                {"topology", {
                    {"pipe_segment_count", compiled.network.nodes.size()},
                    {"flow_count", compiled.network.flows.size()},
                    {"wall_count", compiled.network.heat_walls.size()},
                    {"physical_device_count", physical_device_count},
                    {"physical_connection_count", connection_count},
                }},
                {"equation_system", std::move(equation_system)},
                {"pipe_segment_initial_states", std::move(pipe_segment_initial_states)},
                {"devices", std::move(devices)},
                {"boundary_ports", std::move(boundaries)},
            };
            const std::string serialized = report.dump(2) + "\n";
            if (inspection_output.empty()) {
                return {.standard_document = serialized};
            }
            ensure_parent_directory(inspection_output);
            std::ofstream stream(inspection_output, std::ios::trunc);
            if (!stream) {
                throw std::runtime_error(
                    "cannot create model inspection report: " +
                    inspection_output.string());
            }
            stream << serialized;
            if (!stream) {
                throw std::runtime_error(
                    "cannot write model inspection report: " +
                    inspection_output.string());
            }
            CommandResult result{
                .report = {.headline = "PASS model inspect"},
            };
            add_summary_field(result.report, "Model ID", compiled.model_id);
            add_summary_field(
                result.report,
                "Equation system",
                std::to_string(degree_of_freedom_count) +
                    " degrees of freedom");
            add_summary_field(
                result.report,
                "Equipment",
                std::to_string(physical_device_count) + " devices, " +
                    std::to_string(connection_count) + " connections");
            add_summary_field(
                result.report,
                "Model packs",
                std::to_string(model_packs.inferred_user_pack_ids.size()) +
                    " inferred user packs, " +
                    std::to_string(model_packs.resolved_pack_ids.size()) +
                    " resolved packs");
            add_summary_field(
                result.report,
                "Inspection report",
                inspection_output.string());
            return result;
}

}  // namespace pts::application


