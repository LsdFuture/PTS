#include "pts/runtime/operator_controls.hpp"

#include "pts/model/engineering_results.hpp"

#include <algorithm>
#include <limits>
#include <stdexcept>
#include <string>
#include <unordered_map>
#include <unordered_set>
#include <utility>

namespace pts::runtime {

namespace {

using Json = nlohmann::json;

struct InputMetadata {
    double initial{};
    double minimum{};
    double maximum{};
    double maximum_rise_rate_per_s{
        std::numeric_limits<double>::infinity()};
    double maximum_fall_rate_per_s{
        std::numeric_limits<double>::infinity()};
    std::string display_name_zh;
    std::string description_zh;
    std::string unit;
};

const InputMetadata& require_input_metadata(
    const std::unordered_map<std::string, InputMetadata>& metadata,
    const std::string& id,
    const std::string& context) {
    const auto input = metadata.find(id);
    if (input == metadata.end()) {
        throw std::invalid_argument(
            context + " references an unknown runtime input: " + id);
    }
    return input->second;
}

const solver::EquationBlockInputDefinition& device_input_definition(
    const model::CompiledNetwork& network,
    const std::string& device_id,
    const std::string& input_id) {
    const auto device =
        std::ranges::find(network.device_ids, device_id);
    if (device == network.device_ids.end()) {
        throw std::invalid_argument(
            "operator control references an unknown device: " + device_id);
    }
    const std::size_t block = static_cast<std::size_t>(
        std::distance(network.device_ids.begin(), device));
    const auto& descriptor =
        network.network.equation_blocks.at(block)->descriptor();
    const auto input = std::ranges::find(
        descriptor.inputs, input_id,
        &solver::EquationBlockInputDefinition::id);
    if (input == descriptor.inputs.end()) {
        throw std::invalid_argument(
            "operator control references an unknown device input: " +
            device_id + "." + input_id);
    }
    return *input;
}

Json operating_state_values(
    const Json& scenario,
    const std::string& input_id,
    const InputMetadata& metadata) {
    std::vector<double> values{metadata.initial};
    if (scenario.contains("events") && scenario.at("events").is_array()) {
        for (const Json& event : scenario.at("events")) {
            if (event.is_object() &&
                event.value("input_id", std::string{}) == input_id &&
                event.contains("value") && event.at("value").is_number()) {
                values.push_back(event.at("value").get<double>());
            }
        }
    }
    values.push_back(metadata.minimum);
    values.push_back(metadata.maximum);
    std::ranges::sort(values);
    values.erase(
        std::unique(values.begin(), values.end()), values.end());
    Json result = Json::array();
    for (const double value : values) {
        std::string label;
        if (value == metadata.minimum) {
            label = "停运";
        } else if (value == metadata.maximum) {
            label = "全部投入";
        } else {
            label = "部分投入";
        }
        result.push_back({{"value", value}, {"label", std::move(label)}});
    }
    return result;
}

Json field_catalog(
    const std::string& role,
    const std::string& input_id,
    const std::string& label,
    const std::string& unit,
    const InputMetadata& metadata) {
    Json field{
        {"role", role},
        {"input_id", input_id},
        {"label", metadata.display_name_zh.empty()
             ? label
             : metadata.display_name_zh},
        {"unit", metadata.unit.empty() ? unit : metadata.unit},
        {"initial_value", metadata.initial},
        {"minimum", metadata.minimum},
        {"maximum", metadata.maximum},
    };
    if (std::isfinite(metadata.maximum_rise_rate_per_s)) {
        field["maximum_rise_rate_per_s"] =
            metadata.maximum_rise_rate_per_s;
    }
    if (std::isfinite(metadata.maximum_fall_rate_per_s)) {
        field["maximum_fall_rate_per_s"] =
            metadata.maximum_fall_rate_per_s;
    }
    if (!metadata.description_zh.empty()) {
        field["description"] = metadata.description_zh;
    }
    return field;
}

}  // namespace

PreparedOperatorControls prepare_operator_controls(
    const model::CompiledNetwork& network,
    const Json& scenario_document) {
    if (!scenario_document.is_object() ||
        scenario_document.value("schema_version", 0) != 2) {
        throw std::invalid_argument(
            "operator controls require a schema-v2 scenario");
    }
    PreparedOperatorControls prepared{
        .scenario_document = scenario_document,
        .catalog = {
            {"schema_version", 1},
            {"model_id", network.model_id},
            {"controls", Json::array()},
        },
    };
    const Json& scenario = prepared.scenario_document;
    const Json& inputs = scenario.at("inputs");
    const Json& controllers = scenario.at("controllers");
    const Json& device_commands = scenario.at("device_commands");
    const Json& boundary_controls =
        scenario.at("operator_boundary_controls");
    if (!inputs.is_array() || !controllers.is_array() ||
        !device_commands.is_array() || !boundary_controls.is_array()) {
        throw std::invalid_argument(
            "operator controls require array inputs, controllers, and "
            "device_commands, and operator_boundary_controls");
    }

    std::unordered_set<std::string> input_ids;
    std::unordered_map<std::string, InputMetadata> input_metadata;
    for (const Json& input : inputs) {
        const std::string id = input.at("id").get<std::string>();
        if (!input_ids.emplace(id).second) {
            throw std::invalid_argument("duplicate runtime input id: " + id);
        }
        input_metadata.emplace(id, InputMetadata{
            input.at("initial_value").get<double>(),
            input.at("minimum").get<double>(),
            input.at("maximum").get<double>(),
            input.value(
                "maximum_rise_rate_per_s",
                std::numeric_limits<double>::infinity()),
            input.value(
                "maximum_fall_rate_per_s",
                std::numeric_limits<double>::infinity()),
            input.value("display_name_zh", ""),
            input.value("description_zh", ""),
            input.value("unit", ""),
        });
    }

    std::unordered_set<std::string> controller_auxiliary_inputs;
    std::unordered_set<std::string> automatically_controlled_boundaries;
    for (const Json& controller : controllers) {
        const std::string type = controller.at("type").get<std::string>();
        if (type == "pi_boundary_flow" ||
            type == "threshold_interlock_to_inputs") {
            continue;
        }
        const std::string controller_id =
            controller.at("id").get<std::string>();
        std::string target_kind;
        std::string target_id;
        std::string target_input;
        std::string output_unit{"1"};
        if (controller.contains("output_device_id")) {
            target_kind = "device";
            target_id =
                controller.at("output_device_id").get<std::string>();
            target_input =
                controller.at("output_device_input").get<std::string>();
            output_unit = device_input_definition(
                network, target_id, target_input).unit;
        } else {
            target_kind = "boundary";
            target_id =
                controller.at("output_boundary_id").get<std::string>();
            automatically_controlled_boundaries.emplace(target_id);
            target_input = "liquid_enthalpy_offset";
            output_unit = "J/kg";
        }

        Json fields = Json::array();
        const bool has_mode = controller.contains("automatic_mode_input_id");
        const bool has_manual = controller.contains("manual_output_input_id");
        if (has_mode != has_manual) {
            throw std::invalid_argument(
                "controller " + controller_id +
                " must explicitly define automatic_mode_input_id and "
                "manual_output_input_id together");
        }
        if (has_mode) {
            const std::string mode_input_id =
                controller.at("automatic_mode_input_id").get<std::string>();
            const std::string manual_input_id =
                controller.at("manual_output_input_id").get<std::string>();
            controller_auxiliary_inputs.emplace(mode_input_id);
            controller_auxiliary_inputs.emplace(manual_input_id);
            fields.push_back(field_catalog(
                "mode", mode_input_id, "控制方式", "1",
                require_input_metadata(
                    input_metadata, mode_input_id,
                    "controller " + controller_id)));
            fields.push_back(field_catalog(
                "manual", manual_input_id, "手动输出", output_unit,
                require_input_metadata(
                    input_metadata, manual_input_id,
                    "controller " + controller_id)));
        }
        if (controller.contains("setpoint_input_id")) {
            const std::string setpoint_input_id =
                controller.at("setpoint_input_id").get<std::string>();
            std::string setpoint_label{"自动给定值"};
            std::string setpoint_unit;
            if (type ==
                "pi_pipe_segment_measurement_to_boundary_liquid_enthalpy_offset") {
                setpoint_label = "管段测量给定值";
                const std::string measurement_id = controller.value(
                    "measurement_variable", std::string{"pressure_pa"});
                if (const auto measurement =
                        model::engineering_node_measurement_from_id(
                            measurement_id);
                    measurement.has_value()) {
                    setpoint_unit = std::string{
                        model::engineering_node_measurement_unit(*measurement)};
                }
            }
            controller_auxiliary_inputs.emplace(setpoint_input_id);
            fields.push_back(field_catalog(
                "setpoint", setpoint_input_id, setpoint_label, setpoint_unit,
                require_input_metadata(
                    input_metadata, setpoint_input_id,
                    "controller " + controller_id)));
        }
        if (fields.empty()) {
            continue;
        }
        prepared.catalog["controls"].push_back({
            {"id", "controller:" + controller_id},
            {"kind", "automatic"},
            {"title", controller.value("display_name_zh", controller_id)},
            {"controller_id", controller_id},
            {"target_kind", target_kind},
            {"target_id", target_id},
            {"target_input", target_input},
            {"fields", std::move(fields)},
        });
    }

    for (const Json& command : device_commands) {
        const std::string input_id =
            command.at("input_id").get<std::string>();
        if (controller_auxiliary_inputs.contains(input_id)) {
            continue;
        }
        const auto& metadata = input_metadata.at(input_id);
        const bool declared_fixed =
            !(metadata.minimum < metadata.maximum) ||
            (input_id.starts_with("zero_") && metadata.initial == 0.0) ||
            metadata.display_name_zh.find("固定值") != std::string::npos;
        if (declared_fixed) {
            throw std::invalid_argument(
                "fixed device inputs must use the equation-block default "
                "and must not be listed as runtime commands: " + input_id);
        }
        const std::string device_id =
            command.at("device_id").get<std::string>();
        std::string device_input;
        if (command.contains("device_input")) {
            device_input =
                command.at("device_input").get<std::string>();
        } else {
            const auto device =
                std::ranges::find(network.device_ids, device_id);
            const std::size_t block = static_cast<std::size_t>(
                std::distance(network.device_ids.begin(), device));
            const auto& descriptor =
                network.network.equation_blocks.at(block)->descriptor();
            if (descriptor.inputs.size() != 1U) {
                throw std::invalid_argument(
                    "operator manual control requires a named device input");
            }
            device_input = descriptor.inputs.front().id;
        }
        const auto& definition =
            device_input_definition(network, device_id, device_input);
        Json value_field = field_catalog(
            "value", input_id, device_input, definition.unit, metadata);
        if (device_input == "running_command") {
            value_field["control_style"] = "operating_state";
            value_field["allowed_values"] =
                operating_state_values(scenario, input_id, metadata);
        }
        prepared.catalog["controls"].push_back({
            {"id", "device:" + device_id + "." + device_input},
            {"kind", "manual"},
            {"title", metadata.display_name_zh.empty()
                ? device_id
                : metadata.display_name_zh},
            {"target_kind", "device"},
            {"target_id", device_id},
            {"target_input", device_input},
            {"fields", Json::array({std::move(value_field)})},
        });
    }

    for (const Json& boundary_control : boundary_controls) {
        const std::string boundary_id =
            boundary_control.at("boundary_id").get<std::string>();
        if (automatically_controlled_boundaries.contains(boundary_id)) {
            throw std::invalid_argument(
                "operator boundary control conflicts with an automatic "
                "controller output: " + boundary_id);
        }
        const std::string active_id =
            boundary_control.at("active_input_id").get<std::string>();
        const std::string pressure_id =
            boundary_control.at("pressure_input_id").get<std::string>();
        const std::string basis =
            boundary_control.at("state_basis").get<std::string>();
        (void)require_input_metadata(
            input_metadata, active_id,
            "operator boundary " + boundary_id);
        Json fields = Json::array({
            field_catalog(
                "pressure", pressure_id, "压力", "Pa",
                require_input_metadata(
                    input_metadata, pressure_id,
                    "operator boundary " + boundary_id)),
        });
        if (basis == "pressure_temperature") {
            const std::string temperature_id =
                boundary_control.at("temperature_input_id")
                    .get<std::string>();
            fields.push_back(field_catalog(
                "temperature", temperature_id, "温度", "K",
                require_input_metadata(
                    input_metadata, temperature_id,
                    "operator boundary " + boundary_id)));
        } else if (basis == "pressure_equilibrium_quality") {
            const std::string quality_id =
                boundary_control.at("quality_input_id").get<std::string>();
            fields.push_back(field_catalog(
                "quality", quality_id, "热平衡含汽率", "",
                require_input_metadata(
                    input_metadata, quality_id,
                    "operator boundary " + boundary_id)));
        } else {
            throw std::invalid_argument(
                "operator boundary " + boundary_id +
                " has an unsupported state_basis: " + basis);
        }
        if (boundary_control.contains("mass_flow_input_id")) {
            const std::string flow_id =
                boundary_control.at("mass_flow_input_id").get<std::string>();
            fields.push_back(field_catalog(
                "mass_flow", flow_id, "质量流量", "kg/s",
                require_input_metadata(
                    input_metadata, flow_id,
                    "operator boundary " + boundary_id)));
        }
        prepared.catalog["controls"].push_back({
            {"id", "boundary:" + boundary_id},
            {"kind", "boundary_manual"},
            {"title", boundary_id},
            {"target_kind", "boundary"},
            {"target_id", boundary_id},
            {"activation_input_id", active_id},
            {"fields", std::move(fields)},
        });
    }

    // A shared operation bundle drives several controllers or devices. Keep
    // one editable copy of its inputs, retaining every target for the viewer.
    // Only identical complete bundles may merge: matching a setpoint alone
    // must not accidentally couple independent manual/automatic switches.
    Json unique_controls = Json::array();
    std::unordered_map<std::string, std::size_t> shared_bundles;
    const auto target_of = [](const Json& control) {
        return Json{{"control_id", control.at("id")},
                    {"title", control.at("title")},
                    {"kind", control.at("target_kind")},
                    {"id", control.at("target_id")},
                    {"input", control.at("target_input")}};
    };
    for (const auto& control : prepared.catalog.at("controls")) {
        if (control.at("kind") == "automatic" || control.at("kind") == "manual") {
            const auto key = control.at("kind").dump() + control.at("fields").dump();
            const auto existing = shared_bundles.find(key);
            if (existing != shared_bundles.end()) {
                auto& group = unique_controls.at(existing->second);
                if (!group.contains("targets")) {
                    group["targets"] = Json::array({target_of(group)});
                }
                group["targets"].push_back(target_of(control));
                if (group.at("title") != control.at("title")) {
                    group["title"] = group.at("title").get<std::string>() +
                        " / " + control.at("title").get<std::string>();
                }
                continue;
            }
            shared_bundles.emplace(key, unique_controls.size());
        }
        unique_controls.push_back(control);
    }
    prepared.catalog["controls"] = std::move(unique_controls);
    return prepared;
}

}  // namespace pts::runtime
