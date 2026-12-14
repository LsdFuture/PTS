#include "pts/runtime/runtime_program_compiler.hpp"

#include "pts/model/engineering_input.hpp"

#include <algorithm>
#include <cmath>
#include <initializer_list>
#include <limits>
#include <ranges>
#include <string>
#include <unordered_map>
#include <unordered_set>

namespace pts::runtime {
namespace {

using Json = nlohmann::json;

[[noreturn]] void fail(const std::string& message) {
    throw model::ModelCompileError("runtime program: " + message);
}

void require_object(const Json& value, const std::string_view context) {
    if (!value.is_object()) {
        fail(std::string(context) + " must be an object");
    }
}

void require_array(const Json& value, const std::string_view context) {
    if (!value.is_array()) {
        fail(std::string(context) + " must be an array");
    }
}

void require_only_fields(
    const Json& object,
    const std::initializer_list<std::string_view> allowed,
    const std::string_view context) {
    require_object(object, context);
    for (const auto& [name, value] : object.items()) {
        static_cast<void>(value);
        if (std::ranges::find(allowed, name) == allowed.end()) {
            fail("unexpected property '" + name + "' in " + std::string(context));
        }
    }
}

const Json& require_field(
    const Json& object,
    const std::string_view name,
    const std::string_view context) {
    require_object(object, context);
    if (!object.contains(name)) {
        fail("missing property '" + std::string(name) + "' in " +
             std::string(context));
    }
    return object.at(name);
}

std::string require_string(
    const Json& object,
    const std::string_view name,
    const std::string_view context) {
    const Json& value = require_field(object, name, context);
    if (!value.is_string() || value.get_ref<const std::string&>().empty()) {
        fail("property '" + std::string(name) + "' in " + std::string(context) +
             " must be a non-empty string");
    }
    return value.get<std::string>();
}

double require_number(
    const Json& object,
    const std::string_view name,
    const std::string_view context) {
    const Json& value = require_field(object, name, context);
    if (!value.is_number()) {
        fail("property '" + std::string(name) + "' in " + std::string(context) +
             " must be numeric");
    }
    const double result = value.get<double>();
    if (!std::isfinite(result)) {
        fail("property '" + std::string(name) + "' in " + std::string(context) +
             " must be finite");
    }
    return result;
}

std::uint64_t require_u64(
    const Json& object,
    const std::string_view name,
    const std::string_view context) {
    const Json& value = require_field(object, name, context);
    if (value.is_number_unsigned()) {
        return value.get<std::uint64_t>();
    }
    if (!value.is_number_integer() || value.get<std::int64_t>() < 0) {
        fail("property '" + std::string(name) + "' in " + std::string(context) +
             " must be a non-negative integer");
    }
    return static_cast<std::uint64_t>(value.get<std::int64_t>());
}

int require_int(
    const Json& object,
    const std::string_view name,
    const std::string_view context) {
    const Json& value = require_field(object, name, context);
    if (!value.is_number_integer()) {
        fail("property '" + std::string(name) + "' in " + std::string(context) +
             " must be an integer");
    }
    const auto result = value.get<std::int64_t>();
    if (result < std::numeric_limits<int>::min() ||
        result > std::numeric_limits<int>::max()) {
        fail("property '" + std::string(name) + "' in " + std::string(context) +
             " is outside the supported integer range");
    }
    return static_cast<int>(result);
}

bool close(const double left, const double right) {
    return std::abs(left - right) <=
        1.0e-12 * std::max({1.0, std::abs(left), std::abs(right)});
}

std::uint64_t exact_cycle(
    const double time_s,
    const double step_s,
    const std::string_view context) {
    if (time_s < 0.0) {
        fail(std::string(context) + " must be non-negative");
    }
    const double exact = time_s / step_s;
    const double rounded = std::round(exact);
    if (!close(exact, rounded) ||
        rounded > static_cast<double>(std::numeric_limits<std::uint64_t>::max())) {
        fail(std::string(context) + " must be an exact multiple of sample_period_s");
    }
    return static_cast<std::uint64_t>(rounded);
}

double initial_node_engineering_measurement(
    const model::CompiledNetwork& network,
    const core::ModelState& state,
    const std::size_t node_index,
    const model::EngineeringNodeMeasurement measurement,
    std::vector<std::optional<model::EngineeringNodeResult>>& cache) {
    const core::NodeState& node = state.nodes.at(node_index);
    switch (measurement) {
        case model::EngineeringNodeMeasurement::pressure_pa:
            return node.pressure_pa;
        case model::EngineeringNodeMeasurement::vapor_volume_fraction:
            return node.void_fraction;
        case model::EngineeringNodeMeasurement::vapor_present:
            return node.void_fraction > 0.0 ? 1.0 : 0.0;
        case model::EngineeringNodeMeasurement::liquid_present:
            return node.void_fraction < 1.0 ? 1.0 : 0.0;
        default:
            break;
    }
    std::optional<model::EngineeringNodeResult>& cached = cache.at(node_index);
    if (!cached.has_value()) {
        const auto& properties =
            model::phase_property_backend_for_node(network, node_index);
        const thermo::PhaseState vapor = properties.evaluate({
            thermo::Phase::vapor,
            node.pressure_pa,
            node.vapor_enthalpy_j_kg,
        });
        const thermo::PhaseState liquid = properties.evaluate({
            thermo::Phase::liquid,
            node.pressure_pa,
            node.liquid_enthalpy_j_kg,
        });
        const thermo::SaturationState saturation =
            properties.evaluate_saturation(node.pressure_pa);
        cached = model::make_engineering_node_result(
            node,
            network.network.nodes.at(node_index).volume_m3,
            vapor,
            liquid,
            saturation);
    }
    return model::engineering_node_measurement_value(*cached, measurement);
}

}  // namespace

CompiledRuntimeProgram compile_runtime_program(
    const model::CompiledNetwork& network,
    const Json& scenario_document) {
    require_only_fields(
        scenario_document,
        {"schema_version", "duration_s", "sample_period_s", "boundary_programs",
         "inputs", "events", "device_commands", "device_input_programs",
         "controllers", "operator_boundary_controls"},
        "scenario");
    const Json& version = require_field(scenario_document, "schema_version", "scenario");
    if ((!version.is_number_integer() && !version.is_number_unsigned()) ||
        version.get<std::int64_t>() != 2) {
        fail("scenario schema_version must be integer 2");
    }

    CompiledRuntimeProgram result;
    result.duration_s_ = require_number(scenario_document, "duration_s", "scenario");
    result.sample_period_s_ =
        require_number(scenario_document, "sample_period_s", "scenario");
    if (result.duration_s_ <= 0.0 || !close(result.sample_period_s_, 0.02)) {
        fail("duration must be positive and sample_period_s must equal 0.02");
    }
    result.duration_cycles_ = exact_cycle(
        result.duration_s_, result.sample_period_s_, "duration_s");
    if (result.duration_cycles_ == 0U) {
        fail("duration_s must contain at least one external cycle");
    }

    Json boundary_document{
        {"schema_version", 1},
        {"duration_s", result.duration_s_},
        {"sample_period_s", result.sample_period_s_},
        {"boundary_programs",
         require_field(scenario_document, "boundary_programs", "scenario")},
    };
    result.boundary_program_ =
        model::compile_boundary_program(network, boundary_document);

    const Json& inputs = require_field(scenario_document, "inputs", "scenario");
    require_array(inputs, "scenario.inputs");
    if (inputs.size() > 256U) {
        fail("scenario.inputs must contain at most 256 definitions");
    }
    std::unordered_map<std::string, std::size_t> input_indices;
    result.inputs_.reserve(inputs.size());
    result.state_.input_latches.reserve(inputs.size());
    for (std::size_t index = 0; index < inputs.size(); ++index) {
        const Json& input = inputs[index];
        const std::string context = "scenario.inputs[" + std::to_string(index) + "]";
        require_only_fields(
            input,
            {"id", "initial_value", "minimum", "maximum", "initial_sequence",
             "maximum_rise_rate_per_s", "maximum_fall_rate_per_s",
             "display_name_zh", "description_zh", "unit"},
            context);
        for (const std::string_view field :
             {"display_name_zh", "description_zh", "unit"}) {
            if (input.contains(field) &&
                require_string(input, std::string(field), context).empty()) {
                fail(context + "." + std::string(field) +
                     " must be a non-empty string");
            }
        }
        const std::string id = require_string(input, "id", context);
        const double minimum = require_number(input, "minimum", context);
        const double maximum = require_number(input, "maximum", context);
        const double initial = require_number(input, "initial_value", context);
        const std::uint64_t sequence =
            require_u64(input, "initial_sequence", context);
        const double maximum_rise_rate_per_s =
            input.contains("maximum_rise_rate_per_s")
            ? require_number(
                  input, "maximum_rise_rate_per_s", context)
            : std::numeric_limits<double>::infinity();
        const double maximum_fall_rate_per_s =
            input.contains("maximum_fall_rate_per_s")
            ? require_number(
                  input, "maximum_fall_rate_per_s", context)
            : std::numeric_limits<double>::infinity();
        if (minimum > maximum || initial < minimum || initial > maximum) {
            fail(context + " has an invalid range or initial value");
        }
        if (maximum_rise_rate_per_s <= 0.0 ||
            maximum_fall_rate_per_s <= 0.0) {
            fail(context + " input change rates must be positive");
        }
        if (!input_indices.emplace(id, index).second) {
            fail("duplicate runtime input id: " + id);
        }
        result.inputs_.push_back({
            id,
            minimum,
            maximum,
            maximum_rise_rate_per_s,
            maximum_fall_rate_per_s,
        });
        result.state_.input_latches.push_back({
            .value = initial,
            .sequence = sequence,
        });
    }

    const Json empty_operator_boundary_controls = Json::array();
    const Json& operator_boundary_controls =
        scenario_document.contains("operator_boundary_controls")
        ? scenario_document.at("operator_boundary_controls")
        : empty_operator_boundary_controls;
    require_array(
        operator_boundary_controls,
        "scenario.operator_boundary_controls");
    std::unordered_map<std::string, std::size_t>
        operator_boundary_indices;
    for (std::size_t index = 0U;
         index < network.boundary_ports.size();
         ++index) {
        operator_boundary_indices.emplace(
            network.boundary_ports[index].id, index);
    }
    std::unordered_set<std::size_t> operator_controlled_boundaries;
    result.operator_boundary_controls_.reserve(
        operator_boundary_controls.size());
    for (std::size_t index = 0U;
         index < operator_boundary_controls.size();
         ++index) {
        const Json& control = operator_boundary_controls[index];
        const std::string context =
            "scenario.operator_boundary_controls[" +
            std::to_string(index) + "]";
        require_only_fields(
            control,
            {"boundary_id", "active_input_id", "state_basis",
             "pressure_input_id", "temperature_input_id",
             "quality_input_id", "mass_flow_input_id"},
            context);
        const std::string boundary_id =
            require_string(control, "boundary_id", context);
        const auto boundary =
            operator_boundary_indices.find(boundary_id);
        if (boundary == operator_boundary_indices.end()) {
            fail(context + " references an unknown boundary");
        }
        if (!operator_controlled_boundaries.emplace(
                boundary->second).second) {
            fail(context + " duplicates an operator boundary");
        }
        const auto find_operator_input =
            [&](const std::string_view field) {
                const std::string input_id =
                    require_string(control, field, context);
                const auto input = input_indices.find(input_id);
                if (input == input_indices.end()) {
                    fail(
                        context + " references an unknown input: " +
                        input_id);
                }
                return input->second;
            };
        CompiledRuntimeProgram::OperatorBoundaryDefinition definition;
        definition.boundary_index = boundary->second;
        definition.active_input_index =
            find_operator_input("active_input_id");
        definition.pressure_input_index =
            find_operator_input("pressure_input_id");
        const auto& active_definition =
            result.inputs_[definition.active_input_index];
        if (active_definition.minimum < 0.0 ||
            active_definition.maximum > 1.0 ||
            active_definition.minimum > 0.5 ||
            active_definition.maximum < 0.5) {
            fail(context + " active input must span 0.5 within [0,1]");
        }
        const std::string basis =
            require_string(control, "state_basis", context);
        if (basis == "pressure_temperature") {
            if (!control.contains("temperature_input_id") ||
                control.contains("quality_input_id")) {
                fail(
                    context +
                    " pressure_temperature requires only "
                    "temperature_input_id");
            }
            definition.basis =
                CompiledRuntimeProgram::OperatorBoundaryBasis::
                    pressure_temperature;
            definition.temperature_input_index =
                find_operator_input("temperature_input_id");
        } else if (basis == "pressure_equilibrium_quality") {
            if (!control.contains("quality_input_id") ||
                control.contains("temperature_input_id")) {
                fail(
                    context +
                    " pressure_equilibrium_quality requires only "
                    "quality_input_id");
            }
            definition.basis =
                CompiledRuntimeProgram::OperatorBoundaryBasis::
                    pressure_equilibrium_quality;
            definition.quality_input_index =
                find_operator_input("quality_input_id");
        } else {
            fail(context + " has an unsupported state_basis");
        }
        if (control.contains("mass_flow_input_id")) {
            const model::BoundaryPort& port =
                network.boundary_ports[boundary->second];
            if (!port.flow_index.has_value()) {
                fail(
                    context +
                    " mass-flow input requires a prescribed-flow boundary");
            }
            definition.mass_flow_input_index =
                find_operator_input("mass_flow_input_id");
        }
        result.operator_boundary_controls_.push_back(
            std::move(definition));
    }

    const Json& events = require_field(scenario_document, "events", "scenario");
    require_array(events, "scenario.events");
    if (events.size() > 4096U) {
        fail("scenario.events exceeds the 4096-event first-release limit");
    }
    std::unordered_map<std::string, bool> event_ids;
    result.events_.reserve(events.size());
    for (std::size_t index = 0; index < events.size(); ++index) {
        const Json& event = events[index];
        const std::string context = "scenario.events[" + std::to_string(index) + "]";
        require_only_fields(
            event,
            {"event_time_s", "priority", "stable_id", "input_id", "value",
             "sequence"},
            context);
        const double event_time = require_number(event, "event_time_s", context);
        const std::uint64_t cycle = exact_cycle(
            event_time, result.sample_period_s_, context + ".event_time_s");
        if (cycle >= result.duration_cycles_) {
            fail(context + ".event_time_s must precede duration_s");
        }
        const std::string stable_id = require_string(event, "stable_id", context);
        if (!event_ids.emplace(stable_id, true).second) {
            fail("duplicate event stable_id: " + stable_id);
        }
        const std::string input_id = require_string(event, "input_id", context);
        const auto input = input_indices.find(input_id);
        if (input == input_indices.end()) {
            fail(context + " references an unknown input: " + input_id);
        }
        const double value = require_number(event, "value", context);
        const auto& definition = result.inputs_[input->second];
        if (value < definition.minimum || value > definition.maximum) {
            fail(context + ".value is outside the input range");
        }
        result.events_.push_back({
            .cycle = cycle,
            .priority = require_int(event, "priority", context),
            .stable_id = stable_id,
            .input_index = input->second,
            .value = value,
            .sequence = require_u64(event, "sequence", context),
        });
    }
    std::ranges::sort(result.events_, [](const auto& left, const auto& right) {
        if (left.cycle != right.cycle) {
            return left.cycle < right.cycle;
        }
        if (left.priority != right.priority) {
            return left.priority < right.priority;
        }
        return left.stable_id < right.stable_id;
    });
    std::vector<std::uint64_t> newest_sequence;
    newest_sequence.reserve(result.state_.input_latches.size());
    for (const InputLatchRuntimeState& latch : result.state_.input_latches) {
        newest_sequence.push_back(latch.sequence);
    }
    for (const auto& event : result.events_) {
        if (event.sequence <= newest_sequence[event.input_index]) {
            fail("event sequences must increase in execution order for each input");
        }
        newest_sequence[event.input_index] = event.sequence;
    }

    const Json empty_device_commands = Json::array();
    const Json& device_commands = scenario_document.contains("device_commands")
        ? scenario_document.at("device_commands")
        : empty_device_commands;
    require_array(device_commands, "scenario.device_commands");
    std::size_t compiled_device_input_count = 0U;
    for (const auto& block : network.network.equation_blocks) {
        compiled_device_input_count += block->descriptor().inputs.size();
    }
    if (device_commands.size() > compiled_device_input_count) {
        fail("scenario.device_commands exceeds the compiled device-input count");
    }
    std::unordered_map<std::string, std::size_t> device_indices;
    for (std::size_t index = 0; index < network.device_ids.size(); ++index) {
        device_indices.emplace(network.device_ids[index], index);
    }
    std::unordered_set<std::string> commanded_device_inputs;
    result.device_commands_.reserve(device_commands.size());
    for (std::size_t index = 0; index < device_commands.size(); ++index) {
        const Json& command = device_commands[index];
        const std::string context =
            "scenario.device_commands[" + std::to_string(index) + "]";
        require_only_fields(
            command, {"device_id", "device_input", "input_id"}, context);
        const std::string device_id = require_string(command, "device_id", context);
        const auto device = device_indices.find(device_id);
        if (device == device_indices.end()) {
            fail(context + " references an unknown device: " + device_id);
        }
        const std::string input_id = require_string(command, "input_id", context);
        const auto input = input_indices.find(input_id);
        if (input == input_indices.end()) {
            fail(context + " references an unknown input: " + input_id);
        }
        const solver::EquationBlockDescriptor& descriptor =
            network.network.equation_blocks[device->second]->descriptor();
        std::string device_input;
        if (command.contains("device_input")) {
            device_input = require_string(command, "device_input", context);
        } else if (descriptor.inputs.size() == 1U) {
            // Earlier schema-v2 valve scenarios remain loadable only when the
            // target input is unambiguous.
            device_input = descriptor.inputs.front().id;
        } else {
            fail(context + " must name device_input for a multi-input device");
        }
        const auto device_input_position = std::ranges::find_if(
            descriptor.inputs,
            [&](const solver::EquationBlockInputDefinition& definition) {
                return definition.id == device_input;
            });
        if (device_input_position == descriptor.inputs.end()) {
            fail(context + " references an unknown device input: " + device_input);
        }
        const std::size_t block_input_index = static_cast<std::size_t>(
            std::distance(descriptor.inputs.begin(), device_input_position));
        if (!commanded_device_inputs.insert(
                device_id + "\n" + device_input).second) {
            fail("only one runtime command may target each device input");
        }
        const auto& input_definition = result.inputs_[input->second];
        if (input_definition.minimum < device_input_position->minimum ||
            input_definition.maximum > device_input_position->maximum) {
            fail(context + " input range exceeds the device-input limits");
        }
        result.device_commands_.push_back({
            .input_index = input->second,
            .block_index = device->second,
            .block_input_index = block_input_index,
        });
    }

    const Json empty_device_input_programs = Json::array();
    const Json& device_input_programs =
        scenario_document.contains("device_input_programs")
        ? scenario_document.at("device_input_programs")
        : empty_device_input_programs;
    require_array(
        device_input_programs, "scenario.device_input_programs");
    if (device_commands.size() + device_input_programs.size() >
        compiled_device_input_count) {
        fail(
            "scenario runtime commands and device-input programs exceed the "
            "compiled device-input count");
    }
    result.device_input_programs_.reserve(device_input_programs.size());
    for (std::size_t index = 0; index < device_input_programs.size(); ++index) {
        const Json& program = device_input_programs[index];
        const std::string context =
            "scenario.device_input_programs[" + std::to_string(index) + "]";
        require_only_fields(
            program,
            {"device_id", "device_input", "interpolation", "points"},
            context);
        const std::string device_id =
            require_string(program, "device_id", context);
        const auto device = device_indices.find(device_id);
        if (device == device_indices.end()) {
            fail(context + " references an unknown device: " + device_id);
        }
        const solver::EquationBlockDescriptor& descriptor =
            network.network.equation_blocks[device->second]->descriptor();
        const std::string device_input =
            require_string(program, "device_input", context);
        const auto device_input_position = std::ranges::find_if(
            descriptor.inputs,
            [&](const solver::EquationBlockInputDefinition& definition) {
                return definition.id == device_input;
            });
        if (device_input_position == descriptor.inputs.end()) {
            fail(
                context + " references an unknown device input: " +
                device_input);
        }
        if (require_string(program, "interpolation", context) != "linear") {
            fail(context + " only supports linear interpolation");
        }
        if (!commanded_device_inputs
                 .insert(device_id + "\n" + device_input)
                 .second) {
            fail(
                "only one runtime command, program, or controller may target "
                "each device input");
        }
        const Json& points = require_field(program, "points", context);
        require_array(points, context + ".points");
        if (points.size() < 2U || points.size() > 256U) {
            fail(
                context +
                ".points must contain between 2 and 256 program points");
        }
        CompiledRuntimeProgram::DeviceInputProgramDefinition definition{
            .block_index = device->second,
            .block_input_index = static_cast<std::size_t>(std::distance(
                descriptor.inputs.begin(), device_input_position)),
        };
        definition.points.reserve(points.size());
        std::uint64_t previous_cycle{};
        for (std::size_t point_index = 0U;
             point_index < points.size();
             ++point_index) {
            const Json& point = points[point_index];
            const std::string point_context =
                context + ".points[" + std::to_string(point_index) + "]";
            require_only_fields(
                point, {"time_s", "value"}, point_context);
            const std::uint64_t point_cycle = exact_cycle(
                require_number(point, "time_s", point_context),
                result.sample_period_s_,
                point_context + ".time_s");
            const double value =
                require_number(point, "value", point_context);
            if ((point_index == 0U && point_cycle != 0U) ||
                (point_index > 0U && point_cycle <= previous_cycle) ||
                point_cycle > result.duration_cycles_) {
                fail(
                    context +
                    ".points times must start at zero, increase strictly, "
                    "and not exceed duration_s");
            }
            if (value < device_input_position->minimum ||
                value > device_input_position->maximum) {
                fail(
                    point_context +
                    ".value is outside the device-input limits");
            }
            definition.points.push_back({
                .cycle = point_cycle,
                .value = value,
            });
            previous_cycle = point_cycle;
        }
        if (definition.points.back().cycle != result.duration_cycles_) {
            fail(context + ".points must span exactly [0,duration_s]");
        }
        result.device_input_programs_.push_back(std::move(definition));
    }

    const Json& controllers =
        require_field(scenario_document, "controllers", "scenario");
    require_array(controllers, "scenario.controllers");
    if (controllers.size() > 256U) {
        fail("scenario supports at most 256 controllers");
    }
    std::unordered_map<std::string, std::size_t> boundary_indices;
    for (std::size_t index = 0; index < network.boundary_ports.size(); ++index) {
        boundary_indices.emplace(network.boundary_ports[index].id, index);
    }
    std::unordered_map<std::string, std::size_t> node_indices;
    for (std::size_t index = 0; index < network.pipe_segment_ids.size(); ++index) {
        node_indices.emplace(network.pipe_segment_ids[index], index);
    }
    std::vector<std::optional<model::EngineeringNodeResult>>
        initial_node_measurement_cache(network.pipe_segment_ids.size());
    std::unordered_map<std::string, std::size_t> flow_indices;
    for (std::size_t index = 0; index < network.flow_ids.size(); ++index) {
        flow_indices.emplace(network.flow_ids[index], index);
    }
    std::unordered_map<std::string, std::size_t> connection_flow_blocks;
    for (std::size_t block = 0; block < network.device_ids.size(); ++block) {
        const std::string& type_id =
            network.network.equation_blocks[block]->descriptor().type_id;
        if (type_id == "two_phase_flow_connection_v1" ||
            type_id == "single_phase_compressible_flow_connection_v1") {
            connection_flow_blocks.emplace(network.device_ids[block], block);
        }
    }
    std::optional<model::EngineeringResultFrame> initial_engineering_frame;
    const auto initial_flow_measurement =
        [&](const bool network_flow,
            const std::size_t source_index,
            const model::EngineeringFlowMeasurement measurement) {
            if (!initial_engineering_frame.has_value()) {
                model::EngineeringResultEvaluator evaluator(network.network);
                initial_engineering_frame = evaluator.evaluate(
                    network.initial_state,
                    network.initial_state,
                    result.sample_period_s_);
            }
            return network_flow
                ? model::engineering_flow_measurement_value(
                      initial_engineering_frame->flows.at(source_index),
                      measurement)
                : model::engineering_flow_measurement_value(
                      initial_engineering_frame->devices.at(source_index),
                      measurement);
        };
    std::unordered_map<std::string, bool> controller_ids;
    std::unordered_map<std::size_t, bool> controlled_flows;
    std::unordered_map<std::size_t, bool> controlled_state_boundaries;
    std::unordered_map<std::size_t, bool> interlock_controlled_inputs;
    std::vector<std::size_t> device_value_begins;
    device_value_begins.reserve(network.network.equation_blocks.size());
    std::size_t device_value_begin = 0U;
    for (const auto& block : network.network.equation_blocks) {
        device_value_begins.push_back(device_value_begin);
        device_value_begin += block->descriptor().variables.size();
    }
    if (device_value_begin != network.initial_state.device_values.size()) {
        fail("compiled device-value layout is inconsistent");
    }
    result.controllers_.reserve(controllers.size());
    for (std::size_t index = 0; index < controllers.size(); ++index) {
        const Json& controller = controllers[index];
        const std::string context =
            "scenario.controllers[" + std::to_string(index) + "]";
        const std::string type = require_string(controller, "type", context);
        if (controller.contains("display_name_zh") &&
            require_string(controller, "display_name_zh", context).empty()) {
            fail(context + ".display_name_zh must not be empty");
        }
        if (type == "threshold_interlock_to_inputs") {
            require_only_fields(
                controller,
                {"id", "display_name_zh", "type", "period_s", "phase_s",
                 "measurement_device_id", "measurement_variable",
                 "measurement_terms",
                 "trip_direction", "trip_setpoint", "reset_setpoint",
                 "pickup_delay_s", "reset_delay_s", "latching", "enable_input_id", "reset_input_id",
                 "actions"},
                context);
            const std::string id = require_string(controller, "id", context);
            if (!controller_ids.emplace(id, true).second) {
                fail("duplicate controller id: " + id);
            }
            const double period_s =
                require_number(controller, "period_s", context);
            const double phase_s =
                require_number(controller, "phase_s", context);
            const std::uint64_t period_cycles = exact_cycle(
                period_s, result.sample_period_s_, context + ".period_s");
            const std::uint64_t phase_cycles = exact_cycle(
                phase_s, result.sample_period_s_, context + ".phase_s");
            if (period_cycles == 0U ||
                phase_cycles >= result.duration_cycles_) {
                fail(context + " has an invalid period or phase");
            }
            const std::string trip_direction =
                require_string(controller, "trip_direction", context);
            if (trip_direction != "below" && trip_direction != "above") {
                fail(context + ".trip_direction must be below or above");
            }
            const double trip_setpoint =
                require_number(controller, "trip_setpoint", context);
            const double reset_setpoint =
                require_number(controller, "reset_setpoint", context);
            const double pickup_delay_s =
                require_number(controller, "pickup_delay_s", context);
            const double reset_delay_s =
                require_number(controller, "reset_delay_s", context);
            const Json& latching_field =
                require_field(controller, "latching", context);
            if (!latching_field.is_boolean() || pickup_delay_s < 0.0 ||
                reset_delay_s < 0.0 ||
                (trip_direction == "below" &&
                 reset_setpoint <= trip_setpoint) ||
                (trip_direction == "above" &&
                 reset_setpoint >= trip_setpoint)) {
                fail(context + " has invalid threshold, hysteresis, or delay");
            }

            const bool has_measurement_terms =
                controller.contains("measurement_terms");
            const bool has_measurement_device =
                controller.contains("measurement_device_id");
            const bool has_measurement_variable =
                controller.contains("measurement_variable");
            if (has_measurement_device != has_measurement_variable ||
                has_measurement_terms == has_measurement_device) {
                fail(
                    context +
                    " must define either measurement_terms or the legacy "
                    "measurement_device_id/measurement_variable pair");
            }

            std::vector<CompiledRuntimeProgram::MeasurementTermDefinition>
                measurement_terms;
            if (has_measurement_terms) {
                const Json& terms =
                    require_field(controller, "measurement_terms", context);
                require_array(terms, context + ".measurement_terms");
                if (terms.empty() || terms.size() > 16U) {
                    fail(
                        context +
                        ".measurement_terms must contain between 1 and 16 "
                        "terms");
                }
                measurement_terms.reserve(terms.size());
                for (std::size_t term_index = 0U;
                     term_index < terms.size(); ++term_index) {
                    const Json& term_document = terms[term_index];
                    const std::string term_context =
                        context + ".measurement_terms[" +
                        std::to_string(term_index) + "]";
                    const bool has_device =
                        term_document.contains("device_id");
                    const bool has_node = term_document.contains("pipe_segment_id");
                    const bool has_flow = term_document.contains("flow_id");
                    if (static_cast<int>(has_device) +
                            static_cast<int>(has_node) +
                            static_cast<int>(has_flow) != 1) {
                        fail(
                            term_context +
                            " must define exactly one of device_id, pipe_segment_id, "
                            "or flow_id");
                    }
                    if (has_device) {
                        require_only_fields(
                            term_document,
                            {"device_id", "measurement", "coefficient"},
                            term_context);
                    } else if (has_node) {
                        require_only_fields(
                            term_document,
                            {"pipe_segment_id", "measurement", "coefficient"},
                            term_context);
                    } else {
                        require_only_fields(
                            term_document,
                            {"flow_id", "measurement", "coefficient"},
                            term_context);
                    }
                    const std::string measurement_id = require_string(
                        term_document, "measurement", term_context);
                    double coefficient = require_number(
                        term_document, "coefficient", term_context);
                    if (coefficient == 0.0) {
                        fail(term_context + ".coefficient must be nonzero");
                    }
                    CompiledRuntimeProgram::MeasurementTermDefinition term;
                    term.coefficient = coefficient;
                    double initial_value{};
                    if (has_node) {
                        const auto node_measurement =
                            model::engineering_node_measurement_from_id(
                                measurement_id);
                        if (!node_measurement.has_value()) {
                            fail(
                                term_context +
                                " references an unknown node engineering "
                                "result: " + measurement_id);
                        }
                        const std::string pipe_segment_id = require_string(
                            term_document, "pipe_segment_id", term_context);
                        const auto node = node_indices.find(pipe_segment_id);
                        if (node == node_indices.end()) {
                            fail(
                                term_context +
                                " references an unknown measurement pipe segment: " +
                                pipe_segment_id);
                        }
                        term.kind = CompiledRuntimeProgram::
                            MeasurementSourceKind::node_engineering_result;
                        term.node_index = node->second;
                        term.node_measurement = *node_measurement;
                        initial_value = initial_node_engineering_measurement(
                            network,
                            network.initial_state,
                            term.node_index,
                            term.node_measurement,
                            initial_node_measurement_cache);
                    } else if (has_flow) {
                        const auto flow_measurement =
                            model::engineering_flow_measurement_from_id(
                                measurement_id);
                        if (!flow_measurement.has_value()) {
                            fail(
                                term_context +
                                " references an unknown flow engineering "
                                "result: " + measurement_id);
                        }
                        const std::string flow_id = require_string(
                            term_document, "flow_id", term_context);
                        term.kind = CompiledRuntimeProgram::
                            MeasurementSourceKind::flow_engineering_result;
                        term.flow_measurement = *flow_measurement;
                        if (const auto flow = flow_indices.find(flow_id);
                            flow != flow_indices.end()) {
                            term.network_flow = true;
                            term.flow_index = flow->second;
                            if (!model::engineering_flow_measurement_supported(
                                    solver::CommittedFlowObservationKind::
                                        homogeneous_two_phase,
                                    *flow_measurement)) {
                                fail(term_context + " measurement is not supported by the selected network flow");
                            }
                        } else if (const auto connection =
                                       connection_flow_blocks.find(flow_id);
                                   connection != connection_flow_blocks.end()) {
                            term.block_index = connection->second;
                            const std::string& type_id = network.network
                                .equation_blocks[term.block_index]
                                ->descriptor().type_id;
                            const auto kind = type_id ==
                                    "two_phase_flow_connection_v1"
                                ? solver::CommittedFlowObservationKind::
                                      homogeneous_two_phase
                                : solver::CommittedFlowObservationKind::
                                      single_phase_compressible;
                            if (!model::engineering_flow_measurement_supported(
                                    kind, *flow_measurement)) {
                                fail(term_context + " measurement is not supported by the selected flow connection");
                            }
                        } else {
                            fail(term_context + " references an unknown flow path: " + flow_id);
                        }
                        initial_value = initial_flow_measurement(
                            term.network_flow,
                            term.network_flow ? term.flow_index : term.block_index,
                            term.flow_measurement);
                    } else {
                        const std::string device_id = require_string(
                            term_document, "device_id", term_context);
                        const auto device = device_indices.find(device_id);
                        if (device == device_indices.end()) {
                            fail(
                                term_context +
                                " references an unknown measurement device: " +
                                device_id);
                        }
                        const auto& block =
                            network.network.equation_blocks[device->second];
                        const solver::EquationBlockDescriptor& descriptor =
                            block->descriptor();
                        std::string canonical_measurement = measurement_id;
                        if (descriptor.type_id ==
                            "double_inertia_torsional_shaft_v1") {
                            if (measurement_id == "driver_speed_rpm") {
                                canonical_measurement = "driver_speed_rad_s";
                                term.coefficient *=
                                    model::rotational_speed_rad_s_to_rpm(1.0);
                            } else if (
                                measurement_id == "load_speed_rpm") {
                                canonical_measurement = "load_speed_rad_s";
                                term.coefficient *=
                                    model::rotational_speed_rad_s_to_rpm(1.0);
                            }
                        }
                        term.block_index = device->second;
                        term.device_value_begin = device_value_begins[device->second];
                        const auto variable = std::ranges::find_if(
                            descriptor.variables,
                            [&](const solver::
                                    EquationBlockVariableDefinition& item) {
                                return item.id == canonical_measurement;
                            });
                        if (variable != descriptor.variables.end()) {
                            const std::size_t local_index =
                                static_cast<std::size_t>(std::distance(
                                    descriptor.variables.begin(), variable));
                            term.kind = CompiledRuntimeProgram::
                                MeasurementSourceKind::device_value;
                            term.value_index =
                                device_value_begins[device->second] +
                                local_index;
                            initial_value = network.initial_state.device_values[
                                term.value_index];
                        } else {
                            const auto measurement = std::ranges::find_if(
                                descriptor.control_measurements,
                                [&](const solver::
                                        EquationBlockControlMeasurementDefinition&
                                            item) {
                                    return item.id == measurement_id;
                                });
                            if (measurement ==
                                descriptor.control_measurements.end()) {
                                fail(
                                    term_context +
                                    " references an unknown equation variable "
                                    "or engineering control measurement: " +
                                    measurement_id);
                            }
                            term.kind = CompiledRuntimeProgram::
                                MeasurementSourceKind::
                                    device_control_measurement;
                            term.control_measurement_index =
                                static_cast<std::size_t>(std::distance(
                                    descriptor.control_measurements.begin(),
                                    measurement));
                            initial_value = block->control_measurement_at(
                                term.control_measurement_index,
                                network.initial_state, term.device_value_begin);
                        }
                    }
                    if (!std::isfinite(initial_value)) {
                        fail(
                            term_context +
                            " initial control measurement is not finite");
                    }
                    measurement_terms.push_back(term);
                }
            } else {
                const std::string measurement_device_id = require_string(
                    controller, "measurement_device_id", context);
                const auto measurement_device =
                    device_indices.find(measurement_device_id);
                if (measurement_device == device_indices.end()) {
                    fail(
                        context +
                        " references an unknown measurement device: " +
                        measurement_device_id);
                }
                const auto& block = network.network.equation_blocks[
                    measurement_device->second];
                const solver::EquationBlockDescriptor& descriptor =
                    block->descriptor();
                const std::string measurement_variable = require_string(
                    controller, "measurement_variable", context);
                std::string canonical_measurement = measurement_variable;
                double measurement_coefficient = 1.0;
                if (descriptor.type_id ==
                    "double_inertia_torsional_shaft_v1") {
                    if (measurement_variable == "driver_speed_rpm") {
                        canonical_measurement = "driver_speed_rad_s";
                        measurement_coefficient =
                            model::rotational_speed_rad_s_to_rpm(1.0);
                    } else if (
                        measurement_variable == "load_speed_rpm") {
                        canonical_measurement = "load_speed_rad_s";
                        measurement_coefficient =
                            model::rotational_speed_rad_s_to_rpm(1.0);
                    }
                }
                CompiledRuntimeProgram::MeasurementTermDefinition term;
                term.block_index = measurement_device->second;
                term.coefficient = measurement_coefficient;
                const auto variable = std::ranges::find_if(
                    descriptor.variables,
                    [&](const solver::EquationBlockVariableDefinition& item) {
                        return item.id == canonical_measurement;
                    });
                if (variable != descriptor.variables.end()) {
                    term.kind = CompiledRuntimeProgram::MeasurementSourceKind::
                        device_value;
                    term.value_index = device_value_begins[
                        measurement_device->second] +
                        static_cast<std::size_t>(std::distance(
                            descriptor.variables.begin(), variable));
                } else {
                    const auto measurement = std::ranges::find_if(
                        descriptor.control_measurements,
                        [&](const solver::
                                EquationBlockControlMeasurementDefinition&
                                    item) {
                            return item.id == measurement_variable;
                        });
                    if (measurement ==
                        descriptor.control_measurements.end()) {
                        fail(
                            context +
                            " references an unknown measurement variable: " +
                            measurement_variable);
                    }
                    term.kind = CompiledRuntimeProgram::MeasurementSourceKind::
                        device_control_measurement;
                    term.device_value_begin = device_value_begins[measurement_device->second];
                    term.control_measurement_index =
                        static_cast<std::size_t>(std::distance(
                            descriptor.control_measurements.begin(),
                            measurement));
                }
                measurement_terms.push_back(term);
            }

            const Json& actions =
                require_field(controller, "actions", context);
            require_array(actions, context + ".actions");
            if (actions.empty() || actions.size() > 16U) {
                fail(context + ".actions must contain between 1 and 16 items");
            }
            CompiledRuntimeProgram::PiControllerDefinition definition;
            definition.id = id;
            definition.kind = CompiledRuntimeProgram::PiControllerKind::
                threshold_interlock_to_inputs;
            definition.period_cycles = period_cycles;
            definition.phase_cycles = phase_cycles;
            definition.period_s = period_s;
            definition.integral_minimum = 0.0;
            definition.integral_maximum =
                std::max({pickup_delay_s, reset_delay_s, period_s});
            definition.output_minimum = 0.0;
            definition.output_maximum = 1.0;
            definition.interlock_trip_below = trip_direction == "below";
            definition.interlock_latching = latching_field.get<bool>();
            definition.interlock_trip_setpoint = trip_setpoint;
            definition.interlock_reset_setpoint = reset_setpoint;
            definition.interlock_pickup_delay_s = pickup_delay_s;
            definition.interlock_reset_delay_s = reset_delay_s;
            definition.measurement_terms = std::move(measurement_terms);
            const auto boolean_input = [&](const char* field) -> std::optional<std::size_t> {
                if (!controller.contains(field)) return std::nullopt;
                const auto name = require_string(controller, field, context);
                const auto found = input_indices.find(name);
                if (found == input_indices.end()) fail(context + " unknown interlock input: " + name);
                const auto& input = result.inputs_[found->second];
                if (input.minimum != 0.0 || input.maximum > 1.0 || input.maximum < 0.5)
                    fail(context + " interlock control input must have range [0, maximum] within [0,1] and reach 0.5");
                return found->second;
            };
            definition.enable_input_index = boolean_input("enable_input_id");
            definition.interlock_reset_input_index = boolean_input("reset_input_id");
            std::unordered_map<std::size_t, bool> local_action_inputs;
            for (std::size_t action_index = 0U;
                 action_index < actions.size(); ++action_index) {
                const Json& action = actions[action_index];
                const std::string action_context = context + ".actions[" +
                    std::to_string(action_index) + "]";
                require_only_fields(
                    action,
                    {"input_id", "normal_value", "active_value"},
                    action_context);
                const std::string input_id =
                    require_string(action, "input_id", action_context);
                const auto input = input_indices.find(input_id);
                if (input == input_indices.end()) {
                    fail(
                        action_context + " references an unknown input: " +
                        input_id);
                }
                if (!local_action_inputs.emplace(input->second, true).second ||
                    definition.enable_input_index == input->second ||
                    definition.interlock_reset_input_index == input->second ||
                    !interlock_controlled_inputs
                         .emplace(input->second, true)
                         .second) {
                    fail("only one threshold interlock may target each input");
                }
                const double normal_value =
                    require_number(action, "normal_value", action_context);
                const double active_value =
                    require_number(action, "active_value", action_context);
                const CompiledRuntimeProgram::InputDefinition& input_definition =
                    result.inputs_[input->second];
                if (normal_value < input_definition.minimum ||
                    normal_value > input_definition.maximum ||
                    active_value < input_definition.minimum ||
                    active_value > input_definition.maximum) {
                    fail(action_context + " value is outside the input limits");
                }
                definition.interlock_actions.push_back({
                    .input_index = input->second,
                    .normal_value = normal_value,
                    .active_value = active_value,
                });
            }
            result.controllers_.push_back(std::move(definition));
            result.state_.controllers.push_back({
                .integral = 0.0,
                .held_output = 0.0,
                .next_execution_cycle = phase_cycles,
            });
            continue;
        }
        if (type == "pi_boundary_flow") {
            require_only_fields(
                controller,
                {"id", "display_name_zh", "type", "period_s", "phase_s", "input_id",
                 "boundary_id", "proportional_gain", "integral_gain_per_s",
                 "bias", "initial_integral", "integral_minimum",
                 "integral_maximum", "output_minimum", "output_maximum"},
                context);
        } else if (type == "pi_device_value_to_device_input") {
            require_only_fields(
                controller,
                {"id", "display_name_zh", "type", "period_s", "phase_s",
                 "measurement_device_id", "measurement_variable", "setpoint",
                 "setpoint_program", "setpoint_input_id",
                 "output_device_id", "output_device_input",
                 "proportional_gain", "integral_gain_per_s", "bias",
                 "initial_integral", "integral_minimum", "integral_maximum",
                 "output_minimum", "output_maximum",
                 "measurement_filter_time_constant_s",
                 "automatic_mode_input_id", "manual_output_input_id",
                 "enable_input_id", "disabled_output"},
                context);
        } else if (
            type == "pi_multi_measurement_to_device_input") {
            require_only_fields(
                controller,
                {"id", "display_name_zh", "type", "period_s", "phase_s",
                 "measurement_terms", "setpoint", "setpoint_program",
                 "setpoint_input_id",
                 "output_device_id",
                 "output_device_input", "proportional_gain",
                 "integral_gain_per_s", "bias", "initial_integral",
                 "integral_minimum", "integral_maximum", "output_minimum",
                 "output_maximum", "anti_windup_gain_per_s",
                 "maximum_output_rise_per_s",
                 "maximum_output_fall_per_s",
                 "measurement_filter_time_constant_s",
                 "automatic_mode_input_id", "manual_output_input_id",
                 "enable_input_id", "disabled_output"},
                context);
        } else if (
            type ==
            "pi_device_value_to_boundary_liquid_enthalpy_offset") {
            require_only_fields(
                controller,
                {"id", "display_name_zh", "type", "period_s", "phase_s",
                 "measurement_device_id", "measurement_variable", "setpoint",
                 "setpoint_program", "setpoint_input_id",
                 "output_boundary_id", "proportional_gain",
                 "integral_gain_per_s", "bias", "initial_integral",
                 "integral_minimum", "integral_maximum", "output_minimum",
                 "output_maximum", "measurement_filter_time_constant_s",
                 "automatic_mode_input_id", "manual_output_input_id",
                 "enable_input_id", "disabled_output"},
                context);
        } else if (
            type ==
            "pi_pipe_segment_measurement_to_boundary_liquid_enthalpy_offset") {
            require_only_fields(
                controller,
                {"id", "display_name_zh", "type", "period_s", "phase_s",
                 "measurement_pipe_segment_id", "measurement_variable",
                 "setpoint", "setpoint_program",
                 "setpoint_input_id",
                 "output_boundary_id", "proportional_gain",
                 "integral_gain_per_s", "bias", "initial_integral",
                 "integral_minimum", "integral_maximum", "output_minimum",
                 "output_maximum", "anti_windup_gain_per_s",
                 "maximum_output_rise_per_s",
                 "maximum_output_fall_per_s",
                 "measurement_filter_time_constant_s",
                 "automatic_mode_input_id", "manual_output_input_id",
                 "enable_input_id", "disabled_output"},
                context);
        } else {
            fail(
                context +
                ".type must be 'pi_boundary_flow' or "
                "'pi_device_value_to_device_input' or "
                "'pi_multi_measurement_to_device_input' or "
                "'threshold_interlock_to_inputs' or "
                "'pi_device_value_to_boundary_liquid_enthalpy_offset' or "
                "'pi_pipe_segment_measurement_to_boundary_liquid_enthalpy_offset'");
        }
        const std::string id = require_string(controller, "id", context);
        if (!controller_ids.emplace(id, true).second) {
            fail("duplicate controller id: " + id);
        }
        const double period_s = require_number(controller, "period_s", context);
        const double phase_s = require_number(controller, "phase_s", context);
        const std::uint64_t period_cycles = exact_cycle(
            period_s, result.sample_period_s_, context + ".period_s");
        const std::uint64_t phase_cycles = exact_cycle(
            phase_s, result.sample_period_s_, context + ".phase_s");
        if (period_cycles == 0U || phase_cycles >= result.duration_cycles_) {
            fail(context + " has an invalid period or phase");
        }
        const double integral_minimum =
            require_number(controller, "integral_minimum", context);
        const double integral_maximum =
            require_number(controller, "integral_maximum", context);
        const double output_minimum =
            require_number(controller, "output_minimum", context);
        const double output_maximum =
            require_number(controller, "output_maximum", context);
        const double initial_integral =
            require_number(controller, "initial_integral", context);
        if (integral_minimum > integral_maximum ||
            initial_integral < integral_minimum ||
            initial_integral > integral_maximum ||
            output_minimum > output_maximum) {
            fail(context + " has invalid integral or output limits");
        }
        const double proportional_gain =
            require_number(controller, "proportional_gain", context);
        const double integral_gain =
            require_number(controller, "integral_gain_per_s", context);
        const double bias = require_number(controller, "bias", context);
        CompiledRuntimeProgram::PiControllerDefinition definition;
        definition.id = id;
        definition.period_cycles = period_cycles;
        definition.phase_cycles = phase_cycles;
        definition.period_s = period_s;
        definition.proportional_gain = proportional_gain;
        definition.integral_gain_per_s = integral_gain;
        definition.bias = bias;
        definition.integral_minimum = integral_minimum;
        definition.integral_maximum = integral_maximum;
        definition.output_minimum = output_minimum;
        definition.output_maximum = output_maximum;
        if (type == "pi_multi_measurement_to_device_input") {
            definition.anti_windup_gain_per_s =
                require_number(controller, "anti_windup_gain_per_s", context);
            definition.maximum_output_rise_per_s =
                require_number(controller, "maximum_output_rise_per_s", context);
            definition.maximum_output_fall_per_s =
                require_number(controller, "maximum_output_fall_per_s", context);
            if (definition.anti_windup_gain_per_s < 0.0 ||
                definition.maximum_output_rise_per_s <= 0.0 ||
                definition.maximum_output_fall_per_s <= 0.0) {
                fail(
                    context +
                    " anti-windup gain must be non-negative and output-rate "
                    "limits must be positive");
            }
        } else if (
            type ==
            "pi_pipe_segment_measurement_to_boundary_liquid_enthalpy_offset") {
            if (controller.contains("anti_windup_gain_per_s")) {
                definition.anti_windup_gain_per_s = require_number(
                    controller, "anti_windup_gain_per_s", context);
            }
            const bool has_rise_rate =
                controller.contains("maximum_output_rise_per_s");
            const bool has_fall_rate =
                controller.contains("maximum_output_fall_per_s");
            if (has_rise_rate != has_fall_rate) {
                fail(
                    context +
                    " must define both output-rate limits or neither");
            }
            if (has_rise_rate) {
                definition.maximum_output_rise_per_s = require_number(
                    controller, "maximum_output_rise_per_s", context);
                definition.maximum_output_fall_per_s = require_number(
                    controller, "maximum_output_fall_per_s", context);
            }
            if (definition.anti_windup_gain_per_s < 0.0 ||
                definition.maximum_output_rise_per_s <= 0.0 ||
                definition.maximum_output_fall_per_s <= 0.0) {
                fail(
                    context +
                    " anti-windup gain must be non-negative and output-rate "
                    "limits must be positive");
            }
        }
        if (type != "pi_boundary_flow") {
            const bool has_fixed_setpoint = controller.contains("setpoint");
            const bool has_setpoint_program =
                controller.contains("setpoint_program");
            if (has_fixed_setpoint == has_setpoint_program) {
                fail(
                    context +
                    " must define exactly one of setpoint or setpoint_program");
            }
            if (has_fixed_setpoint) {
                definition.setpoint =
                    require_number(controller, "setpoint", context);
            } else {
                const Json& points =
                    require_field(controller, "setpoint_program", context);
                require_array(points, context + ".setpoint_program");
                if (points.empty() || points.size() > 256U) {
                    fail(
                        context +
                        ".setpoint_program must contain between 1 and 256 points");
                }
                definition.setpoint_program.reserve(points.size());
                std::uint64_t previous_cycle = 0U;
                for (std::size_t point_index = 0U;
                     point_index < points.size();
                     ++point_index) {
                    const Json& point = points[point_index];
                    const std::string point_context =
                        context + ".setpoint_program[" +
                        std::to_string(point_index) + "]";
                    require_only_fields(
                        point, {"time_s", "value"}, point_context);
                    const std::uint64_t point_cycle = exact_cycle(
                        require_number(point, "time_s", point_context),
                        result.sample_period_s_,
                        point_context + ".time_s");
                    if ((point_index == 0U && point_cycle != 0U) ||
                        (point_index > 0U && point_cycle <= previous_cycle) ||
                        point_cycle > result.duration_cycles_) {
                        fail(
                            context +
                            ".setpoint_program times must start at zero, "
                            "increase strictly, and not exceed duration_s");
                    }
                    definition.setpoint_program.push_back({
                        .cycle = point_cycle,
                        .value = require_number(point, "value", point_context),
                    });
                    previous_cycle = point_cycle;
                }
                definition.setpoint =
                    definition.setpoint_program.front().value;
            }
            if (controller.contains("setpoint_input_id")) {
                const std::string setpoint_input_id =
                    require_string(
                        controller, "setpoint_input_id", context);
                const auto setpoint_input =
                    input_indices.find(setpoint_input_id);
                if (setpoint_input == input_indices.end()) {
                    fail(
                        context +
                        " setpoint_input_id references an unknown input: " +
                        setpoint_input_id);
                }
                definition.setpoint_input_index =
                    setpoint_input->second;
            }

            if (controller.contains(
                    "measurement_filter_time_constant_s")) {
                definition.measurement_filter_time_constant_s =
                    require_number(
                        controller,
                        "measurement_filter_time_constant_s",
                        context);
                if (definition.measurement_filter_time_constant_s <= 0.0) {
                    fail(
                        context +
                        ".measurement_filter_time_constant_s must be positive");
                }
            }

            const bool has_automatic_mode =
                controller.contains("automatic_mode_input_id");
            const bool has_manual_output =
                controller.contains("manual_output_input_id");
            if (has_automatic_mode != has_manual_output) {
                fail(
                    context +
                    " automatic_mode_input_id and manual_output_input_id "
                    "must be defined together");
            }
            if (has_automatic_mode) {
                const std::string automatic_mode_input_id =
                    require_string(
                        controller, "automatic_mode_input_id", context);
                const std::string manual_output_input_id =
                    require_string(
                        controller, "manual_output_input_id", context);
                const auto automatic_input =
                    input_indices.find(automatic_mode_input_id);
                const auto manual_input =
                    input_indices.find(manual_output_input_id);
                if (automatic_input == input_indices.end() ||
                    manual_input == input_indices.end()) {
                    fail(
                        context +
                        " manual/automatic operation references an unknown input");
                }
                const CompiledRuntimeProgram::InputDefinition&
                    automatic_definition =
                    result.inputs_[automatic_input->second];
                const CompiledRuntimeProgram::InputDefinition&
                    manual_definition =
                    result.inputs_[manual_input->second];
                if (automatic_definition.minimum < 0.0 ||
                    automatic_definition.maximum > 1.0 ||
                    automatic_definition.minimum > 0.5 ||
                    automatic_definition.maximum < 0.5) {
                    fail(
                        context +
                        " automatic-mode input range must lie within [0,1] "
                        "and span the 0.5 mode threshold");
                }
                if (manual_definition.minimum < output_minimum ||
                    manual_definition.maximum > output_maximum) {
                    fail(
                        context +
                        " manual-output input range exceeds controller "
                        "output limits");
                }
                definition.automatic_mode_input_index =
                    automatic_input->second;
                definition.manual_output_input_index =
                    manual_input->second;
            }

            const bool has_enable_input =
                controller.contains("enable_input_id");
            const bool has_disabled_output =
                controller.contains("disabled_output");
            if (has_enable_input != has_disabled_output) {
                fail(
                    context +
                    " enable_input_id and disabled_output must be defined "
                    "together");
            }
            if (has_enable_input) {
                const std::string enable_input_id = require_string(
                    controller, "enable_input_id", context);
                const auto enable_input = input_indices.find(enable_input_id);
                if (enable_input == input_indices.end()) {
                    fail(
                        context +
                        " enable_input_id references an unknown input: " +
                        enable_input_id);
                }
                const CompiledRuntimeProgram::InputDefinition&
                    enable_definition = result.inputs_[enable_input->second];
                if (enable_definition.minimum < 0.0 ||
                    enable_definition.maximum > 1.0 ||
                    enable_definition.minimum > 0.0 ||
                    enable_definition.maximum < 0.5) {
                    fail(
                        context +
                        " enable input range must lie within [0,1], include "
                        "zero, and reach the 0.5 enabled threshold");
                }
                definition.disabled_output = require_number(
                    controller, "disabled_output", context);
                if (definition.disabled_output < output_minimum ||
                    definition.disabled_output > output_maximum) {
                    fail(
                        context +
                        " disabled_output is outside the controller output "
                        "limits");
                }
                definition.enable_input_index = enable_input->second;
            }
        }

        double initial_error = 0.0;
        double initial_measurement = 0.0;
        if (type == "pi_boundary_flow") {
            definition.kind =
                CompiledRuntimeProgram::PiControllerKind::
                    boundary_flow_from_input;
            const std::string input_id =
                require_string(controller, "input_id", context);
            const auto input = input_indices.find(input_id);
            if (input == input_indices.end()) {
                fail(context + " references an unknown input: " + input_id);
            }
            const std::string boundary_id =
                require_string(controller, "boundary_id", context);
            const auto boundary = boundary_indices.find(boundary_id);
            if (boundary == boundary_indices.end()) {
                fail(context + " references an unknown boundary: " + boundary_id);
            }
            const model::BoundaryPort& port =
                network.boundary_ports[boundary->second];
            if (!port.flow_index.has_value()) {
                fail(context + " requires a prescribed-flow boundary");
            }
            if (!controlled_flows.emplace(*port.flow_index, true).second) {
                fail("only one controller may target each prescribed flow");
            }
            definition.input_index = input->second;
            definition.flow_index = *port.flow_index;
            initial_error = result.state_.input_latches[input->second].value;
        } else if (type == "pi_multi_measurement_to_device_input") {
            definition.kind =
                CompiledRuntimeProgram::PiControllerKind::
                    device_input_from_multiple_measurements;
            const Json& terms =
                require_field(controller, "measurement_terms", context);
            require_array(terms, context + ".measurement_terms");
            if (terms.empty() || terms.size() > 16U) {
                fail(
                    context +
                    ".measurement_terms must contain between 1 and 16 terms");
            }
            definition.measurement_terms.reserve(terms.size());
            for (std::size_t term_index = 0U; term_index < terms.size();
                 ++term_index) {
                const Json& term_document = terms[term_index];
                const std::string term_context =
                    context + ".measurement_terms[" +
                    std::to_string(term_index) + "]";
                const bool has_device = term_document.contains("device_id");
                const bool has_node = term_document.contains("pipe_segment_id");
                const bool has_flow = term_document.contains("flow_id");
                if (static_cast<int>(has_device) +
                        static_cast<int>(has_node) +
                        static_cast<int>(has_flow) != 1) {
                    fail(
                        term_context +
                        " must define exactly one of device_id, pipe_segment_id, or flow_id");
                }
                if (has_device) {
                    require_only_fields(
                        term_document,
                        {"device_id", "measurement", "coefficient"},
                        term_context);
                } else if (has_node) {
                    require_only_fields(
                        term_document,
                        {"pipe_segment_id", "measurement", "coefficient"},
                        term_context);
                } else {
                    require_only_fields(
                        term_document,
                        {"flow_id", "measurement", "coefficient"},
                        term_context);
                }
                const std::string measurement_id =
                    require_string(
                        term_document, "measurement", term_context);
                const double coefficient =
                    require_number(
                        term_document, "coefficient", term_context);
                if (coefficient == 0.0) {
                    fail(term_context + ".coefficient must be nonzero");
                }
                CompiledRuntimeProgram::MeasurementTermDefinition term;
                term.coefficient = coefficient;
                double initial_value{};
                if (has_node) {
                    const auto node_measurement =
                        model::engineering_node_measurement_from_id(
                            measurement_id);
                    if (!node_measurement.has_value()) {
                        fail(
                            term_context +
                            " references an unknown pipe-segment engineering result: " +
                            measurement_id);
                    }
                    const std::string pipe_segment_id =
                        require_string(term_document, "pipe_segment_id", term_context);
                    const auto node = node_indices.find(pipe_segment_id);
                    if (node == node_indices.end()) {
                        fail(
                            term_context +
                            " references an unknown measurement pipe segment: " +
                            pipe_segment_id);
                    }
                    term.kind =
                        CompiledRuntimeProgram::MeasurementSourceKind::
                            node_engineering_result;
                    term.node_index = node->second;
                    term.node_measurement = *node_measurement;
                    initial_value = initial_node_engineering_measurement(
                        network,
                        network.initial_state,
                        term.node_index,
                        term.node_measurement,
                        initial_node_measurement_cache);
                } else if (has_flow) {
                    const auto flow_measurement =
                        model::engineering_flow_measurement_from_id(
                            measurement_id);
                    if (!flow_measurement.has_value()) {
                        fail(
                            term_context +
                            " references an unknown flow engineering result: " +
                            measurement_id);
                    }
                    const std::string flow_id = require_string(
                        term_document, "flow_id", term_context);
                    term.kind = CompiledRuntimeProgram::MeasurementSourceKind::
                        flow_engineering_result;
                    term.flow_measurement = *flow_measurement;
                    if (const auto flow = flow_indices.find(flow_id);
                        flow != flow_indices.end()) {
                        term.network_flow = true;
                        term.flow_index = flow->second;
                        if (!model::engineering_flow_measurement_supported(
                                solver::CommittedFlowObservationKind::
                                    homogeneous_two_phase,
                                *flow_measurement)) {
                            fail(term_context + " measurement is not supported by the selected network flow");
                        }
                    } else if (const auto connection =
                                   connection_flow_blocks.find(flow_id);
                               connection != connection_flow_blocks.end()) {
                        term.block_index = connection->second;
                        const std::string& type_id = network.network
                            .equation_blocks[term.block_index]
                            ->descriptor().type_id;
                        const auto kind = type_id ==
                                "two_phase_flow_connection_v1"
                            ? solver::CommittedFlowObservationKind::
                                  homogeneous_two_phase
                            : solver::CommittedFlowObservationKind::
                                  single_phase_compressible;
                        if (!model::engineering_flow_measurement_supported(
                                kind, *flow_measurement)) {
                            fail(term_context + " measurement is not supported by the selected flow connection");
                        }
                    } else {
                        fail(term_context + " references an unknown flow path: " + flow_id);
                    }
                    initial_value = initial_flow_measurement(
                        term.network_flow,
                        term.network_flow ? term.flow_index : term.block_index,
                        term.flow_measurement);
                } else {
                    const std::string device_id =
                        require_string(
                            term_document, "device_id", term_context);
                    const auto device = device_indices.find(device_id);
                    if (device == device_indices.end()) {
                        fail(
                            term_context +
                            " references an unknown measurement device: " +
                            device_id);
                    }
                    const auto& block =
                        network.network.equation_blocks[device->second];
                    const solver::EquationBlockDescriptor& descriptor =
                        block->descriptor();
                    std::string canonical_measurement_id = measurement_id;
                    if (descriptor.type_id ==
                        "double_inertia_torsional_shaft_v1") {
                        if (measurement_id == "driver_speed_rpm") {
                            canonical_measurement_id = "driver_speed_rad_s";
                            term.coefficient *=
                                model::rotational_speed_rad_s_to_rpm(1.0);
                        } else if (measurement_id == "load_speed_rpm") {
                            canonical_measurement_id = "load_speed_rad_s";
                            term.coefficient *=
                                model::rotational_speed_rad_s_to_rpm(1.0);
                        }
                    }
                    const auto variable = std::ranges::find_if(
                        descriptor.variables,
                        [&](const solver::EquationBlockVariableDefinition&
                                item) {
                            return item.id == canonical_measurement_id;
                        });
                    term.block_index = device->second;
                    term.device_value_begin = device_value_begins[device->second];
                    if (variable != descriptor.variables.end()) {
                        const std::size_t local_index =
                            static_cast<std::size_t>(std::distance(
                                descriptor.variables.begin(), variable));
                        term.kind =
                            CompiledRuntimeProgram::MeasurementSourceKind::
                                device_value;
                        term.value_index =
                            device_value_begins[device->second] + local_index;
                        initial_value =
                            network.initial_state.device_values[term.value_index];
                    } else {
                        const auto measurement = std::ranges::find_if(
                            descriptor.control_measurements,
                            [&](const solver::
                                    EquationBlockControlMeasurementDefinition&
                                    item) {
                                return item.id == measurement_id;
                            });
                        if (measurement ==
                            descriptor.control_measurements.end()) {
                            fail(
                                term_context +
                                " references an unknown equation variable or "
                                "engineering control measurement: " +
                                measurement_id);
                        }
                        term.kind =
                            CompiledRuntimeProgram::MeasurementSourceKind::
                                device_control_measurement;
                        term.control_measurement_index =
                            static_cast<std::size_t>(std::distance(
                                descriptor.control_measurements.begin(),
                                measurement));
                        initial_value = block->control_measurement_at(
                            term.control_measurement_index,
                            network.initial_state, term.device_value_begin);
                    }
                }
                if (!std::isfinite(initial_value)) {
                    fail(
                        term_context +
                        " initial control measurement is not finite");
                }
                initial_measurement += term.coefficient * initial_value;
                definition.measurement_terms.push_back(term);
            }
            if (!std::isfinite(initial_measurement)) {
                fail(context + " initial combined measurement is not finite");
            }
            const std::string output_device_id =
                require_string(controller, "output_device_id", context);
            const auto output_device =
                device_indices.find(output_device_id);
            if (output_device == device_indices.end()) {
                fail(
                    context + " references an unknown output device: " +
                    output_device_id);
            }
            const solver::EquationBlockDescriptor& output_descriptor =
                network.network.equation_blocks[output_device->second]
                    ->descriptor();
            const std::string output_device_input =
                require_string(controller, "output_device_input", context);
            const auto output_position = std::ranges::find_if(
                output_descriptor.inputs,
                [&](const solver::EquationBlockInputDefinition& input) {
                    return input.id == output_device_input;
                });
            if (output_position == output_descriptor.inputs.end()) {
                fail(
                    context + " references an unknown output device input: " +
                    output_device_input);
            }
            const std::string command_key =
                output_device_id + "\n" + output_device_input;
            if (!commanded_device_inputs.insert(command_key).second) {
                fail(
                    "only one runtime command or controller may target each "
                    "device input");
            }
            if (output_minimum < output_position->minimum ||
                output_maximum > output_position->maximum) {
                fail(context + " output range exceeds the device-input limits");
            }
            definition.output_block_index = output_device->second;
            definition.output_block_input_index =
                static_cast<std::size_t>(std::distance(
                    output_descriptor.inputs.begin(), output_position));
            initial_error = definition.setpoint - initial_measurement;
        } else if (
            type ==
            "pi_pipe_segment_measurement_to_boundary_liquid_enthalpy_offset") {
            definition.kind =
                CompiledRuntimeProgram::PiControllerKind::
                    boundary_liquid_enthalpy_offset_from_pipe_segment_measurement;
            const std::string measurement_pipe_segment_id =
                require_string(controller, "measurement_pipe_segment_id", context);
            const auto measurement_node =
                std::ranges::find(network.pipe_segment_ids, measurement_pipe_segment_id);
            if (measurement_node == network.pipe_segment_ids.end()) {
                fail(
                    context + " references an unknown measurement pipe segment: " +
                    measurement_pipe_segment_id);
            }
            definition.measurement_node_index =
                static_cast<std::size_t>(std::distance(
                    network.pipe_segment_ids.begin(), measurement_node));
            const std::string measurement_id =
                controller.contains("measurement_variable")
                ? require_string(controller, "measurement_variable", context)
                : std::string{"pressure_pa"};
            const auto node_measurement =
                model::engineering_node_measurement_from_id(measurement_id);
            if (!node_measurement.has_value()) {
                fail(
                    context +
                    " references an unknown pipe-segment engineering result: " +
                    measurement_id);
            }
            definition.measurement_node_quantity = *node_measurement;
            if (*node_measurement ==
                model::EngineeringNodeMeasurement::pressure_pa) {
                const auto pressure_outside_supported_range =
                    [](const double value) {
                        return value < 1.0e3 || value > 100.0e6;
                    };
                if (pressure_outside_supported_range(definition.setpoint) ||
                    std::ranges::any_of(
                        definition.setpoint_program,
                        [&](const CompiledRuntimeProgram::
                                ControllerSetpointPoint& point) {
                            return pressure_outside_supported_range(point.value);
                        })) {
                    fail(
                        context +
                        " pressure setpoint must be in [1e3, 1e8] Pa");
                }
            }
            const std::string output_boundary_id =
                require_string(controller, "output_boundary_id", context);
            const auto output_boundary =
                boundary_indices.find(output_boundary_id);
            if (output_boundary == boundary_indices.end()) {
                fail(
                    context + " references an unknown output boundary: " +
                    output_boundary_id);
            }
            const model::BoundaryPort& port =
                network.boundary_ports[output_boundary->second];
            if (port.kind != model::BoundaryPortKind::prescribed_state) {
                fail(
                    context +
                    " requires a prescribed-state output boundary");
            }
            if (!controlled_state_boundaries
                     .emplace(output_boundary->second, true)
                     .second) {
                fail(
                    "only one controller may target each prescribed-state "
                    "boundary");
            }
            if (output_minimum < -5.0e5 || output_maximum > 5.0e5) {
                fail(
                    context +
                    " liquid-enthalpy offset limits must be in [-5e5, 5e5]");
            }
            definition.output_boundary_index = output_boundary->second;
            bool found_track = false;
            for (std::size_t track = 0;
                 track < result.boundary_program_.track_count();
                 ++track) {
                if (result.boundary_program_
                        .setpoint(network, track, 0.0)
                        .boundary_index == output_boundary->second) {
                    definition.output_boundary_track_index = track;
                    found_track = true;
                    break;
                }
            }
            if (!found_track) {
                fail(
                    context +
                    " output boundary has no runtime boundary track");
            }
            initial_measurement = initial_node_engineering_measurement(
                network,
                network.initial_state,
                definition.measurement_node_index,
                definition.measurement_node_quantity,
                initial_node_measurement_cache);
            initial_error = definition.setpoint - initial_measurement;
        } else {
            const std::string measurement_device_id =
                require_string(controller, "measurement_device_id", context);
            const auto measurement_device =
                device_indices.find(measurement_device_id);
            if (measurement_device == device_indices.end()) {
                fail(
                    context + " references an unknown measurement device: " +
                    measurement_device_id);
            }
            const solver::EquationBlockDescriptor& measurement_descriptor =
                network.network.equation_blocks[measurement_device->second]
                    ->descriptor();
            const std::string measurement_variable =
                require_string(controller, "measurement_variable", context);
            std::string canonical_measurement_variable = measurement_variable;
            if (measurement_descriptor.type_id ==
                "double_inertia_torsional_shaft_v1") {
                bool speed_in_rpm = false;
                if (measurement_variable == "driver_speed_rpm") {
                    canonical_measurement_variable = "driver_speed_rad_s";
                    speed_in_rpm = true;
                } else if (measurement_variable == "load_speed_rpm") {
                    canonical_measurement_variable = "load_speed_rad_s";
                    speed_in_rpm = true;
                }
                if (speed_in_rpm) {
                    definition.setpoint =
                        model::rotational_speed_rpm_to_rad_s(
                            definition.setpoint);
                    for (auto& point : definition.setpoint_program) {
                        point.value =
                            model::rotational_speed_rpm_to_rad_s(point.value);
                    }
                    const double rad_s_to_rpm =
                        model::rotational_speed_rad_s_to_rpm(1.0);
                    definition.proportional_gain *= rad_s_to_rpm;
                    definition.integral_gain_per_s *= rad_s_to_rpm;
                }
            }
            const auto measurement_position = std::ranges::find_if(
                measurement_descriptor.variables,
                [&](const solver::EquationBlockVariableDefinition& variable) {
                    return variable.id == canonical_measurement_variable;
                });
            if (measurement_position == measurement_descriptor.variables.end()) {
                fail(
                    context + " references an unknown measurement variable: " +
                    measurement_variable);
            }
            const std::size_t measurement_local_index =
                static_cast<std::size_t>(std::distance(
                    measurement_descriptor.variables.begin(),
                    measurement_position));
            definition.measurement_device_value =
                device_value_begins[measurement_device->second] +
                measurement_local_index;
            const auto setpoint_outside_measurement_limits =
                [&](const double value) {
                    return value < measurement_position->minimum ||
                        value > measurement_position->maximum;
                };
            if (setpoint_outside_measurement_limits(definition.setpoint) ||
                std::ranges::any_of(
                    definition.setpoint_program,
                    [&](const CompiledRuntimeProgram::ControllerSetpointPoint&
                            point) {
                        return setpoint_outside_measurement_limits(point.value);
                    })) {
                fail(
                    context +
                    " setpoint or setpoint-program value is outside the "
                    "measurement limits");
            }
            if (type == "pi_device_value_to_device_input") {
                definition.kind =
                    CompiledRuntimeProgram::PiControllerKind::
                        device_input_from_device_value;
                const std::string output_device_id =
                    require_string(controller, "output_device_id", context);
                const auto output_device = device_indices.find(output_device_id);
                if (output_device == device_indices.end()) {
                    fail(
                        context + " references an unknown output device: " +
                        output_device_id);
                }
                const solver::EquationBlockDescriptor& output_descriptor =
                    network.network.equation_blocks[output_device->second]
                        ->descriptor();
                const std::string output_device_input =
                    require_string(controller, "output_device_input", context);
                const auto output_position = std::ranges::find_if(
                    output_descriptor.inputs,
                    [&](const solver::EquationBlockInputDefinition& input) {
                        return input.id == output_device_input;
                    });
                if (output_position == output_descriptor.inputs.end()) {
                    fail(
                        context +
                        " references an unknown output device input: " +
                        output_device_input);
                }
                const std::string command_key =
                    output_device_id + "\n" + output_device_input;
                if (!commanded_device_inputs.insert(command_key).second) {
                    fail(
                        "only one runtime command or controller may target "
                        "each device input");
                }
                if (output_minimum < output_position->minimum ||
                    output_maximum > output_position->maximum) {
                    fail(
                        context +
                        " output range exceeds the device-input limits");
                }
                definition.output_block_index = output_device->second;
                definition.output_block_input_index =
                    static_cast<std::size_t>(std::distance(
                        output_descriptor.inputs.begin(), output_position));
            } else {
                definition.kind =
                    CompiledRuntimeProgram::PiControllerKind::
                        boundary_liquid_enthalpy_offset_from_device_value;
                const std::string output_boundary_id =
                    require_string(controller, "output_boundary_id", context);
                const auto output_boundary =
                    boundary_indices.find(output_boundary_id);
                if (output_boundary == boundary_indices.end()) {
                    fail(
                        context + " references an unknown output boundary: " +
                        output_boundary_id);
                }
                const model::BoundaryPort& port =
                    network.boundary_ports[output_boundary->second];
                if (port.kind != model::BoundaryPortKind::prescribed_state) {
                    fail(
                        context +
                        " requires a prescribed-state output boundary");
                }
                if (!controlled_state_boundaries
                         .emplace(output_boundary->second, true)
                         .second) {
                    fail(
                        "only one controller may target each prescribed-state "
                        "boundary");
                }
                if (output_minimum < -5.0e5 || output_maximum > 5.0e5) {
                    fail(
                        context +
                        " liquid-enthalpy offset limits must be in [-5e5, 5e5]");
                }
                definition.output_boundary_index = output_boundary->second;
                bool found_track = false;
                for (std::size_t track = 0;
                     track < result.boundary_program_.track_count();
                     ++track) {
                    if (result.boundary_program_
                            .setpoint(network, track, 0.0)
                            .boundary_index == output_boundary->second) {
                        definition.output_boundary_track_index = track;
                        found_track = true;
                        break;
                    }
                }
                if (!found_track) {
                    fail(
                        context +
                        " output boundary has no runtime boundary track");
                }
            }
            initial_measurement =
                network.initial_state.device_values[
                    definition.measurement_device_value];
            initial_error = definition.setpoint - initial_measurement;
        }
        double initialized_integral = initial_integral;
        double initialized_output = std::clamp(
            bias + definition.proportional_gain * initial_error +
                initialized_integral,
            output_minimum,
            output_maximum);
        if (definition.automatic_mode_input_index.has_value() &&
            result.state_.input_latches[
                *definition.automatic_mode_input_index].value < 0.5) {
            initialized_output = result.state_.input_latches[
                *definition.manual_output_input_index].value;
            initialized_integral = std::clamp(
                initialized_output - bias -
                    definition.proportional_gain * initial_error,
                integral_minimum,
                integral_maximum);
        }
        if (definition.enable_input_index.has_value() &&
            result.state_.input_latches[
                *definition.enable_input_index].value < 0.5) {
            initialized_output = definition.disabled_output;
            initialized_integral = std::clamp(
                initialized_output - bias -
                    definition.proportional_gain * initial_error,
                integral_minimum,
                integral_maximum);
        }
        result.controllers_.push_back(std::move(definition));
        result.state_.controllers.push_back({
            .integral = initialized_integral,
            .held_output = initialized_output,
            .next_execution_cycle = phase_cycles,
            .filtered_measurement = result.controllers_.back()
                    .measurement_filter_time_constant_s > 0.0
                ? initial_measurement
                : 0.0,
            .measurement_filter_initialized =
                result.controllers_.back()
                    .measurement_filter_time_constant_s > 0.0,
        });
    }
    std::vector<std::size_t> order(result.controllers_.size());
    for (std::size_t index = 0; index < order.size(); ++index) {
        order[index] = index;
    }
    std::ranges::sort(order, [&](const std::size_t left, const std::size_t right) {
        return result.controllers_[left].id < result.controllers_[right].id;
    });
    std::vector<CompiledRuntimeProgram::PiControllerDefinition> sorted_definitions;
    std::vector<ControllerRuntimeState> sorted_states;
    sorted_definitions.reserve(order.size());
    sorted_states.reserve(order.size());
    for (const std::size_t index : order) {
        sorted_definitions.push_back(std::move(result.controllers_[index]));
        sorted_states.push_back(result.state_.controllers[index]);
    }
    result.controllers_ = std::move(sorted_definitions);
    result.state_.controllers = std::move(sorted_states);
    const bool uses_node_measurements = std::ranges::any_of(
        result.controllers_,
        [](const CompiledRuntimeProgram::PiControllerDefinition& definition) {
            return definition.kind ==
                    CompiledRuntimeProgram::PiControllerKind::
                        boundary_liquid_enthalpy_offset_from_pipe_segment_measurement ||
                std::ranges::any_of(
                    definition.measurement_terms,
                    [](const CompiledRuntimeProgram::
                            MeasurementTermDefinition& term) {
                        return term.kind ==
                            CompiledRuntimeProgram::MeasurementSourceKind::
                                node_engineering_result;
                    });
        });
    if (uses_node_measurements) {
        result.measurement_bus_.configure_node_measurements(
            network.pipe_segment_ids.size());
    }
    return result;
}

}  // namespace pts::runtime
