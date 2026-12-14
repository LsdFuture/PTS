#include "pts/application/signal_module.hpp"

#include "model_execution_internal.hpp"
#include "pts/devices/finite_thermal_connection.hpp"
#include "pts/devices/single_phase_compressible_control_volume.hpp"
#include "pts/model/document_io.hpp"
#include "pts/runtime/committed_measurement_bus.hpp"
#include "pts/runtime/operator_controls.hpp"
#include "pts/runtime/runtime_program_compiler.hpp"
#include "pts/runtime/simulation_runtime.hpp"

#include <algorithm>
#include <cmath>
#include <limits>
#include <map>
#include <set>
#include <stdexcept>

namespace pts::application {
namespace {
using Json = nlohmann::json;

void require(bool value, const std::string& message) {
    if (!value) throw std::invalid_argument(message);
}

void fields(const Json& object, std::initializer_list<std::string_view> allowed) {
    require(object.is_object(), "module configuration must be an object");
    for (auto it = object.begin(); it != object.end(); ++it) {
        require(std::ranges::find(allowed, it.key()) != allowed.end(),
                "unsupported module configuration field: " + it.key());
    }
}

std::string name(const Json& value, const char* key) {
    const auto result = value.at(key).get<std::string>();
    require(!result.empty(), std::string{"empty field: "} + key);
    return result;
}

const Json& find_id(const Json& array, const std::string& id) {
    const auto found = std::ranges::find_if(array, [&](const Json& item) {
        return item.at("id") == id;
    });
    require(found != array.end(), "unknown module signal/control: " + id);
    return *found;
}

void valid_value(const Json& field, double value) {
    require(std::isfinite(value) && value >= field.at("minimum").get<double>() &&
            value <= field.at("maximum").get<double>(), "signal value outside declared range");
    if (field.contains("allowed_values")) {
        require(std::ranges::any_of(field.at("allowed_values"), [&](const Json& option) {
            return option.at("value").get<double>() == value;
        }), "signal value is not an allowed discrete command");
    }
}
} // namespace

struct SignalModule::Implementation {
    struct Input { std::string input_id; bool external{}; Json metadata; };
    struct Output {
        enum class Kind { variable, measurement, engineering, thermal_input, node, control } kind{};
        struct ThermalLink { std::size_t block; std::size_t coordinate; double sign; };
        std::string id;
        std::string unit;
        std::size_t object{};
        std::size_t coordinate{};
        model::EngineeringNodeMeasurement node_measurement{};
        bool averaged_heat_to_fluid{};
        std::vector<ThermalLink> thermal_links;
    };
    model::CompiledNetwork network;
    core::ModelState state;
    solver::NetworkStepSettings settings;
    std::optional<runtime::CompiledRuntimeProgram> program;
    std::unique_ptr<solver::FiveEquationNetworkStepper> stepper;
    std::unique_ptr<runtime::SimulationRuntime> runtime;
    runtime::CommittedMeasurementBus bus;
    std::map<std::string, Input> inputs;
    std::vector<Output> selected_outputs;
    std::map<std::string, double> pending;
    Json catalog;
    Json frame;
    std::string role;
    bool paced{};
    bool failed{};
    std::string failure_detail;
    std::uint64_t interval_cycles{};
    std::uint64_t received_sequence{};
    std::uint64_t applied_sequence{};

    void publish() {
        if (bus.node_measurements_enabled()) bus.refresh_node_measurements(network, state, *stepper);
        Json values = Json::object();
        for (const auto& output : selected_outputs) {
            double value{};
            switch (output.kind) {
            case Output::Kind::variable:
                value = state.device_values.at(output.coordinate); break;
            case Output::Kind::measurement:
                value = network.network.equation_blocks.at(output.object)->control_measurement(output.coordinate, state); break;
            case Output::Kind::engineering:
                value = stepper->committed_equation_block_engineering_measurements(output.object)[output.coordinate];
                if (output.averaged_heat_to_fluid) {
                    for (const auto& sample : stepper->committed_thermal_observations()) {
                        if (sample.block_index == output.object && sample.interval_s > 0.0) {
                            value = sample.heat_to_fluid_w;
                            break;
                        }
                    }
                }
                break;
            case Output::Kind::thermal_input:
                for (const auto& link : output.thermal_links) {
                    double heat = state.device_values.at(link.coordinate);
                    for (const auto& sample : stepper->committed_thermal_observations()) {
                        if (sample.block_index == link.block && sample.interval_s > 0.0) {
                            heat = sample.connection_heat_flow_w;
                            break;
                        }
                    }
                    value += link.sign * heat;
                }
                break;
            case Output::Kind::node:
                value = bus.node_value(output.object, output.node_measurement); break;
            case Output::Kind::control:
                value = program->controller_observation(output.object).at(output.coordinate); break;
            }
            require(std::isfinite(value), "non-finite committed module output: " + output.id);
            values[output.id] = value;
        }
        frame = {{"schema_version", 1}, {"cycle", state.committed_cycle},
                 {"simulation_time_s", state.committed_cycle * settings.outer_step_s},
                 {"applied_input_sequence", applied_sequence}, {"quality", "committed"},
                 {"values", std::move(values)}};
    }
};

SignalModule::SignalModule(const Json& configuration, const std::filesystem::path& directory)
    : implementation_(std::make_unique<Implementation>()) {
    auto& p = *implementation_;
    fields(configuration, {"schema_version", "model_package", "solver", "scenario", "time", "inputs", "outputs", "control_monitoring"});
    require(configuration.at("schema_version") == 1, "unsupported signal module schema");
    require(configuration.at("inputs").is_array() && configuration.at("outputs").is_array(),
            "inputs and outputs must be arrays");
    auto file = [&](const char* key) {
        const auto text = name(configuration, key);
        return directory / std::filesystem::path{std::u8string(text.begin(), text.end())};
    };
    p.network = model::load_model_package_for_runtime(read_binary_file(file("model_package"), "module model package"));
    p.state = p.network.initial_state;
    p.settings = model::compile_rt_solver_settings(model::read_json_document(file("solver")));
    const auto& time = configuration.at("time");
    fields(time, {"role", "communication_step_s", "pacing", "enforce_compute_deadline", "run_until_stopped"});
    p.role = name(time, "role");
    require(p.role == "master" || p.role == "slave", "time role must be master or slave");
    const auto pacing = time.value("pacing", p.role == "master" ? "wall_clock" : "external");
    require(p.role == "master" ? pacing == "wall_clock" || pacing == "fast" : pacing == "external",
            "slave time is driven externally; master pacing is wall_clock or fast");
    p.paced = pacing == "wall_clock";
    const double step = time.at("communication_step_s").get<double>();
    const double cycles = step / p.settings.outer_step_s;
    require(std::isfinite(cycles) && cycles >= 1 && cycles <= 1000 &&
            std::abs(cycles - std::round(cycles)) <= 1e-9,
            "communication step must be 1..1000 integral solver base steps");
    p.interval_cycles = static_cast<std::uint64_t>(std::llround(cycles));
    if (!time.value("enforce_compute_deadline", false)) p.settings.deadline_s = 86400.;
    auto scenario = model::read_json_document(file("scenario"));
    auto prepared = runtime::prepare_operator_controls(p.network, scenario);
    auto& controls = prepared.catalog.at("controls");
    auto& source_inputs = scenario.at("inputs");
    std::set<std::string> owned_inputs;
    std::set<std::string> freeze;
    Json exported_inputs = Json::array();
    for (const auto& binding : configuration.at("inputs")) {
        fields(binding, {"id", "control_id", "role", "source", "initial_value"});
        const auto id = name(binding, "id");
        const auto source = name(binding, "source");
        require(source == "internal" || source == "external", "control source must be internal or external");
        const auto& control = find_id(controls, name(binding, "control_id"));
        require(control.at("kind") != "boundary_manual", "physical boundary bindings are not part of signal-only module v1");
        const auto field_role = binding.value("role", control.at("kind") == "automatic" ? "manual" : "value");
        require(field_role == "manual" || field_role == "value" || field_role == "setpoint",
                "module inputs expose value, manual or setpoint roles only");
        const auto target = std::ranges::find_if(control.at("fields"), [&](const Json& f) { return f.at("role") == field_role; });
        require(target != control.at("fields").end(), "selected control has no requested signal role");
        const std::string input_id = target->at("input_id");
        require(owned_inputs.insert(input_id).second, "one runtime input cannot have two exported owners");
        require(p.inputs.emplace(id, Implementation::Input{input_id, source == "external", *target}).second,
                "duplicate exported input id");
        if (source == "external") {
            freeze.insert(input_id);
            if (binding.contains("initial_value")) {
                const double initial = binding.at("initial_value").get<double>();
                valid_value(*target, initial);
                for (auto& input : source_inputs) if (input.at("id") == input_id) input["initial_value"] = initial;
            }
            if (field_role == "manual") {
                const auto mode = std::ranges::find_if(control.at("fields"), [](const Json& f) { return f.at("role") == "mode"; });
                require(mode != control.at("fields").end(), "external automatic-controller takeover requires an explicit manual/mode pair");
                const std::string mode_id = mode->at("input_id");
                for (const auto& other : scenario.at("controllers")) {
                    if (other.value("automatic_mode_input_id", std::string{}) == mode_id) {
                        require(other.value("manual_output_input_id", std::string{}) == input_id,
                                "external takeover requires independent ownership of a shared automatic-mode signal");
                    }
                }
                require(owned_inputs.insert(mode_id).second, "conflicting controller ownership");
                freeze.insert(mode_id);
                for (auto& input : source_inputs) if (input.at("id") == mode_id) input["initial_value"] = 0.;
            }
        } else {
            require(!binding.contains("initial_value"), "internal signal initialization belongs to the scenario");
        }
        auto metadata = *target;
        metadata["id"] = id;
        metadata["source"] = source;
        metadata["control_id"] = control.at("id");
        if (binding.contains("initial_value")) metadata["initial_value"] = binding.at("initial_value");
        exported_inputs.push_back(std::move(metadata));
    }
    // External ownership replaces scheduled writes to those latches, never
    // removes safety logic. Reject an interlock conflict instead of bypassing it.
    for (const auto& controller : scenario.at("controllers")) {
        if (controller.at("type") != "threshold_interlock_to_inputs") continue;
        for (const auto* key : {"enable_input_id", "reset_input_id"}) {
            require(!controller.contains(key) || !freeze.contains(controller.at(key).get<std::string>()),
                    "external signal conflicts with an internal safety interlock enable/reset");
        }
        for (const auto& action : controller.at("actions")) {
            require(!freeze.contains(action.at("input_id").get<std::string>()),
                    "external signal conflicts with an internal safety interlock");
        }
    }
    Json removed_events = Json::array();
    Json events = Json::array();
    for (const auto& event : scenario.at("events")) {
        if (freeze.contains(event.at("input_id").get<std::string>())) removed_events.push_back(event.at("stable_id"));
        else events.push_back(event);
    }
    scenario["events"] = std::move(events);
    p.program = runtime::compile_runtime_program(p.network, scenario);
    if (time.value("run_until_stopped", false)) p.program->enable_continuous_execution();
    require(std::abs(p.program->sample_period_s()-p.settings.outer_step_s) < 1e-12,
            "scenario sample period must equal solver base step");
    require(p.program->continuous_execution() || p.program->duration_cycles() % p.interval_cycles == 0,
            "scenario duration must contain whole communication intervals");
    require((p.program->continuous_execution() || p.state.committed_cycle <= p.program->duration_cycles()) &&
            p.state.committed_cycle % p.interval_cycles == 0,
            "initial state cycle must lie on the communication grid within scenario duration");
    for (const auto& input : source_inputs) p.received_sequence = std::max(p.received_sequence, input.value("initial_sequence", std::uint64_t{}));
    p.applied_sequence = p.received_sequence;
    std::set<std::string> output_ids;
    Json exported_outputs = Json::array();
    for (const auto& binding : configuration.at("outputs")) {
        fields(binding, {"id", "device_id", "pipe_segment_id", "measurement_id"});
        Implementation::Output output;
        output.id = name(binding, "id");
        require(output_ids.insert(output.id).second, "duplicate output signal id");
        const auto measurement = name(binding, "measurement_id");
        require(binding.contains("device_id") != binding.contains("pipe_segment_id"), "output requires exactly one source object");
        if (binding.contains("device_id")) {
            const auto device = std::ranges::find(p.network.device_ids, name(binding, "device_id"));
            require(device != p.network.device_ids.end(), "unknown output device");
            output.object = static_cast<std::size_t>(device-p.network.device_ids.begin());
            const auto& descriptor = p.network.network.equation_blocks[output.object]->descriptor();
            const auto derived = std::ranges::find(descriptor.control_measurements, measurement, &solver::EquationBlockControlMeasurementDefinition::id);
            const auto engineering = std::ranges::find(descriptor.engineering_measurements, measurement, &solver::EquationBlockEngineeringMeasurementDefinition::id);
            if (derived != descriptor.control_measurements.end()) {
                output.kind = Implementation::Output::Kind::measurement;
                output.coordinate = static_cast<std::size_t>(derived-descriptor.control_measurements.begin());
                output.unit = derived->unit;
            } else if (engineering != descriptor.engineering_measurements.end()) {
                output.kind = Implementation::Output::Kind::engineering;
                output.coordinate = static_cast<std::size_t>(engineering-descriptor.engineering_measurements.begin());
                output.unit = engineering->unit;
                output.averaged_heat_to_fluid = measurement == "structure_to_fluid_heat_w";
            } else if (descriptor.type_id == "single_phase_heat_receiver_v1" && measurement == "structure_heat_input_w") {
                output.kind = Implementation::Output::Kind::thermal_input;
                output.unit = "W";
                const auto& receiver = dynamic_cast<const devices::SinglePhaseCompressibleControlVolumeEquationBlockDefinition&>(
                    *p.network.network.equation_blocks[output.object]);
                const auto energy_row = receiver.parameters().first_device_value + 2U;
                for (std::size_t link = 0; link < p.network.network.equation_blocks.size(); ++link) {
                    const auto* thermal = dynamic_cast<const devices::FiniteThermalConnectionEquationBlockDefinition*>(
                        p.network.network.equation_blocks[link].get());
                    if (thermal == nullptr) continue;
                    const auto& source = thermal->parameters();
                    const double sign = (source.to.energy_equation_index == energy_row ? 1.0 : 0.0) -
                        (source.from.energy_equation_index == energy_row ? 1.0 : 0.0);
                    if (sign != 0.0) output.thermal_links.push_back({link, source.heat_flow_device_value, sign});
                }
            } else {
                const auto variable = std::ranges::find(descriptor.variables, measurement, &solver::EquationBlockVariableDefinition::id);
                require(variable != descriptor.variables.end(), "output is not a declared engineering/control measurement or state");
                output.kind = Implementation::Output::Kind::variable;
                output.coordinate = static_cast<std::size_t>(variable-descriptor.variables.begin());
                for (std::size_t i = 0; i < output.object; ++i) output.coordinate += p.network.network.equation_blocks[i]->descriptor().variables.size();
                output.unit = variable->unit;
            }
        } else {
            const auto node = std::ranges::find(p.network.pipe_segment_ids, name(binding, "pipe_segment_id"));
            require(node != p.network.pipe_segment_ids.end(), "unknown output pipe segment");
            const auto kind = model::engineering_node_measurement_from_id(measurement);
            require(kind.has_value(), "unknown pipe segment measurement");
            output.kind = Implementation::Output::Kind::node;
            output.object = static_cast<std::size_t>(node-p.network.pipe_segment_ids.begin());
            output.node_measurement = *kind;
            output.unit = model::engineering_node_measurement_unit(*kind);
            p.bus.configure_node_measurements(p.network.network.nodes.size());
        }
        auto metadata = binding;
        metadata["unit"] = output.unit;
        exported_outputs.push_back(std::move(metadata));
        p.selected_outputs.push_back(std::move(output));
    }
    Json available_controls = Json::array();
    for (const auto& control : controls) {
        if (control.at("kind") != "boundary_manual") available_controls.push_back(control);
    }
    // This optional expansion preserves explicit signal selections for existing
    // integrations. Metadata is constructed once; publish only reads POD caches.
    const bool monitor_controls = configuration.value("control_monitoring", false);
    Json controller_catalog = Json::array();
    for (std::size_t index = 0; index < p.program->controller_count(); ++index) {
        const std::string id{p.program->controller_id(index)};
        const auto& definition = find_id(scenario.at("controllers"), id);
        const bool pi = definition.at("type") != "threshold_interlock_to_inputs";
        const auto control = std::ranges::find_if(controls, [&](const Json& item) {
            return item.value("controller_id", std::string{}) == id;
        });
        std::string pv_unit, output_unit;
        if (control != controls.end()) {
            for (const auto& field : control->at("fields")) {
                if (field.at("role") == "setpoint") pv_unit = field.value("unit", "1");
                if (field.at("role") == "manual") output_unit = field.value("unit", "1");
            }
        }
        if (definition.contains("output_device_id")) {
            const auto device = std::ranges::find(p.network.device_ids, definition.at("output_device_id").get<std::string>());
            if (device != p.network.device_ids.end()) {
                const auto& inputs = p.network.network.equation_blocks[device-p.network.device_ids.begin()]->descriptor().inputs;
                const auto input = std::ranges::find(inputs, definition.at("output_device_input").get<std::string>(), &solver::EquationBlockInputDefinition::id);
                if (input != inputs.end()) output_unit = input->unit;
            }
        } else if (definition.at("type") == "pi_boundary_flow") {
            output_unit = "kg/s";
        } else if (pi) {
            output_unit = "J/kg";
        }
        if (pv_unit.empty()) {
            const std::string input_id = definition.value("setpoint_input_id", definition.value("input_id", std::string{}));
            const auto input = std::ranges::find_if(source_inputs, [&](const Json& item) { return item.at("id") == input_id; });
            if (input != source_inputs.end()) pv_unit = input->value("unit", "");
        }
        const bool monitoring_available = pi && monitor_controls && !pv_unit.empty() && !output_unit.empty();
        Json entry = {{"id", id}, {"name", definition.value("display_name_zh", id)},
            {"algorithm", definition.at("type")}, {"algorithm_version", "pts_runtime_program_v1"},
            {"period_s", definition.at("period_s")}, {"phase_s", definition.value("phase_s", 0.0)},
            {"setpoint_unit", pv_unit}, {"output_unit", output_unit},
            {"configuration", definition}, {"runtime_signals", Json::object()}, {"signal_metadata", Json::object()},
            {"capabilities", {{"monitoring", monitoring_available}, {"online_tuning", false}, {"online_mode_switch", false},
                              {"modeled_manual", definition.contains("manual_output_input_id")},
                              {"modeled_enable", definition.contains("enable_input_id")}, {"tracking", pi}}},
            {"parameters", Json::object()}};
        const auto sp = definition.value("setpoint_input_id", std::string{});
        const auto binding = std::ranges::find_if(p.inputs, [&](const auto& item) { return item.second.input_id == sp; });
        entry["setpoint_source"] = sp.empty() ? definition.contains("setpoint_program") ? "time_program" : "fixed" :
            binding != p.inputs.end() && binding->second.external ? "external_input" : "internal_input";
        entry["setpoint_input_id"] = sp;
        entry["output_semantics"] = "effective_device_input_not_actuator_measurement";
        entry["integral_semantics"] = "post_integration_anti_windup_and_manual_or_disabled_tracking";
        entry["limiting_semantics"] = "flag_if_any_limiter_evaluation_clipped_during_this_execution";
        entry["unlimited_output_semantics"] = "final_automatic_PI_request_or_manual_request_or_disabled_forced_value";
        entry["setpoint_owner_codes"] = {{"0", "fixed"}, {"1", "time_program"}, {"2", "input_latch_see_setpoint_source"}};
        entry["output_owner_codes"] = {{"0", "internal_pi"}, {"1", "manual_input"}, {"2", "disabled_permissive"}};
        for (const auto& key : {"period_s", "phase_s", "proportional_gain", "integral_gain_per_s", "bias", "initial_integral",
             "integral_minimum", "integral_maximum", "output_minimum", "output_maximum", "anti_windup_gain_per_s",
             "maximum_output_rise_per_s", "maximum_output_fall_per_s", "measurement_filter_time_constant_s"}) {
            const std::string field{key};
            Json parameter;
            if (definition.contains(key)) parameter = definition.at(key);
            else if (field == "phase_s" || field == "anti_windup_gain_per_s" || field == "measurement_filter_time_constant_s") parameter = 0.0;
            else if (field.starts_with("maximum_output_")) parameter = nullptr; // no rate limit
            else continue;
            const std::string unit = field == "period_s" || field == "phase_s" || field == "measurement_filter_time_constant_s" ? "s" :
                field == "proportional_gain" ? output_unit + "/(" + pv_unit + ")" :
                field == "integral_gain_per_s" ? output_unit + "/(" + pv_unit + ")/s" :
                field == "anti_windup_gain_per_s" ? "1/s" :
                field.starts_with("maximum_output_") ? output_unit + "/s" : output_unit;
            entry["parameters"][field] = {{"value", parameter}, {"unit", unit}, {"permission", "initialization_only"},
                {"minimum", nullptr}, {"maximum", nullptr}, {"validation", "runtime_program_cross_field_constraints"},
                {"source", definition.contains(key) ? "scenario" : "kernel_default"}};
            if (field == "phase_s" || field == "anti_windup_gain_per_s" || field == "measurement_filter_time_constant_s") entry["parameters"][field]["minimum"] = 0.0;
            if (field == "period_s") entry["parameters"][field]["minimum"] = p.settings.outer_step_s;
            if (field == "initial_integral") {
                entry["parameters"][field]["minimum"] = definition.at("integral_minimum");
                entry["parameters"][field]["maximum"] = definition.at("integral_maximum");
            }
        }
        if (!monitoring_available) entry["unavailable_reason"] = !pi ? "interlock_is_not_a_PI_controller" :
            !monitor_controls ? "control_monitoring_not_selected" : "controlled_or_output_quantity_unit_not_declared";
        if (monitoring_available) {
            for (std::size_t signal = 0; signal < runtime::control_signal_names.size(); ++signal) {
                const std::string field{runtime::control_signal_names[signal]};
                // Error-input boundary PI has no internal SP/PV pair.
                if (definition.at("type") == "pi_boundary_flow" && signal <= 2) {
                    entry["unavailable_signals"][field] = "controller_consumes_precomputed_error";
                    continue;
                }
                const std::string signal_id = "control." + id + "." + field;
                require(output_ids.insert(signal_id).second, "control output signal id conflicts with selected output: " + signal_id);
                const std::string unit = signal <= 3 ? pv_unit : signal <= 7 ? output_unit :
                    field == "last_execution_time_s" ? "s" : "1";
                p.selected_outputs.push_back({.kind = Implementation::Output::Kind::control, .id = signal_id, .unit = unit,
                    .object = index, .coordinate = signal});
                exported_outputs.push_back({{"id", signal_id}, {"controller_id", id}, {"measurement_id", field}, {"unit", unit},
                    {"value_type", "Real"}, {"variability", "discrete"}, {"sampling", "last_accepted_control_execution"}});
                entry["runtime_signals"][field] = "output." + signal_id;
                entry["signal_metadata"][field] = {{"unit", unit}, {"value_type", "Real"},
                    {"validity_signal", "output.control." + id + ".runtime_valid"}};
            }
        }
        controller_catalog.push_back(std::move(entry));
    }
    Json available_outputs = Json::array();
    for (std::size_t i = 0; i < p.network.device_ids.size(); ++i) {
        const auto& descriptor = p.network.network.equation_blocks[i]->descriptor();
        std::set<std::string> ids;
        auto add = [&](const auto& definition) {
            if (ids.insert(definition.id).second) available_outputs.push_back({
                {"device_id", p.network.device_ids[i]}, {"measurement_id", definition.id}, {"unit", definition.unit}});
        };
        for (const auto& measurement : descriptor.control_measurements) add(measurement);
        for (const auto& measurement : descriptor.engineering_measurements) add(measurement);
        for (const auto& variable : descriptor.variables) add(variable);
        if (descriptor.type_id == "single_phase_heat_receiver_v1") {
            add(solver::EquationBlockEngineeringMeasurementDefinition{"structure_heat_input_w", "W"});
        }
    }
    Json pipe_measurements = Json::array();
    for (const auto* id : {"pressure_pa", "vapor_volume_fraction", "vapor_mass_fraction", "vapor_present",
                          "liquid_present", "saturation_temperature_k", "vapor_temperature_k", "liquid_temperature_k",
                          "vapor_superheat_k", "liquid_subcooling_k", "phase_temperature_difference_k",
                          "vapor_density_kg_m3", "liquid_density_kg_m3", "mixture_density_kg_m3", "vapor_mass_kg",
                          "liquid_mass_kg", "total_mass_kg", "mixture_specific_enthalpy_j_kg"}) {
        pipe_measurements.push_back({{"measurement_id", id},
            {"unit", model::engineering_node_measurement_unit(*model::engineering_node_measurement_from_id(id))}});
    }
    p.stepper = std::make_unique<solver::FiveEquationNetworkStepper>(p.network.network);
    p.program->declare_initial_boundaries(p.network, *p.stepper);
    p.stepper->prepare(p.state, p.settings.outer_step_s);
    p.program->apply_initial_conditions(p.network, *p.stepper);
    p.runtime = std::make_unique<runtime::SimulationRuntime>(p.network, p.state, *p.stepper,
                                                          p.settings.outer_step_s, nullptr, &*p.program);
    p.catalog = {{"schema_version", 1}, {"model_id", p.network.model_id}, {"time_role", p.role},
        {"duration_s", p.program->continuous_execution() ? Json(nullptr) : Json(p.program->duration_cycles() * p.settings.outer_step_s)},
        {"run_until_stopped", p.program->continuous_execution()},
        {"initial_simulation_time_s", p.state.committed_cycle * p.settings.outer_step_s},
        {"base_step_s", p.settings.outer_step_s}, {"communication_step_s", communication_step_s()},
        {"pacing", pacing}, {"enforce_compute_deadline", time.value("enforce_compute_deadline", false)},
        {"inputs", std::move(exported_inputs)}, {"outputs", std::move(exported_outputs)},
        {"control_catalog", {{"schema_version", 1}, {"catalog_type", "pts_control_catalog"},
            {"snapshot_semantics", "last_accepted_controller_execution_read_only"}, {"controllers", std::move(controller_catalog)}}},
        {"available_controls", std::move(available_controls)}, {"available_device_outputs", std::move(available_outputs)},
        {"available_pipe_segment_ids", p.network.pipe_segment_ids}, {"pipe_segment_measurements", std::move(pipe_measurements)},
        {"disabled_scheduled_events", std::move(removed_events)}, {"physical_port_coupling", false}};
    p.publish();
}

SignalModule::~SignalModule() = default;
Json SignalModule::describe() const { return implementation_->catalog; }
Json SignalModule::outputs() const {
    auto result = implementation_->frame;
    result["received_input_sequence"] = implementation_->received_sequence;
    result["status"] = implementation_->failed ? "failed" : finished() ? "completed" : "ready";
    if (implementation_->failed) {
        result["error"] = implementation_->failure_detail;
        result["interval_rolled_back"] = true;
    }
    return result;
}
bool SignalModule::is_time_master() const { return implementation_->role == "master"; }
bool SignalModule::wall_clock_paced() const { return implementation_->paced; }
double SignalModule::communication_step_s() const { return implementation_->interval_cycles * implementation_->settings.outer_step_s; }
bool SignalModule::finished() const {
    const auto& p = *implementation_;
    return p.failed || (!p.program->continuous_execution() && p.state.committed_cycle >= p.program->duration_cycles());
}

void SignalModule::set_inputs(const Json& values, std::uint64_t sequence, std::uint64_t expected_cycle) {
    auto& p = *implementation_;
    require(!finished(), "module is completed or failed");
    require(expected_cycle == p.state.committed_cycle, "stale input timestamp/cycle");
    require(sequence > p.received_sequence, "stale or duplicate input sequence");
    require(values.is_object() && !values.empty(), "input batch must be a nonempty object");
    auto staged = p.pending;
    for (auto it = values.begin(); it != values.end(); ++it) {
        const auto input = p.inputs.find(it.key());
        require(input != p.inputs.end(), "unknown exported input: " + it.key());
        require(input->second.external, "input is owned by internal controls: " + it.key());
        const double value = it.value().get<double>();
        valid_value(input->second.metadata, value);
        staged[input->second.input_id] = value;
    }
    p.pending.swap(staged);
    p.received_sequence = sequence;
}

Json SignalModule::advance(std::uint64_t expected_cycle, bool master_tick) {
    auto& p = *implementation_;
    require(master_tick == is_time_master(), "time authority violation");
    require(expected_cycle == p.state.committed_cycle, "stale step timestamp/cycle");
    require(!finished(), "module is completed or failed");
    const auto checkpoint = p.runtime->checkpoint();
    const auto applied_before = p.applied_sequence;
    try {
        for (const auto& [id, value] : p.pending) require(p.program->stage_input(id, value, p.received_sequence), "runtime rejected staged input sequence");
        require(p.state.committed_cycle <= std::numeric_limits<std::uint64_t>::max() - p.interval_cycles,
                "simulation cycle counter exhausted");
        const auto end = p.state.committed_cycle + p.interval_cycles;
        while (p.state.committed_cycle < end) {
            auto settings = p.settings;
            settings.committed_cycle_increment = 1;
            const auto cycle = p.state.committed_cycle;
            const auto attempt = p.runtime->advance_interval(cycle, cycle+1, settings, false);
            if (attempt.result.report.status != runtime::StepStatus::committed) {
                throw std::runtime_error(std::string{attempt.result.report.reason} + ": " + attempt.exception_detail);
            }
        }
        p.applied_sequence = p.received_sequence;
        p.publish();
        p.pending.clear();
    } catch (const std::exception& error) {
        p.runtime->restore(checkpoint);
        p.applied_sequence = applied_before;
        p.failed = true;
        p.failure_detail = error.what();
        return outputs();
    }
    return outputs();
}
} // namespace pts::application
