#include "pts/runtime/runtime_program.hpp"

#include "pts/model/engineering_input.hpp"

#include <algorithm>
#include <cmath>
#include <ranges>
#include <string>

namespace pts::runtime {

namespace {

using Json = nlohmann::json;

}  // namespace

std::size_t CompiledRuntimeProgram::find_input(
    const std::string_view input_id) const {
    const auto found = std::ranges::find(inputs_, input_id, &InputDefinition::id);
    if (found == inputs_.end()) {
        throw std::out_of_range("runtime input id is not compiled: " +
                                std::string(input_id));
    }
    return static_cast<std::size_t>(found - inputs_.begin());
}

void CompiledRuntimeProgram::apply_input_update(
    const std::size_t input_index,
    const double value,
    const std::uint64_t sequence) {
    const InputDefinition& definition = inputs_.at(input_index);
    if (!std::isfinite(value) || value < definition.minimum ||
        value > definition.maximum) {
        throw std::out_of_range("runtime input value is outside its compiled range");
    }
    InputLatchRuntimeState& latch = state_.input_latches.at(input_index);
    if (latch.pending && sequence <= latch.pending_sequence) {
        return;
    }
    if (sequence <= latch.sequence) {
        return;
    }
    latch.value = value;
    latch.sequence = sequence;
    latch.pending = false;
    latch.pending_value = 0.0;
    latch.pending_sequence = 0U;
}

bool CompiledRuntimeProgram::stage_input(
    const std::string_view input_id,
    const double value,
    const std::uint64_t sequence) {
    const std::size_t input_index = find_input(input_id);
    return stage_input_update(input_index, value, sequence);
}

bool CompiledRuntimeProgram::stage_input_update(
    const std::size_t input_index,
    const double value,
    const std::uint64_t sequence) {
    const InputDefinition& definition = inputs_[input_index];
    if (!std::isfinite(value) || value < definition.minimum ||
        value > definition.maximum) {
        throw std::out_of_range("runtime input value is outside its compiled range");
    }
    InputLatchRuntimeState& latch = state_.input_latches[input_index];
    const std::uint64_t newest = latch.pending
        ? std::max(latch.sequence, latch.pending_sequence)
        : latch.sequence;
    if (sequence <= newest) {
        return false;
    }
    latch.pending = true;
    latch.pending_value = value;
    latch.pending_sequence = sequence;
    return true;
}

void CompiledRuntimeProgram::prepare_interval(
    const model::CompiledNetwork& network,
    const std::uint64_t begin_cycle,
    const std::uint64_t end_cycle,
    const core::ModelState& committed,
    solver::FiveEquationNetworkStepper& stepper) {
    if (begin_cycle >= end_cycle ||
        (!continuous_execution_ && end_cycle > duration_cycles_)) {
        throw std::out_of_range(
            "runtime interval is outside the compiled program");
    }
    if (state_.next_event_index < events_.size()) {
        const std::uint64_t next_event_cycle =
            events_[state_.next_event_index].cycle;
        if (next_event_cycle > begin_cycle &&
            next_event_cycle < end_cycle) {
            throw std::invalid_argument(
                "runtime physical interval may not cross a scheduled event");
        }
    }

    const double interval_s =
        static_cast<double>(end_cycle - begin_cycle) * sample_period_s_;
    measurement_bus_.refresh_node_measurements(network, committed, stepper);
    const auto read_measurement =
        [&](const MeasurementTermDefinition& term) -> double {
            if (term.kind == MeasurementSourceKind::device_value) {
                return committed.device_values.at(term.value_index);
            }
            if (term.kind ==
                MeasurementSourceKind::device_control_measurement) {
                return network.network.equation_blocks.at(term.block_index)
                    ->control_measurement_at(
                        term.control_measurement_index, committed, term.device_value_begin);
            }
            if (term.kind == MeasurementSourceKind::node_engineering_result) {
                return measurement_bus_.node_value(
                    term.node_index, term.node_measurement);
            }
            if (term.network_flow) {
                return measurement_bus_.network_flow_value(
                    stepper, term.flow_index, term.flow_measurement);
            }
            return measurement_bus_.equation_block_flow_value(
                stepper, term.block_index, term.flow_measurement);
        };
    for (std::size_t index = 0; index < state_.input_latches.size(); ++index) {
        InputLatchRuntimeState& latch = state_.input_latches[index];
        if (latch.pending) {
            const InputDefinition& definition = inputs_[index];
            const double difference = latch.pending_value - latch.value;
            const double rate = difference >= 0.0
                ? definition.maximum_rise_rate_per_s
                : definition.maximum_fall_rate_per_s;
            const double maximum_change = rate * interval_s;
            if (!std::isfinite(rate) ||
                std::abs(difference) <= maximum_change) {
                const double target = latch.pending_value;
                const std::uint64_t target_sequence =
                    latch.pending_sequence;
                latch.pending = false;
                latch.pending_value = 0.0;
                latch.pending_sequence = 0U;
                apply_input_update(index, target, target_sequence);
            } else {
                latch.value += std::copysign(maximum_change, difference);
            }
        }
    }

    for (std::uint64_t cycle = begin_cycle; cycle < end_cycle; ++cycle) {
        while (state_.next_event_index < events_.size() &&
               events_[state_.next_event_index].cycle == cycle) {
            const ScheduledEvent& event = events_[state_.next_event_index];
            const InputDefinition& definition = inputs_[event.input_index];
            const InputLatchRuntimeState& latch =
                state_.input_latches[event.input_index];
            const double rate = event.value >= latch.value
                ? definition.maximum_rise_rate_per_s
                : definition.maximum_fall_rate_per_s;
            if (std::isfinite(rate)) {
                static_cast<void>(stage_input_update(
                    event.input_index, event.value, event.sequence));
            } else {
                apply_input_update(
                    event.input_index, event.value, event.sequence);
            }
            ++state_.next_event_index;
        }
        if (state_.next_event_index < events_.size() &&
            events_[state_.next_event_index].cycle < cycle) {
            throw std::logic_error(
                "runtime event cursor is behind the current cycle");
        }

        for (std::size_t index = 0; index < controllers_.size(); ++index) {
            const PiControllerDefinition& definition = controllers_[index];
            ControllerRuntimeState& controller = state_.controllers[index];
            if (cycle > controller.next_execution_cycle) {
                throw std::logic_error(
                    "runtime controller schedule is behind the current cycle");
            }
            if (cycle == controller.next_execution_cycle) {
            if (definition.kind ==
                PiControllerKind::threshold_interlock_to_inputs) {
                if (definition.measurement_terms.empty()) {
                    throw std::logic_error(
                        "runtime threshold interlock measurement is invalid");
                }
                double measurement{};
                for (const MeasurementTermDefinition& term :
                     definition.measurement_terms) {
                    const double term_measurement = read_measurement(term);
                    if (!std::isfinite(term_measurement)) {
                        throw std::runtime_error(
                            "runtime threshold interlock measurement is not "
                            "finite");
                    }
                    measurement += term.coefficient * term_measurement;
                }
                if (!std::isfinite(measurement)) {
                    throw std::runtime_error(
                        "runtime threshold interlock measurement is not finite");
                }
                bool active = controller.held_output >= 0.5;
                const bool enabled = !definition.enable_input_index ||
                    input_value(*definition.enable_input_index) >= 0.5;
                const bool requested_reset = definition.interlock_reset_input_index &&
                    input_value(*definition.interlock_reset_input_index) >= 0.5;
                const bool trip_condition = definition.interlock_trip_below
                    ? measurement <= definition.interlock_trip_setpoint
                    : measurement >= definition.interlock_trip_setpoint;
                const bool reset_condition = definition.interlock_trip_below
                    ? measurement >= definition.interlock_reset_setpoint
                    : measurement <= definition.interlock_reset_setpoint;
                // Disarming suppresses actions but preserves the latch. Explicit
                // reset is allowed only when disarmed or on the safe side of
                // hysteresis; a held reset cannot bypass an enabled fault.
                if (requested_reset && (!enabled || reset_condition)) {
                    active = false;
                    controller.integral = 0.0;
                } else if (!enabled) {
                    controller.integral = 0.0;
                } else if (!active) {
                    controller.integral = trip_condition
                        ? std::min(
                              definition.interlock_pickup_delay_s,
                              controller.integral + definition.period_s)
                        : 0.0;
                    if (trip_condition &&
                        controller.integral >=
                            definition.interlock_pickup_delay_s) {
                        active = true;
                        controller.integral = 0.0;
                    }
                } else if (!definition.interlock_latching) {
                    controller.integral = reset_condition
                        ? std::min(
                              definition.interlock_reset_delay_s,
                              controller.integral + definition.period_s)
                        : 0.0;
                    if (reset_condition &&
                        controller.integral >=
                            definition.interlock_reset_delay_s) {
                        active = false;
                        controller.integral = 0.0;
                    }
                } else {
                    controller.integral = 0.0;
                }
                controller.held_output = active ? 1.0 : 0.0;
                for (const InterlockActionDefinition& action :
                     definition.interlock_actions) {
                    InputLatchRuntimeState& latch =
                        state_.input_latches[action.input_index];
                    latch.value = active && enabled
                        ? action.active_value
                        : action.normal_value;
                    latch.pending = false;
                    latch.pending_value = 0.0;
                    latch.pending_sequence = 0U;
                }
                controller.next_execution_cycle += definition.period_cycles;
                ++controller.execution_count;
                continue;
            }
            double error{};
            ControllerObservation observation{};
            const auto observe = [&](ControlSignal field, double value) {
                observation[static_cast<std::size_t>(field)] = value;
            };
            if (definition.kind == PiControllerKind::boundary_flow_from_input) {
                error = state_.input_latches[definition.input_index].value;
            } else {
                double measurement = 0.0;
                if (definition.kind ==
                    PiControllerKind::device_input_from_multiple_measurements) {
                    for (const MeasurementTermDefinition& term :
                         definition.measurement_terms) {
                        const double term_measurement = read_measurement(term);
                        if (!std::isfinite(term_measurement)) {
                            throw std::runtime_error(
                                "runtime controller measurement is not finite");
                        }
                        measurement += term.coefficient * term_measurement;
                    }
                } else if (
                    definition.kind ==
                    PiControllerKind::
                        boundary_liquid_enthalpy_offset_from_pipe_segment_measurement) {
                    measurement = measurement_bus_.node_value(
                        definition.measurement_node_index,
                        definition.measurement_node_quantity);
                } else {
                    measurement = committed.device_values.at(
                        definition.measurement_device_value);
                }
                if (!std::isfinite(measurement)) {
                    throw std::runtime_error(
                        "runtime controller measurement is not finite");
                }
                observe(ControlSignal::raw_measurement, measurement);
                if (definition.measurement_filter_time_constant_s > 0.0) {
                    if (!controller.measurement_filter_initialized ||
                        !std::isfinite(controller.filtered_measurement)) {
                        throw std::logic_error(
                            "runtime controller measurement filter state is invalid");
                    }
                    const double filter_fraction = -std::expm1(
                        -definition.period_s /
                        definition.measurement_filter_time_constant_s);
                    controller.filtered_measurement +=
                        filter_fraction *
                        (measurement - controller.filtered_measurement);
                    measurement = controller.filtered_measurement;
                }

                double setpoint = definition.setpoint;
                if (!definition.setpoint_program.empty()) {
                    const auto upper = std::ranges::upper_bound(
                        definition.setpoint_program,
                        cycle,
                        {},
                        &ControllerSetpointPoint::cycle);
                    if (upper == definition.setpoint_program.begin()) {
                        setpoint = upper->value;
                    } else if (upper == definition.setpoint_program.end()) {
                        setpoint = definition.setpoint_program.back().value;
                    } else {
                        const ControllerSetpointPoint& right = *upper;
                        const ControllerSetpointPoint& left = *(upper - 1);
                        const double fraction =
                            static_cast<double>(cycle - left.cycle) /
                            static_cast<double>(right.cycle - left.cycle);
                        setpoint = left.value +
                            fraction * (right.value - left.value);
                    }
                }
                if (definition.setpoint_input_index.has_value()) {
                    setpoint = state_.input_latches[
                        *definition.setpoint_input_index].value;
                }
                observe(ControlSignal::effective_setpoint, setpoint);
                observe(ControlSignal::measurement, measurement);
                // 0=fixed, 1=time program, 2=runtime input latch. External
                // ownership is supplied by the signal-module binding catalog.
                observe(ControlSignal::setpoint_owner, definition.setpoint_input_index ? 2.0 :
                    definition.setpoint_program.empty() ? 0.0 : 1.0);
                error = setpoint - measurement;
            }
            bool amplitude_limited_any{}, rate_limited_any{}, integral_limited_any{};
            const auto limited_output = [&](const double requested_output) {
                const double amplitude_limited = std::clamp(
                    requested_output,
                    definition.output_minimum,
                    definition.output_maximum);
                const double minimum_rate_limited =
                    std::isfinite(definition.maximum_output_fall_per_s)
                    ? controller.held_output -
                        definition.maximum_output_fall_per_s *
                            definition.period_s
                    : definition.output_minimum;
                const double maximum_rate_limited =
                    std::isfinite(definition.maximum_output_rise_per_s)
                    ? controller.held_output +
                        definition.maximum_output_rise_per_s *
                            definition.period_s
                    : definition.output_maximum;
                const double result = std::clamp(
                    amplitude_limited,
                    std::max(definition.output_minimum, minimum_rate_limited),
                    std::min(definition.output_maximum, maximum_rate_limited));
                amplitude_limited_any |= amplitude_limited != requested_output;
                rate_limited_any |= result != amplitude_limited;
                return result;
            };
            const auto limited_integral = [&](double requested) {
                const double result = std::clamp(requested, definition.integral_minimum, definition.integral_maximum);
                integral_limited_any |= result != requested;
                return result;
            };
            const bool automatic_mode =
                !definition.automatic_mode_input_index.has_value() ||
                state_.input_latches[
                    *definition.automatic_mode_input_index].value >= 0.5;
            const bool enabled =
                !definition.enable_input_index.has_value() ||
                state_.input_latches[
                    *definition.enable_input_index].value >= 0.5;
            double next_integral{};
            double next_output{};
            double requested_output{};
            if (!enabled) {
                // A stopped or isolated device overrides both automatic and
                // manual control. Track the forced output in the integral so
                // returning the permissive is bumpless; the downstream
                // actuator still supplies the physical closing/reopening
                // dynamics.
                next_output = definition.disabled_output;
                next_integral = limited_integral(
                    next_output - definition.bias -
                        definition.proportional_gain * error);
                requested_output = next_output; // permissive bypasses PI/rate limits
            } else if (!automatic_mode) {
                const double manual_output =
                    state_.input_latches[
                        *definition.manual_output_input_index].value;
                requested_output = manual_output;
                next_output = limited_output(manual_output);
                next_integral = limited_integral(
                    next_output - definition.bias -
                        definition.proportional_gain * error);
            } else {
                next_integral = limited_integral(
                    controller.integral +
                        definition.integral_gain_per_s * error *
                            definition.period_s);
                double unlimited =
                    definition.bias + definition.proportional_gain * error +
                    next_integral;
                next_output = limited_output(unlimited);
                if (definition.anti_windup_gain_per_s > 0.0) {
                    next_integral = limited_integral(
                        next_integral +
                            definition.anti_windup_gain_per_s *
                                (next_output - unlimited) *
                                definition.period_s);
                    unlimited =
                        definition.bias + definition.proportional_gain * error +
                        next_integral;
                    next_output = limited_output(unlimited);
                }
                requested_output = unlimited;
            }
                observe(ControlSignal::error, error);
                observe(ControlSignal::proportional_term, definition.proportional_gain * error);
                observe(ControlSignal::integral_term, next_integral);
                observe(ControlSignal::unlimited_output, requested_output);
                observe(ControlSignal::applied_output, next_output);
                observe(ControlSignal::automatic_mode, automatic_mode ? 1.0 : 0.0);
                observe(ControlSignal::enabled, enabled ? 1.0 : 0.0);
                observe(ControlSignal::output_saturated, amplitude_limited_any ? 1.0 : 0.0);
                observe(ControlSignal::integral_limited, integral_limited_any ? 1.0 : 0.0);
                observe(ControlSignal::rate_limited, rate_limited_any ? 1.0 : 0.0);
                observe(ControlSignal::last_execution_time_s, static_cast<double>(cycle) * sample_period_s_);
                observe(ControlSignal::execution_sequence, static_cast<double>(controller.execution_count + 1));
                observe(ControlSignal::runtime_valid, 1.0);
                // 0=internal PI, 1=manual latch, 2=disabled permissive.
                observe(ControlSignal::output_owner, !enabled ? 2.0 : automatic_mode ? 0.0 : 1.0);
                controller.observation = observation;
                controller.integral = next_integral;
                controller.held_output = next_output;
                controller.next_execution_cycle += definition.period_cycles;
                ++controller.execution_count;
            }
        }
    }
    apply_latched_outputs(
        network,
        static_cast<double>(end_cycle) * sample_period_s_,
        stepper);
}

std::optional<std::uint64_t>
CompiledRuntimeProgram::next_scheduled_event_cycle() const noexcept {
    if (state_.next_event_index >= events_.size()) {
        return std::nullopt;
    }
    return events_[state_.next_event_index].cycle;
}

void CompiledRuntimeProgram::prepare_cycle(
    const model::CompiledNetwork& network,
    const std::uint64_t cycle,
    const core::ModelState& committed,
    solver::FiveEquationNetworkStepper& stepper) {
    prepare_interval(network, cycle, cycle + 1U, committed, stepper);
}

void CompiledRuntimeProgram::prepare_interval(
    const model::CompiledNetwork& network,
    const std::uint64_t begin_cycle,
    const std::uint64_t end_cycle,
    solver::FiveEquationNetworkStepper& stepper) {
    if (std::ranges::any_of(
            controllers_,
            [](const PiControllerDefinition& definition) {
                return definition.kind ==
                       PiControllerKind::device_input_from_device_value ||
                    definition.kind ==
                       PiControllerKind::
                           device_input_from_multiple_measurements ||
                    definition.kind ==
                       PiControllerKind::threshold_interlock_to_inputs ||
                    definition.kind ==
                       PiControllerKind::
                           boundary_liquid_enthalpy_offset_from_device_value ||
                    definition.kind ==
                       PiControllerKind::
                           boundary_liquid_enthalpy_offset_from_pipe_segment_measurement;
            })) {
        throw std::logic_error(
            "physical-state feedback controller requires committed state");
    }
    prepare_interval(
        network, begin_cycle, end_cycle, network.initial_state, stepper);
}

void CompiledRuntimeProgram::prepare_cycle(
    const model::CompiledNetwork& network,
    const std::uint64_t cycle,
    solver::FiveEquationNetworkStepper& stepper) {
    prepare_interval(network, cycle, cycle + 1U, stepper);
}

void CompiledRuntimeProgram::apply_initial_conditions(
    const model::CompiledNetwork& network,
    solver::FiveEquationNetworkStepper& stepper) const {
    apply_latched_outputs(network, 0.0, stepper);
    stepper.refresh_initial_observations();
}

void CompiledRuntimeProgram::declare_initial_boundaries(
    const model::CompiledNetwork& network,
    solver::FiveEquationNetworkStepper& stepper) const {
    boundary_program_.apply(network, 0.0, stepper);
}

void CompiledRuntimeProgram::apply_latched_outputs(
    const model::CompiledNetwork& network,
    const double boundary_time_s,
    solver::FiveEquationNetworkStepper& stepper) const {
    // A continuous session holds the last programmed physical boundary once
    // its finite schedule ends; controls and operator inputs keep advancing.
    boundary_program_.apply(network,
        continuous_execution_ ? std::min(boundary_time_s, duration_s_) : boundary_time_s,
        stepper);
    for (const OperatorBoundaryDefinition& definition :
         operator_boundary_controls_) {
        if (state_.input_latches[
                definition.active_input_index].value < 0.5) {
            continue;
        }
        const InputLatchRuntimeState& pressure =
            state_.input_latches[definition.pressure_input_index];
        const std::size_t thermal_input_index =
            definition.temperature_input_index.has_value()
            ? *definition.temperature_input_index
            : *definition.quality_input_index;
        const InputLatchRuntimeState& thermal =
            state_.input_latches[thermal_input_index];
        if (!definition.cache_valid ||
            definition.cached_pressure_sequence != pressure.sequence ||
            definition.cached_thermal_sequence != thermal.sequence ||
            definition.cached_pressure_value != pressure.value ||
            definition.cached_thermal_value != thermal.value) {
            Json point{{"pressure_pa", pressure.value}};
            if (definition.basis ==
                OperatorBoundaryBasis::pressure_temperature) {
                point["state_basis"] = "pressure_temperature";
                point["temperature_k"] = thermal.value;
            } else {
                point["state_basis"] =
                    "pressure_equilibrium_quality";
                point["equilibrium_vapor_mass_fraction"] =
                    thermal.value;
            }
            definition.cached_node_state =
                model::resolve_node_state_input(
                    point, "operator boundary input",
                    model::property_backend_for_node(
                        network,
                        network.boundary_ports.at(
                            definition.boundary_index).node_index),
                    model::phase_property_backend_for_node(
                        network,
                        network.boundary_ports.at(
                            definition.boundary_index).node_index));
            definition.cached_pressure_sequence = pressure.sequence;
            definition.cached_thermal_sequence = thermal.sequence;
            definition.cached_pressure_value = pressure.value;
            definition.cached_thermal_value = thermal.value;
            definition.cache_valid = true;
        }
        const model::BoundaryPort& boundary =
            network.boundary_ports.at(definition.boundary_index);
        stepper.set_node_state_boundary(
            boundary.node_index, definition.cached_node_state);
        if (definition.mass_flow_input_index.has_value()) {
            stepper.set_flow_mass_boundary(
                *boundary.flow_index,
                state_.input_latches[
                    *definition.mass_flow_input_index].value);
        }
    }
    for (const DeviceCommandDefinition& definition : device_commands_) {
        stepper.set_equation_block_input(
            definition.block_index,
            definition.block_input_index,
            state_.input_latches[definition.input_index].value);
    }
    const std::uint64_t boundary_cycle = static_cast<std::uint64_t>(
        std::llround(boundary_time_s / sample_period_s_));
    for (const DeviceInputProgramDefinition& definition :
         device_input_programs_) {
        const auto upper = std::ranges::upper_bound(
            definition.points,
            boundary_cycle,
            {},
            &DeviceInputProgramPoint::cycle);
        double value{};
        if (upper == definition.points.begin()) {
            value = upper->value;
        } else if (upper == definition.points.end()) {
            value = definition.points.back().value;
        } else {
            const DeviceInputProgramPoint& right = *upper;
            const DeviceInputProgramPoint& left = *(upper - 1);
            const double fraction =
                static_cast<double>(boundary_cycle - left.cycle) /
                static_cast<double>(right.cycle - left.cycle);
            value = left.value + fraction * (right.value - left.value);
        }
        stepper.set_equation_block_input(
            definition.block_index,
            definition.block_input_index,
            value);
    }
    for (std::size_t index = 0; index < controllers_.size(); ++index) {
        const PiControllerDefinition& definition = controllers_[index];
        if (definition.kind ==
            PiControllerKind::threshold_interlock_to_inputs) {
            continue;
        } else if (definition.kind == PiControllerKind::boundary_flow_from_input) {
            stepper.set_flow_mass_boundary(
                definition.flow_index,
                state_.controllers[index].held_output);
        } else if (
            definition.kind ==
                PiControllerKind::device_input_from_device_value ||
            definition.kind ==
                PiControllerKind::device_input_from_multiple_measurements) {
            stepper.set_equation_block_input(
                definition.output_block_index,
                definition.output_block_input_index,
                state_.controllers[index].held_output);
        } else {
            model::BoundarySetpoint target = boundary_program_.setpoint(
                network,
                definition.output_boundary_track_index,
                boundary_time_s);
            target.node_state.liquid_enthalpy_j_kg +=
                state_.controllers[index].held_output;
            stepper.set_node_state_boundary(
                target.node_index, target.node_state);
        }
    }
}

double CompiledRuntimeProgram::input_value(const std::size_t input_index) const {
    return state_.input_latches.at(input_index).value;
}

std::uint64_t CompiledRuntimeProgram::input_sequence(
    const std::size_t input_index) const {
    return state_.input_latches.at(input_index).sequence;
}

double CompiledRuntimeProgram::controller_output(
    const std::size_t controller_index) const {
    return state_.controllers.at(controller_index).held_output;
}

std::uint64_t CompiledRuntimeProgram::controller_execution_count(
    const std::size_t controller_index) const {
    return state_.controllers.at(controller_index).execution_count;
}

const ControllerObservation& CompiledRuntimeProgram::controller_observation(std::size_t index) const {
    return state_.controllers.at(index).observation;
}

std::string_view CompiledRuntimeProgram::controller_id(std::size_t index) const {
    return controllers_.at(index).id;
}

RuntimeProgramState CompiledRuntimeProgram::runtime_state() const {
    return state_;
}

void CompiledRuntimeProgram::reapply_committed_outputs(
    const model::CompiledNetwork& network,
    const std::uint64_t committed_cycle,
    solver::FiveEquationNetworkStepper& stepper) const {
    apply_latched_outputs(
        network,
        static_cast<double>(committed_cycle) * sample_period_s_,
        stepper);
}

solver::NetworkStepResult step_runtime_interval(
    const model::CompiledNetwork& network,
    const std::uint64_t begin_cycle,
    const std::uint64_t end_cycle,
    CompiledRuntimeProgram& program,
    solver::FiveEquationNetworkStepper& stepper,
    core::ModelState& committed,
    const solver::NetworkStepSettings& settings,
    RuntimeIntervalTiming* const timing) {
    if (timing != nullptr) {
        *timing = {};
    }
    if (begin_cycle != committed.committed_cycle) {
        throw std::invalid_argument(
            "runtime interval must begin at the committed physical cycle");
    }
    if (begin_cycle >= end_cycle ||
        settings.committed_cycle_increment != end_cycle - begin_cycle) {
        throw std::invalid_argument(
            "runtime interval length must match the committed cycle increment");
    }

    const auto checkpoint_started = timing == nullptr
        ? std::chrono::steady_clock::time_point{}
        : std::chrono::steady_clock::now();
    const RuntimeProgramState program_checkpoint = program.runtime_state();
    const solver::NetworkStepperRuntimeState stepper_checkpoint =
        stepper.runtime_state();
    if (timing != nullptr) {
        timing->checkpoint = std::chrono::steady_clock::now() -
            checkpoint_started;
    }
    const auto restore_committed_boundary = [&]() {
        const auto rollback_started = timing == nullptr
            ? std::chrono::steady_clock::time_point{}
            : std::chrono::steady_clock::now();
        program.restore_runtime_state(program_checkpoint, committed.committed_cycle);
        stepper.restore_runtime_state(stepper_checkpoint);
        program.apply_latched_outputs(
            network,
            static_cast<double>(committed.committed_cycle) *
                program.sample_period_s(),
            stepper);
        if (timing != nullptr) {
            timing->rollback += std::chrono::steady_clock::now() -
                rollback_started;
        }
    };

    try {
        const auto control_prepare_started = timing == nullptr
            ? std::chrono::steady_clock::time_point{}
            : std::chrono::steady_clock::now();
        try {
            program.prepare_interval(
                network, begin_cycle, end_cycle, committed, stepper);
        } catch (...) {
            if (timing != nullptr) {
                timing->control_prepare = std::chrono::steady_clock::now() -
                    control_prepare_started;
            }
            throw;
        }
        if (timing != nullptr) {
            timing->control_prepare = std::chrono::steady_clock::now() -
                control_prepare_started;
        }
        const auto solver_started = timing == nullptr
            ? std::chrono::steady_clock::time_point{}
            : std::chrono::steady_clock::now();
        solver::NetworkStepResult result;
        try {
            result = stepper.step(committed, settings);
        } catch (...) {
            if (timing != nullptr) {
                timing->solver_step = std::chrono::steady_clock::now() -
                    solver_started;
            }
            throw;
        }
        if (timing != nullptr) {
            timing->solver_step = std::chrono::steady_clock::now() -
                solver_started;
        }
        if (result.report.status != StepStatus::committed) {
            restore_committed_boundary();
        }
        return result;
    } catch (...) {
        restore_committed_boundary();
        throw;
    }
}

solver::NetworkStepResult step_runtime_cycle(
    const model::CompiledNetwork& network,
    const std::uint64_t cycle,
    CompiledRuntimeProgram& program,
    solver::FiveEquationNetworkStepper& stepper,
    core::ModelState& committed,
    const solver::NetworkStepSettings& settings) {
    return step_runtime_interval(
        network,
        cycle,
        cycle + 1U,
        program,
        stepper,
        committed,
        settings,
        nullptr);
}

void CompiledRuntimeProgram::restore_runtime_state(
    const RuntimeProgramState& state,
    const std::uint64_t committed_cycle) {
    if (state.input_latches.size() != inputs_.size() ||
        state.controllers.size() != controllers_.size() ||
        state.next_event_index > events_.size()) {
        throw std::invalid_argument("runtime program snapshot shape does not match program");
    }
    if (state.next_event_index > 0U &&
        events_[state.next_event_index - 1U].cycle >= committed_cycle) {
        throw std::invalid_argument("runtime event cursor is ahead of committed time");
    }
    if (state.next_event_index < events_.size() &&
        events_[state.next_event_index].cycle < committed_cycle) {
        throw std::invalid_argument("runtime event cursor is behind committed time");
    }
    for (std::size_t index = 0; index < inputs_.size(); ++index) {
        const InputDefinition& definition = inputs_[index];
        const InputLatchRuntimeState& latch = state.input_latches[index];
        if (!std::isfinite(latch.value) || latch.value < definition.minimum ||
            latch.value > definition.maximum ||
            (latch.pending &&
             (!std::isfinite(latch.pending_value) ||
              latch.pending_value < definition.minimum ||
              latch.pending_value > definition.maximum ||
              latch.pending_sequence <= latch.sequence)) ||
            (!latch.pending &&
             (latch.pending_value != 0.0 || latch.pending_sequence != 0U))) {
            throw std::invalid_argument("runtime input snapshot is not canonical");
        }
    }
    for (std::size_t index = 0; index < controllers_.size(); ++index) {
        const PiControllerDefinition& definition = controllers_[index];
        const ControllerRuntimeState& controller = state.controllers[index];
        if (!std::isfinite(controller.integral) ||
            !std::isfinite(controller.held_output) ||
            !std::ranges::all_of(controller.observation, [](double value) { return std::isfinite(value); }) ||
            controller.integral < definition.integral_minimum ||
            controller.integral > definition.integral_maximum ||
            controller.held_output < definition.output_minimum ||
            controller.held_output > definition.output_maximum ||
            (definition.measurement_filter_time_constant_s > 0.0 &&
             (!controller.measurement_filter_initialized ||
              !std::isfinite(controller.filtered_measurement))) ||
            (definition.measurement_filter_time_constant_s == 0.0 &&
             (controller.measurement_filter_initialized ||
              controller.filtered_measurement != 0.0)) ||
            controller.next_execution_cycle < committed_cycle ||
            controller.next_execution_cycle < definition.phase_cycles ||
            (controller.next_execution_cycle - definition.phase_cycles) %
                    definition.period_cycles !=
                0U) {
            throw std::invalid_argument("runtime controller snapshot is invalid");
        }
        const std::uint64_t expected_executions =
            (controller.next_execution_cycle - definition.phase_cycles) /
            definition.period_cycles;
        if (controller.execution_count != expected_executions) {
            throw std::invalid_argument("runtime controller execution count is invalid");
        }
    }
    state_ = state;
    for (OperatorBoundaryDefinition& definition :
         operator_boundary_controls_) {
        definition.cache_valid = false;
    }
}

}  // namespace pts::runtime
