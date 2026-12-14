#include "pts/devices/actuated_valve.hpp"

#include <algorithm>
#include <cmath>
#include <stdexcept>
#include <utility>

namespace pts::devices {
namespace {

physics::RegulatingValveParameters valve_parameters(
    const ActuatedValveParameters& parameters) {
    return {
        .characteristic = parameters.characteristic,
        .full_open_loss_coefficient = parameters.full_open_loss_coefficient,
        .leakage_relative_flow_coefficient =
            parameters.leakage_relative_flow_coefficient,
        .rangeability = parameters.rangeability,
        .table = parameters.table,
    };
}

void validate_parameters(const ActuatedValveParameters& parameters) {
    if (!std::isfinite(parameters.actuator_time_constant_s) ||
        parameters.actuator_time_constant_s <= 0.0 ||
        !std::isfinite(parameters.maximum_opening_rate_per_s) ||
        parameters.maximum_opening_rate_per_s <= 0.0 ||
        !std::isfinite(parameters.minimum_opening) ||
        !std::isfinite(parameters.maximum_opening) ||
        parameters.minimum_opening < 0.0 || parameters.maximum_opening > 1.0 ||
        parameters.minimum_opening >= parameters.maximum_opening) {
        throw std::invalid_argument(
            "actuated-valve actuator parameters are outside their domain");
    }
    // Exercise the static characteristic validation at both declared travel limits.
    static_cast<void>(physics::evaluate_regulating_valve(
        valve_parameters(parameters), parameters.minimum_opening));
    static_cast<void>(physics::evaluate_regulating_valve(
        valve_parameters(parameters), parameters.maximum_opening));
}

class CompiledActuatedValveBlock final : public solver::CompiledEquationBlock {
public:
    CompiledActuatedValveBlock(
        ActuatedValveParameters parameters,
        solver::EquationBlockDescriptor descriptor,
        const solver::EquationBlockLocation location,
        const solver::CscPattern& pattern)
        : parameters_(std::move(parameters)),
          descriptor_(std::move(descriptor)),
          location_(location),
          own_slot_(required_slot(
              pattern, location_.global_equation_begin,
              location_.global_variable_begin)),
          momentum_opening_slot_(required_slot(
              pattern, pattern.layout().momentum_row(parameters_.flow_index),
              location_.global_variable_begin)) {}

    [[nodiscard]] const solver::EquationBlockDescriptor& descriptor()
        const noexcept override {
        return descriptor_;
    }

    [[nodiscard]] solver::EquationBlockLocation location() const noexcept override {
        return location_;
    }

    void initialize_inputs(
        const core::ModelState& initial,
        const std::span<double> inputs) const override {
        require_shapes(initial, inputs);
        inputs[0] = initial.device_values[location_.device_value_begin];
    }

    [[nodiscard]] bool input_is_valid(
        const std::size_t input,
        const double value) const noexcept override {
        return input == 0U && std::isfinite(value) &&
            value >= parameters_.minimum_opening &&
            value <= parameters_.maximum_opening;
    }

    void update_scales(
        const core::ModelState& previous,
        const double step_s,
        const std::span<double> row_scales,
        const std::span<double> column_scales) const override {
        if (previous.device_values.size() <= location_.device_value_begin ||
            row_scales.size() <= location_.global_equation_begin ||
            column_scales.size() <= location_.global_variable_begin ||
            !std::isfinite(step_s) || step_s <= 0.0) {
            throw std::invalid_argument("actuated-valve scale context is invalid");
        }
        column_scales[location_.global_variable_begin] =
            descriptor_.variables[0].nominal_scale;
        row_scales[location_.global_equation_begin] = std::max({
            1.0 / step_s,
            1.0 / parameters_.actuator_time_constant_s,
            parameters_.maximum_opening_rate_per_s,
            1.0,
        });
    }

    void predict_step_candidate(
        const core::ModelState& previous,
        core::ModelState& candidate,
        const double step_s,
        const std::span<const double> inputs) const override {
        require_shapes(previous, inputs);
        if (candidate.device_values.size() <= location_.device_value_begin) {
            throw std::invalid_argument(
                "actuated-valve candidate shape does not match compiled block");
        }
        candidate.device_values[location_.device_value_begin] =
            solve_actuated_valve_opening(
                parameters_,
                previous.device_values[location_.device_value_begin],
                inputs[0],
                step_s);
    }

    void accumulate_flow_local_loss(
        const core::ModelState& candidate,
        const std::span<double> local_loss_coefficients) const override {
        if (candidate.device_values.size() <= location_.device_value_begin ||
            local_loss_coefficients.size() <= parameters_.flow_index) {
            throw std::invalid_argument(
                "actuated-valve loss context does not match compiled network");
        }
        const physics::RegulatingValveEvaluation evaluation =
            physics::evaluate_regulating_valve(
                valve_parameters(parameters_),
                candidate.device_values[location_.device_value_begin]);
        local_loss_coefficients[parameters_.flow_index] +=
            evaluation.local_loss_coefficient;
    }

    void assemble(
        const solver::EquationBlockAssemblyContext& context,
        solver::SparseSystem& system) const override {
        require_shapes(context.previous, context.inputs);
        if (context.candidate.device_values.size() <= location_.device_value_begin ||
            context.flow_evaluations.size() <= parameters_.flow_index) {
            throw std::invalid_argument(
                "actuated-valve assembly context does not match compiled network");
        }
        const ActuatedValveEvaluation evaluation = evaluate_actuated_valve(
            parameters_,
            context.previous.device_values[location_.device_value_begin],
            context.candidate.device_values[location_.device_value_begin],
            context.inputs[0],
            context.step_s);
        system.add_residual(
            location_.global_equation_begin, evaluation.residual_per_s);
        system.add_jacobian(
            own_slot_, evaluation.d_residual_d_opening_per_s);
        system.add_jacobian(
            momentum_opening_slot_,
            context.flow_evaluations[parameters_.flow_index]
                    .d_pressure_loss_d_local_loss_coefficient *
                evaluation.valve.d_local_loss_coefficient_d_opening);
    }

    [[nodiscard]] bool state_is_valid(
        const core::ModelState& candidate) const noexcept override {
        if (candidate.device_values.size() <= location_.device_value_begin) {
            return false;
        }
        const double opening = candidate.device_values[location_.device_value_begin];
        return std::isfinite(opening) && opening >= parameters_.minimum_opening &&
            opening <= parameters_.maximum_opening;
    }

private:
    static std::size_t required_slot(
        const solver::CscPattern& pattern,
        const std::size_t row,
        const std::size_t column) {
        const std::optional<std::size_t> slot = pattern.find_slot(row, column);
        if (!slot.has_value()) {
            throw std::logic_error(
                "actuated-valve sparse entry was not declared before compilation");
        }
        return *slot;
    }

    void require_shapes(
        const core::ModelState& state,
        const std::span<const double> inputs) const {
        if (state.device_values.size() <= location_.device_value_begin ||
            inputs.size() != descriptor_.inputs.size()) {
            throw std::invalid_argument(
                "actuated-valve state or input shape does not match compiled block");
        }
    }

    ActuatedValveParameters parameters_;
    solver::EquationBlockDescriptor descriptor_;
    solver::EquationBlockLocation location_;
    std::size_t own_slot_{};
    std::size_t momentum_opening_slot_{};
};

}  // namespace

double solve_actuated_valve_opening(
    const ActuatedValveParameters& parameters,
    const double previous_opening,
    const double command,
    const double step_s) {
    validate_parameters(parameters);
    if (!std::isfinite(previous_opening) || !std::isfinite(command) ||
        !std::isfinite(step_s) || step_s <= 0.0 ||
        previous_opening < parameters.minimum_opening ||
        previous_opening > parameters.maximum_opening ||
        command < parameters.minimum_opening ||
        command > parameters.maximum_opening) {
        throw std::invalid_argument(
            "actuated-valve state, command, or step is outside its domain");
    }

    const double unrestricted_rate =
        (command - previous_opening) /
        (parameters.actuator_time_constant_s + step_s);
    const double opening_rate = std::clamp(
        unrestricted_rate,
        -parameters.maximum_opening_rate_per_s,
        parameters.maximum_opening_rate_per_s);
    return std::clamp(
        previous_opening + step_s * opening_rate,
        parameters.minimum_opening,
        parameters.maximum_opening);
}

ActuatedValveEvaluation evaluate_actuated_valve(
    const ActuatedValveParameters& parameters,
    const double previous_opening,
    const double candidate_opening,
    const double command,
    const double step_s) {
    validate_parameters(parameters);
    if (!std::isfinite(previous_opening) || !std::isfinite(candidate_opening) ||
        !std::isfinite(command) || !std::isfinite(step_s) || step_s <= 0.0 ||
        previous_opening < parameters.minimum_opening ||
        previous_opening > parameters.maximum_opening ||
        candidate_opening < parameters.minimum_opening ||
        candidate_opening > parameters.maximum_opening ||
        command < parameters.minimum_opening || command > parameters.maximum_opening) {
        throw std::invalid_argument(
            "actuated-valve state, command, or step is outside its domain");
    }

    const double unrestricted_rate =
        (command - candidate_opening) / parameters.actuator_time_constant_s;
    const double opening_rate = std::clamp(
        unrestricted_rate,
        -parameters.maximum_opening_rate_per_s,
        parameters.maximum_opening_rate_per_s);
    const bool rate_limited = opening_rate != unrestricted_rate;
    const double d_rate_d_opening =
        rate_limited ? 0.0 : -1.0 / parameters.actuator_time_constant_s;
    return {
        .opening_rate_per_s = opening_rate,
        .residual_per_s =
            (candidate_opening - previous_opening) / step_s - opening_rate,
        .d_residual_d_opening_per_s = 1.0 / step_s - d_rate_d_opening,
        .valve = physics::evaluate_regulating_valve(
            valve_parameters(parameters), candidate_opening),
        .rate_limited = rate_limited,
    };
}

ActuatedValveEquationBlockDefinition::ActuatedValveEquationBlockDefinition(
    ActuatedValveParameters parameters)
    : parameters_(std::move(parameters)),
      descriptor_{
          .type_id = "actuated_regulating_valve_v1",
          .variables = {{
              .id = "opening",
              .kind = solver::EquationVariableKind::differential,
              .nominal_scale = 1.0,
              .minimum = parameters_.minimum_opening,
              .maximum = parameters_.maximum_opening,
              .snapshot_required = true,
              .unit = "1",
          }},
          .equation_count = 1U,
          .inputs = {{
              .id = "opening_command",
              .nominal_scale = 1.0,
              .minimum = parameters_.minimum_opening,
              .maximum = parameters_.maximum_opening,
              .default_value = parameters_.minimum_opening,
              .unit = "1",
          }},
      } {
    validate_parameters(parameters_);
}

const solver::EquationBlockDescriptor&
ActuatedValveEquationBlockDefinition::descriptor() const noexcept {
    return descriptor_;
}

void ActuatedValveEquationBlockDefinition::append_sparsity(
    const solver::EquationBlockLocation location,
    const solver::DofLayout& layout,
    std::vector<solver::SparseEntry>& entries) const {
    if (parameters_.flow_index >= layout.flow_count() ||
        location.global_variable_begin >= layout.size() ||
        location.global_equation_begin >= layout.size()) {
        throw std::out_of_range(
            "actuated-valve binding is outside the compiled solver layout");
    }
    entries.push_back({
        .row = location.global_equation_begin,
        .column = location.global_variable_begin,
    });
    entries.push_back({
        .row = layout.momentum_row(parameters_.flow_index),
        .column = location.global_variable_begin,
    });
}

std::unique_ptr<solver::CompiledEquationBlock>
ActuatedValveEquationBlockDefinition::compile(
    const solver::EquationBlockLocation location,
    const solver::CscPattern& pattern) const {
    if (parameters_.flow_index >= pattern.layout().flow_count()) {
        throw std::out_of_range(
            "actuated-valve flow binding is outside the compiled solver layout");
    }
    return std::make_unique<CompiledActuatedValveBlock>(
        parameters_, descriptor_, location, pattern);
}

std::shared_ptr<const solver::EquationBlockDefinition>
make_actuated_valve_equation_block(ActuatedValveParameters parameters) {
    return std::make_shared<ActuatedValveEquationBlockDefinition>(
        std::move(parameters));
}

}  // namespace pts::devices
