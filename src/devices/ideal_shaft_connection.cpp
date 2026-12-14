#include "pts/devices/ideal_shaft_connection.hpp"

#include <cmath>
#include <optional>
#include <stdexcept>
#include <utility>

namespace pts::devices {
namespace {

void validate_parameters(const IdealShaftConnectionParameters& parameters) {
    if (parameters.from_device_id.empty() || parameters.from_port_id.empty() ||
        parameters.to_device_id.empty() || parameters.to_port_id.empty() ||
        parameters.from_speed_device_value == parameters.to_speed_device_value ||
        parameters.from_torque_equation == parameters.to_torque_equation ||
        !std::isfinite(parameters.maximum_torque_nm) ||
        parameters.maximum_torque_nm <= 0.0 ||
        !std::isfinite(parameters.nominal_speed_rad_s) ||
        parameters.nominal_speed_rad_s <= 0.0) {
        throw std::invalid_argument(
            "ideal shaft-connection parameters are outside their domain");
    }
}

class CompiledIdealShaftConnectionBlock final
    : public solver::CompiledEquationBlock {
public:
    CompiledIdealShaftConnectionBlock(
        IdealShaftConnectionParameters parameters,
        solver::EquationBlockDescriptor descriptor,
        const solver::EquationBlockLocation location,
        const solver::CscPattern& pattern)
        : parameters_(std::move(parameters)),
          descriptor_(std::move(descriptor)),
          location_(location),
          constraint_from_speed_slot_(required_slot(
              pattern,
              location_.global_equation_begin,
              pattern.layout().device_dof(parameters_.from_speed_device_value))),
          constraint_to_speed_slot_(required_slot(
              pattern,
              location_.global_equation_begin,
              pattern.layout().device_dof(parameters_.to_speed_device_value))),
          from_torque_slot_(required_slot(
              pattern,
              pattern.layout().device_row(parameters_.from_torque_equation),
              location_.global_variable_begin)),
          to_torque_slot_(required_slot(
              pattern,
              pattern.layout().device_row(parameters_.to_torque_equation),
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
        if (initial.device_values.size() <= location_.device_value_begin ||
            !inputs.empty()) {
            throw std::invalid_argument(
                "ideal shaft-connection initial shape is invalid");
        }
    }

    [[nodiscard]] bool input_is_valid(
        const std::size_t,
        const double) const noexcept override {
        return false;
    }

    void update_scales(
        const core::ModelState& previous,
        const double step_s,
        const std::span<double> row_scales,
        const std::span<double> column_scales) const override {
        if (previous.device_values.size() <= location_.device_value_begin ||
            !std::isfinite(step_s) || step_s <= 0.0 ||
            row_scales.size() <= location_.global_equation_begin ||
            column_scales.size() <= location_.global_variable_begin) {
            throw std::invalid_argument(
                "ideal shaft-connection scale context is invalid");
        }
        row_scales[location_.global_equation_begin] =
            parameters_.nominal_speed_rad_s;
        column_scales[location_.global_variable_begin] =
            parameters_.maximum_torque_nm;
    }

    void accumulate_flow_local_loss(
        const core::ModelState&,
        const std::span<double>) const override {}

    void assemble(
        const solver::EquationBlockAssemblyContext& context,
        solver::SparseSystem& system) const override {
        if (context.candidate.device_values.size() <= location_.device_value_begin ||
            context.candidate.device_values.size() <=
                parameters_.from_speed_device_value ||
            context.candidate.device_values.size() <=
                parameters_.to_speed_device_value ||
            !context.inputs.empty()) {
            throw std::invalid_argument(
                "ideal shaft-connection assembly shape is invalid");
        }
        const IdealShaftConnectionEvaluation evaluation =
            evaluate_ideal_shaft_connection(
                context.candidate.device_values[
                    parameters_.from_speed_device_value],
                context.candidate.device_values[
                    parameters_.to_speed_device_value],
                context.candidate.device_values[location_.device_value_begin]);
        system.add_residual(
            location_.global_equation_begin,
            evaluation.speed_constraint_rad_s);
        system.add_residual(
            system.pattern().layout().device_row(
                parameters_.from_torque_equation),
            evaluation.from_residual_torque_nm);
        system.add_residual(
            system.pattern().layout().device_row(
                parameters_.to_torque_equation),
            evaluation.to_residual_torque_nm);
        system.add_jacobian(constraint_from_speed_slot_, 1.0);
        system.add_jacobian(constraint_to_speed_slot_, -1.0);
        system.add_jacobian(from_torque_slot_, 1.0);
        system.add_jacobian(to_torque_slot_, -1.0);
    }

    [[nodiscard]] bool state_is_valid(
        const core::ModelState& candidate) const noexcept override {
        if (candidate.device_values.size() <= location_.device_value_begin) {
            return false;
        }
        const double torque =
            candidate.device_values[location_.device_value_begin];
        return std::isfinite(torque) &&
            std::abs(torque) <= parameters_.maximum_torque_nm;
    }

private:
    static std::size_t required_slot(
        const solver::CscPattern& pattern,
        const std::size_t row,
        const std::size_t column) {
        const std::optional<std::size_t> slot = pattern.find_slot(row, column);
        if (!slot.has_value()) {
            throw std::logic_error(
                "ideal shaft-connection sparse entry was not declared");
        }
        return *slot;
    }

    IdealShaftConnectionParameters parameters_;
    solver::EquationBlockDescriptor descriptor_;
    solver::EquationBlockLocation location_;
    std::size_t constraint_from_speed_slot_{};
    std::size_t constraint_to_speed_slot_{};
    std::size_t from_torque_slot_{};
    std::size_t to_torque_slot_{};
};

}  // namespace

IdealShaftConnectionEvaluation evaluate_ideal_shaft_connection(
    const double from_speed_rad_s,
    const double to_speed_rad_s,
    const double transmitted_torque_nm) {
    if (!std::isfinite(from_speed_rad_s) || !std::isfinite(to_speed_rad_s) ||
        !std::isfinite(transmitted_torque_nm)) {
        throw std::invalid_argument(
            "ideal shaft-connection state is outside its domain");
    }
    return {
        .speed_constraint_rad_s = from_speed_rad_s - to_speed_rad_s,
        .from_residual_torque_nm = transmitted_torque_nm,
        .to_residual_torque_nm = -transmitted_torque_nm,
        .transmitted_power_w = transmitted_torque_nm *
            0.5 * (from_speed_rad_s + to_speed_rad_s),
    };
}

IdealShaftConnectionEquationBlockDefinition::
    IdealShaftConnectionEquationBlockDefinition(
        IdealShaftConnectionParameters parameters)
    : parameters_(std::move(parameters)),
      descriptor_{
          .type_id = "ideal_shaft_connection_v1",
          .variables = {{
              .id = "transmitted_torque_nm",
              .kind = solver::EquationVariableKind::algebraic,
              .nominal_scale = parameters_.maximum_torque_nm,
              .minimum = -parameters_.maximum_torque_nm,
              .maximum = parameters_.maximum_torque_nm,
              .snapshot_required = true,
              .unit = "N*m",
          }},
          .equation_count = 1U,
      } {
    validate_parameters(parameters_);
}

const solver::EquationBlockDescriptor&
IdealShaftConnectionEquationBlockDefinition::descriptor() const noexcept {
    return descriptor_;
}

void IdealShaftConnectionEquationBlockDefinition::append_sparsity(
    const solver::EquationBlockLocation location,
    const solver::DofLayout& layout,
    std::vector<solver::SparseEntry>& entries) const {
    if (parameters_.from_speed_device_value >= location.device_value_begin ||
        parameters_.to_speed_device_value >= location.device_value_begin ||
        parameters_.from_torque_equation >= location.device_value_begin ||
        parameters_.to_torque_equation >= location.device_value_begin ||
        location.global_variable_begin >= layout.size() ||
        location.global_equation_begin >= layout.size()) {
        throw std::out_of_range(
            "ideal shaft connection must reference earlier device blocks");
    }
    entries.push_back({
        .row = location.global_equation_begin,
        .column = layout.device_dof(parameters_.from_speed_device_value),
    });
    entries.push_back({
        .row = location.global_equation_begin,
        .column = layout.device_dof(parameters_.to_speed_device_value),
    });
    entries.push_back({
        .row = layout.device_row(parameters_.from_torque_equation),
        .column = location.global_variable_begin,
    });
    entries.push_back({
        .row = layout.device_row(parameters_.to_torque_equation),
        .column = location.global_variable_begin,
    });
}

std::unique_ptr<solver::CompiledEquationBlock>
IdealShaftConnectionEquationBlockDefinition::compile(
    const solver::EquationBlockLocation location,
    const solver::CscPattern& pattern) const {
    return std::make_unique<CompiledIdealShaftConnectionBlock>(
        parameters_, descriptor_, location, pattern);
}

std::shared_ptr<const solver::EquationBlockDefinition>
make_ideal_shaft_connection_equation_block(
    IdealShaftConnectionParameters parameters) {
    return std::make_shared<IdealShaftConnectionEquationBlockDefinition>(
        std::move(parameters));
}

}  // namespace pts::devices
