#include "pts/devices/thermal_capacitance.hpp"

#include <algorithm>
#include <cmath>
#include <optional>
#include <stdexcept>
#include <unordered_set>
#include <utility>

namespace pts::devices {
namespace {

void validate_parameters(const ThermalCapacitanceParameters& parameters) {
    if (!std::isfinite(parameters.heat_capacity_j_k) ||
        parameters.heat_capacity_j_k <= 0.0 ||
        !std::isfinite(parameters.minimum_temperature_k) ||
        !std::isfinite(parameters.maximum_temperature_k) ||
        !std::isfinite(parameters.nominal_temperature_k) ||
        parameters.minimum_temperature_k <= 0.0 ||
        parameters.minimum_temperature_k >= parameters.maximum_temperature_k ||
        parameters.nominal_temperature_k < parameters.minimum_temperature_k ||
        parameters.nominal_temperature_k > parameters.maximum_temperature_k ||
        parameters.thermal_port_ids.empty() ||
        parameters.thermal_port_ids.size() > 32U) {
        throw std::invalid_argument(
            "thermal-capacitance parameters are outside their domain");
    }
    std::unordered_set<std::string> ids;
    for (const std::string& id : parameters.thermal_port_ids) {
        if (id.empty() || !ids.insert(id).second) {
            throw std::invalid_argument(
                "thermal-capacitance port ids are invalid");
        }
    }
}

std::vector<solver::EquationBlockPortDefinition> make_ports(
    const ThermalCapacitanceParameters& parameters) {
    std::vector<solver::EquationBlockPortDefinition> ports;
    ports.reserve(parameters.thermal_port_ids.size());
    for (const std::string& id : parameters.thermal_port_ids) {
        ports.push_back({
            .id = id,
            .kind = solver::PhysicalPortKind::thermal,
            .across_variable_indices = {0U},
            .through_equation_indices = {0U},
            .thermal_across_model =
                solver::ThermalAcrossModel::explicit_temperature,
        });
    }
    return ports;
}

class CompiledThermalCapacitanceBlock final
    : public solver::CompiledEquationBlock {
public:
    CompiledThermalCapacitanceBlock(
        ThermalCapacitanceParameters parameters,
        solver::EquationBlockDescriptor descriptor,
        const solver::EquationBlockLocation location,
        const solver::CscPattern& pattern)
        : parameters_(std::move(parameters)),
          descriptor_(std::move(descriptor)),
          location_(location) {
        const std::optional<std::size_t> slot = pattern.find_slot(
            location_.global_equation_begin, location_.global_variable_begin);
        if (!slot.has_value()) {
            throw std::logic_error(
                "thermal-capacitance sparse entry is missing");
        }
        jacobian_slot_ = *slot;
    }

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
                "thermal-capacitance initial shape is invalid");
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
        if (!std::isfinite(step_s) || step_s <= 0.0 ||
            previous.device_values.size() <= location_.device_value_begin ||
            row_scales.size() <= location_.global_equation_begin ||
            column_scales.size() <= location_.global_variable_begin) {
            throw std::invalid_argument(
                "thermal-capacitance scale context is invalid");
        }
        row_scales[location_.global_equation_begin] = std::max(
            parameters_.heat_capacity_j_k * parameters_.nominal_temperature_k /
                step_s,
            1.0);
        column_scales[location_.global_variable_begin] =
            parameters_.nominal_temperature_k;
    }

    void accumulate_flow_local_loss(
        const core::ModelState&,
        const std::span<double>) const override {}

    void assemble(
        const solver::EquationBlockAssemblyContext& context,
        solver::SparseSystem& system) const override {
        if (!context.inputs.empty() ||
            context.previous.device_values.size() <= location_.device_value_begin ||
            context.candidate.device_values.size() <= location_.device_value_begin) {
            throw std::invalid_argument(
                "thermal-capacitance assembly context is invalid");
        }
        const ThermalCapacitanceEvaluation evaluation =
            evaluate_thermal_capacitance(
                parameters_,
                context.previous.device_values[location_.device_value_begin],
                context.candidate.device_values[location_.device_value_begin],
                context.step_s);
        system.add_residual(
            location_.global_equation_begin, evaluation.residual_w);
        system.add_jacobian(
            jacobian_slot_, evaluation.d_residual_d_temperature_w_k);
    }

    [[nodiscard]] bool state_is_valid(
        const core::ModelState& candidate) const noexcept override {
        if (candidate.device_values.size() <= location_.device_value_begin) {
            return false;
        }
        const double temperature =
            candidate.device_values[location_.device_value_begin];
        return std::isfinite(temperature) &&
            temperature >= parameters_.minimum_temperature_k &&
            temperature <= parameters_.maximum_temperature_k;
    }

private:
    ThermalCapacitanceParameters parameters_;
    solver::EquationBlockDescriptor descriptor_;
    solver::EquationBlockLocation location_;
    std::size_t jacobian_slot_{};
};

}  // namespace

ThermalCapacitanceEvaluation evaluate_thermal_capacitance(
    const ThermalCapacitanceParameters& parameters,
    const double previous_temperature_k,
    const double candidate_temperature_k,
    const double step_s) {
    validate_parameters(parameters);
    if (!std::isfinite(previous_temperature_k) ||
        !std::isfinite(candidate_temperature_k) ||
        !std::isfinite(step_s) || step_s <= 0.0) {
        throw std::invalid_argument(
            "thermal-capacitance state or step is invalid");
    }
    return {
        .residual_w = parameters.heat_capacity_j_k *
            (candidate_temperature_k - previous_temperature_k) / step_s,
        .d_residual_d_temperature_w_k =
            parameters.heat_capacity_j_k / step_s,
        .stored_thermal_energy_j =
            parameters.heat_capacity_j_k * candidate_temperature_k,
    };
}

ThermalCapacitanceEquationBlockDefinition::
    ThermalCapacitanceEquationBlockDefinition(
        ThermalCapacitanceParameters parameters)
    : parameters_(std::move(parameters)),
      descriptor_{
          .type_id = "thermal_capacitance_v1",
          .variables = {{
              .id = "temperature_k",
              .kind = solver::EquationVariableKind::differential,
              .nominal_scale = parameters_.nominal_temperature_k,
              .minimum = parameters_.minimum_temperature_k,
              .maximum = parameters_.maximum_temperature_k,
              .snapshot_required = true,
              .unit = "K",
          }},
          .equation_count = 1U,
          .ports = make_ports(parameters_),
      } {
    validate_parameters(parameters_);
}

const solver::EquationBlockDescriptor&
ThermalCapacitanceEquationBlockDefinition::descriptor() const noexcept {
    return descriptor_;
}

void ThermalCapacitanceEquationBlockDefinition::append_sparsity(
    const solver::EquationBlockLocation location,
    const solver::DofLayout& layout,
    std::vector<solver::SparseEntry>& entries) const {
    if (location.device_value_begin >= layout.device_value_count()) {
        throw std::out_of_range(
            "thermal-capacitance location is outside the layout");
    }
    entries.push_back({
        .row = location.global_equation_begin,
        .column = location.global_variable_begin,
    });
}

std::unique_ptr<solver::CompiledEquationBlock>
ThermalCapacitanceEquationBlockDefinition::compile(
    const solver::EquationBlockLocation location,
    const solver::CscPattern& pattern) const {
    return std::make_unique<CompiledThermalCapacitanceBlock>(
        parameters_, descriptor_, location, pattern);
}

std::shared_ptr<const solver::EquationBlockDefinition>
make_thermal_capacitance_equation_block(
    ThermalCapacitanceParameters parameters) {
    return std::make_shared<ThermalCapacitanceEquationBlockDefinition>(
        std::move(parameters));
}

}  // namespace pts::devices
