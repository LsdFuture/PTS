#include "pts/devices/check_valve.hpp"

#include "pts/thermo/phase_property_access.hpp"

#include <cmath>
#include <limits>
#include <optional>
#include <stdexcept>
#include <utility>

namespace pts::devices {
namespace {

constexpr double maximum_exact_integer = 9007199254740992.0;

void validate_parameters(const CheckValveParameters& parameters) {
    if (!std::isfinite(parameters.open_loss_coefficient) ||
        parameters.open_loss_coefficient <= 0.0 ||
        !std::isfinite(parameters.closed_leakage_relative_flow_coefficient) ||
        parameters.closed_leakage_relative_flow_coefficient <= 0.0 ||
        parameters.closed_leakage_relative_flow_coefficient >= 1.0 ||
        !std::isfinite(parameters.opening_differential_pressure_pa) ||
        !std::isfinite(parameters.closing_differential_pressure_pa) ||
        !std::isfinite(parameters.flow_area_m2) ||
        parameters.flow_area_m2 <= 0.0 ||
        !std::isfinite(parameters.closure_reverse_velocity_m_s) ||
        parameters.closure_reverse_velocity_m_s < 0.0 ||
        !std::isfinite(parameters.water_hammer_wave_speed_m_s) ||
        parameters.water_hammer_wave_speed_m_s < 0.0 ||
        !std::isfinite(parameters.water_hammer_decay_time_s) ||
        !std::isfinite(parameters.maximum_water_hammer_pressure_pa) ||
        parameters.maximum_water_hammer_pressure_pa < 0.0 ||
        (parameters.water_hammer_wave_speed_m_s > 0.0 &&
         (parameters.water_hammer_decay_time_s <= 0.0 ||
          parameters.maximum_water_hammer_pressure_pa <= 0.0)) ||
        parameters.opening_differential_pressure_pa <=
            parameters.closing_differential_pressure_pa) {
        throw std::invalid_argument(
            "check-valve parameters are outside their domain");
    }
    const double closed_loss = parameters.open_loss_coefficient /
        (parameters.closed_leakage_relative_flow_coefficient *
         parameters.closed_leakage_relative_flow_coefficient);
    if (!std::isfinite(closed_loss)) {
        throw std::invalid_argument(
            "check-valve closed loss coefficient is not finite");
    }
}

bool is_discrete_state(const double value) noexcept {
    return value == 0.0 || value == 1.0;
}

class CompiledCheckValveBlock final : public solver::CompiledEquationBlock {
public:
    CompiledCheckValveBlock(
        CheckValveParameters parameters,
        solver::EquationBlockDescriptor descriptor,
        const solver::EquationBlockLocation location,
        const solver::CscPattern& pattern)
        : parameters_(std::move(parameters)),
          descriptor_(std::move(descriptor)),
          location_(location),
          open_state_slot_(required_slot(
              pattern,
              location_.global_equation_begin,
              location_.global_variable_begin)),
          switch_count_slot_(required_slot(
              pattern,
              location_.global_equation_begin + 1U,
              location_.global_variable_begin + 1U)),
          water_hammer_slot_(required_slot(
              pattern,
              location_.global_equation_begin + 2U,
              location_.global_variable_begin + 2U)),
          properties_(parameters_.phase_property_backend != nullptr
                  ? parameters_.phase_property_backend
                  : thermo::default_water_steam_phase_property_backend()) {}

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
        if (!inputs.empty() ||
            initial.device_values.size() < location_.device_value_begin + 3U) {
            throw std::invalid_argument(
                "check-valve state or input shape does not match compiled block");
        }
    }

    [[nodiscard]] bool input_is_valid(
        const std::size_t input,
        const double value) const noexcept override {
        static_cast<void>(input);
        static_cast<void>(value);
        return false;
    }

    void update_scales(
        const core::ModelState& previous,
        const double step_s,
        const std::span<double> row_scales,
        const std::span<double> column_scales) const override {
        if (previous.device_values.size() < location_.device_value_begin + 3U ||
            row_scales.size() < location_.global_equation_begin + 3U ||
            column_scales.size() < location_.global_variable_begin + 3U ||
            !std::isfinite(step_s) || step_s <= 0.0) {
            throw std::invalid_argument("check-valve scale context is invalid");
        }
        column_scales[location_.global_variable_begin] = 1.0;
        column_scales[location_.global_variable_begin + 1U] = 1.0;
        row_scales[location_.global_equation_begin] = 1.0;
        row_scales[location_.global_equation_begin + 1U] = 1.0;
        column_scales[location_.global_variable_begin + 2U] =
            std::max(1.0, parameters_.maximum_water_hammer_pressure_pa);
        row_scales[location_.global_equation_begin + 2U] =
            parameters_.water_hammer_wave_speed_m_s > 0.0
            ? std::max(
                  1.0,
                  parameters_.maximum_water_hammer_pressure_pa /
                      parameters_.water_hammer_decay_time_s)
            : 1.0;
    }

    void accumulate_flow_local_loss(
        const core::ModelState& candidate,
        const std::span<double> local_loss_coefficients) const override {
        if (local_loss_coefficients.size() <= parameters_.flow_index) {
            throw std::invalid_argument(
                "check-valve loss context does not match compiled network");
        }
        local_loss_coefficients[parameters_.flow_index] +=
            evaluate_check_valve(
                parameters_, candidate, location_.device_value_begin)
                .local_loss_coefficient;
    }

    void assemble(
        const solver::EquationBlockAssemblyContext& context,
        solver::SparseSystem& system) const override {
        if (context.previous.device_values.size() <
                location_.device_value_begin + 3U ||
            context.candidate.device_values.size() <
                location_.device_value_begin + 3U ||
            !context.inputs.empty()) {
            throw std::invalid_argument(
                "check-valve assembly context does not match compiled block");
        }
        for (std::size_t coordinate = 0U; coordinate < 2U; ++coordinate) {
            system.add_residual(
                location_.global_equation_begin + coordinate,
                context.candidate.device_values[
                    location_.device_value_begin + coordinate] -
                    context.previous.device_values[
                        location_.device_value_begin + coordinate]);
        }
        system.add_jacobian(open_state_slot_, 1.0);
        system.add_jacobian(switch_count_slot_, 1.0);
        const double previous_pulse = context.previous.device_values[
            location_.device_value_begin + 2U];
        const double candidate_pulse = context.candidate.device_values[
            location_.device_value_begin + 2U];
        if (parameters_.water_hammer_wave_speed_m_s > 0.0) {
            system.add_residual(
                location_.global_equation_begin + 2U,
                (candidate_pulse - previous_pulse) / context.step_s +
                    candidate_pulse /
                        parameters_.water_hammer_decay_time_s);
            system.add_jacobian(
                water_hammer_slot_,
                1.0 / context.step_s +
                    1.0 / parameters_.water_hammer_decay_time_s);
        } else {
            system.add_residual(
                location_.global_equation_begin + 2U, candidate_pulse);
            system.add_jacobian(water_hammer_slot_, 1.0);
        }
    }

    [[nodiscard]] bool apply_post_convergence_transition(
        core::ModelState& candidate) const noexcept override {
        if (!state_is_valid(candidate) ||
            candidate.nodes.size() <= parameters_.from_node ||
            candidate.nodes.size() <= parameters_.to_node ||
            candidate.flows.size() <= parameters_.flow_index) {
            return false;
        }
        double& open_state =
            candidate.device_values[location_.device_value_begin];
        double& switch_count =
            candidate.device_values[location_.device_value_begin + 1U];
        double& water_hammer_pressure =
            candidate.device_values[location_.device_value_begin + 2U];
        const double differential_pressure =
            candidate.nodes[parameters_.from_node].pressure_pa -
            candidate.nodes[parameters_.to_node].pressure_pa;
        const double mass_flow =
            candidate.flows[parameters_.flow_index].mass_flow_kg_s;
        if (!std::isfinite(mass_flow)) {
            return false;
        }
        const bool was_open = open_state == 1.0;
        double liquid_density = 1000.0;
        try {
            const core::NodeState& source = mass_flow >= 0.0
                ? candidate.nodes[parameters_.from_node]
                : candidate.nodes[parameters_.to_node];
            liquid_density = properties_->evaluate({
                thermo::Phase::liquid,
                source.pressure_pa,
                source.liquid_enthalpy_j_kg}).density_kg_m3;
        } catch (...) {
            return false;
        }
        const double closure_mass_flow = -liquid_density *
            parameters_.flow_area_m2 *
            parameters_.closure_reverse_velocity_m_s;
        const bool should_open = was_open
            ? (mass_flow > closure_mass_flow ||
               differential_pressure >
                   parameters_.closing_differential_pressure_pa)
            : differential_pressure >= parameters_.opening_differential_pressure_pa;
        if (should_open != was_open) {
            if (switch_count >= maximum_exact_integer) {
                return false;
            }
            open_state = should_open ? 1.0 : 0.0;
            if (!should_open) {
                const double closure_velocity = std::abs(mass_flow) /
                    (liquid_density * parameters_.flow_area_m2);
                water_hammer_pressure = std::min(
                    parameters_.maximum_water_hammer_pressure_pa,
                    liquid_density *
                        parameters_.water_hammer_wave_speed_m_s *
                        closure_velocity);
                // The concentrated pulse records the momentum change while
                // the branch is projected onto its seated zero-flow state.
                candidate.flows[parameters_.flow_index].mass_flow_kg_s = 0.0;
            }
            switch_count += 1.0;
        }
        return true;
    }

    [[nodiscard]] bool state_is_valid(
        const core::ModelState& candidate) const noexcept override {
        if (candidate.device_values.size() < location_.device_value_begin + 3U) {
            return false;
        }
        const double open_state =
            candidate.device_values[location_.device_value_begin];
        const double switch_count =
            candidate.device_values[location_.device_value_begin + 1U];
        const double water_hammer_pressure =
            candidate.device_values[location_.device_value_begin + 2U];
        return is_discrete_state(open_state) && std::isfinite(switch_count) &&
            switch_count >= 0.0 && switch_count <= maximum_exact_integer &&
            std::floor(switch_count) == switch_count &&
            std::isfinite(water_hammer_pressure) &&
            water_hammer_pressure >= 0.0 &&
            water_hammer_pressure <=
                parameters_.maximum_water_hammer_pressure_pa;
    }

private:
    static std::size_t required_slot(
        const solver::CscPattern& pattern,
        const std::size_t row,
        const std::size_t column) {
        const std::optional<std::size_t> slot = pattern.find_slot(row, column);
        if (!slot.has_value()) {
            throw std::logic_error(
                "check-valve sparse entry was not declared before compilation");
        }
        return *slot;
    }

    CheckValveParameters parameters_;
    solver::EquationBlockDescriptor descriptor_;
    solver::EquationBlockLocation location_;
    std::size_t open_state_slot_{};
    std::size_t switch_count_slot_{};
    std::size_t water_hammer_slot_{};
    std::shared_ptr<const thermo::PhasePropertyBackend> properties_;
};

}  // namespace

CheckValveEvaluation evaluate_check_valve(
    const CheckValveParameters& parameters,
    const core::ModelState& state,
    const std::size_t device_value_begin) {
    validate_parameters(parameters);
    if (state.nodes.size() <= parameters.from_node ||
        state.nodes.size() <= parameters.to_node ||
        state.device_values.size() < device_value_begin + 3U) {
        throw std::invalid_argument(
            "check-valve evaluation state does not match its bindings");
    }
    const double open_state = state.device_values[device_value_begin];
    const double switch_count = state.device_values[device_value_begin + 1U];
    const double water_hammer_pressure =
        state.device_values[device_value_begin + 2U];
    if (!is_discrete_state(open_state) || !std::isfinite(switch_count) ||
        switch_count < 0.0 || std::floor(switch_count) != switch_count ||
        !std::isfinite(water_hammer_pressure) ||
        water_hammer_pressure < 0.0 ||
        water_hammer_pressure > parameters.maximum_water_hammer_pressure_pa) {
        throw std::invalid_argument("check-valve state is invalid");
    }
    const bool is_open = open_state == 1.0;
    const double relative_flow_coefficient = is_open
        ? 1.0
        : parameters.closed_leakage_relative_flow_coefficient;
    return {
        .is_open = is_open,
        .endpoint_pressure_difference_pa =
            state.nodes[parameters.from_node].pressure_pa -
            state.nodes[parameters.to_node].pressure_pa,
        .active_relative_flow_coefficient = relative_flow_coefficient,
        .local_loss_coefficient = parameters.open_loss_coefficient /
            (relative_flow_coefficient * relative_flow_coefficient),
        .switch_count = switch_count,
        .water_hammer_pressure_pa = water_hammer_pressure,
        .estimated_upstream_peak_pressure_pa =
            state.nodes[parameters.from_node].pressure_pa +
            water_hammer_pressure,
        .estimated_downstream_minimum_pressure_pa =
            state.nodes[parameters.to_node].pressure_pa -
            water_hammer_pressure,
    };
}

CheckValveEquationBlockDefinition::CheckValveEquationBlockDefinition(
    CheckValveParameters parameters)
    : parameters_(std::move(parameters)),
      descriptor_{
          .type_id = "check_valve_v1",
          .variables = {
              {
                  .id = "open_state",
                  .kind = solver::EquationVariableKind::algebraic,
                  .nominal_scale = 1.0,
                  .minimum = 0.0,
                  .maximum = 1.0,
                  .snapshot_required = true,
                  .unit = "1",
              },
              {
                  .id = "switch_count",
                  .kind = solver::EquationVariableKind::algebraic,
                  .nominal_scale = 1.0,
                  .minimum = 0.0,
                  .maximum = maximum_exact_integer,
                  .snapshot_required = true,
                  .unit = "1",
              },
              {
                  .id = "water_hammer_pressure_pa",
                  .kind = solver::EquationVariableKind::differential,
                  .nominal_scale = std::max(
                      1.0, parameters_.maximum_water_hammer_pressure_pa),
                  .minimum = 0.0,
                  .maximum = parameters_.maximum_water_hammer_pressure_pa,
                  .snapshot_required = true,
                  .unit = "Pa",
              },
          },
          .equation_count = 3U,
      } {
    validate_parameters(parameters_);
}

const solver::EquationBlockDescriptor&
CheckValveEquationBlockDefinition::descriptor() const noexcept {
    return descriptor_;
}

void CheckValveEquationBlockDefinition::append_sparsity(
    const solver::EquationBlockLocation location,
    const solver::DofLayout& layout,
    std::vector<solver::SparseEntry>& entries) const {
    if (parameters_.flow_index >= layout.flow_count() ||
        parameters_.from_node >= layout.node_count() ||
        parameters_.to_node >= layout.node_count() ||
        location.global_variable_begin + 2U >= layout.size() ||
        location.global_equation_begin + 2U >= layout.size()) {
        throw std::out_of_range(
            "check-valve binding is outside the compiled solver layout");
    }
    entries.push_back({
        .row = location.global_equation_begin,
        .column = location.global_variable_begin,
    });
    entries.push_back({
        .row = location.global_equation_begin + 1U,
        .column = location.global_variable_begin + 1U,
    });
    entries.push_back({
        .row = location.global_equation_begin + 2U,
        .column = location.global_variable_begin + 2U,
    });
}

std::unique_ptr<solver::CompiledEquationBlock>
CheckValveEquationBlockDefinition::compile(
    const solver::EquationBlockLocation location,
    const solver::CscPattern& pattern) const {
    if (parameters_.flow_index >= pattern.layout().flow_count() ||
        parameters_.from_node >= pattern.layout().node_count() ||
        parameters_.to_node >= pattern.layout().node_count()) {
        throw std::out_of_range(
            "check-valve binding is outside the compiled solver layout");
    }
    return std::make_unique<CompiledCheckValveBlock>(
        parameters_, descriptor_, location, pattern);
}

std::shared_ptr<const solver::EquationBlockDefinition>
make_check_valve_equation_block(CheckValveParameters parameters) {
    return std::make_shared<CheckValveEquationBlockDefinition>(
        std::move(parameters));
}

}  // namespace pts::devices
