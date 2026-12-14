#include "pts/devices/finite_thermal_connection.hpp"

#include "pts/physics/phase_change.hpp"
#include "pts/thermo/phase_property_access.hpp"

#include <algorithm>
#include <cmath>
#include <optional>
#include <stdexcept>
#include <utility>
#include <vector>

namespace pts::devices {
namespace {

void validate_endpoint(const ThermalEndpoint& endpoint) {
    const bool aggregate_two_phase = endpoint.temperature_model ==
        solver::ThermalAcrossModel::two_phase_volume_weighted_temperature_ph;
    const std::size_t expected_count = endpoint.temperature_model ==
            solver::ThermalAcrossModel::explicit_temperature
        ? 1U
        : aggregate_two_phase ? 4U : 2U;
    if (endpoint.component_id.empty() || endpoint.port_id.empty() ||
        endpoint.device_value_count != expected_count ||
        endpoint.secondary_energy_equation_index.has_value() !=
            aggregate_two_phase) {
        throw std::invalid_argument("thermal endpoint is invalid");
    }
    for (std::size_t left = 0U; left < endpoint.device_value_count; ++left) {
        for (std::size_t right = left + 1U;
             right < endpoint.device_value_count; ++right) {
            if (endpoint.device_value_indices[left] ==
                endpoint.device_value_indices[right]) {
                throw std::invalid_argument(
                    "derived thermal endpoint requires distinct state coordinates");
            }
        }
    }
    if (endpoint.secondary_energy_equation_index.has_value() &&
        *endpoint.secondary_energy_equation_index ==
            endpoint.energy_equation_index) {
        throw std::invalid_argument(
            "aggregate thermal endpoint requires distinct energy balances");
    }
    if (endpoint.phase_change_target.has_value()) {
        if (endpoint.temperature_model ==
                solver::ThermalAcrossModel::explicit_temperature ||
            !std::isfinite(endpoint.phase_change_target->volume_m3) ||
            endpoint.phase_change_target->volume_m3 <= 0.0) {
            throw std::invalid_argument(
                "thermal phase-change target is invalid");
        }
    }
}

void validate_parameters(const FiniteThermalConnectionParameters& parameters) {
    validate_endpoint(parameters.from);
    validate_endpoint(parameters.to);
    if (parameters.vessel_contact) {
        physics::validate_vessel_heat_contact(parameters.vessel_contact->geometry);
        const auto phase = parameters.vessel_contact->vapor_contact
            ? solver::ThermalAcrossModel::vapor_temperature_ph
            : solver::ThermalAcrossModel::liquid_temperature_ph;
        const auto solid = solver::ThermalAcrossModel::explicit_temperature;
        if (!((parameters.from.temperature_model == phase && parameters.to.temperature_model == solid) ||
              (parameters.to.temperature_model == phase && parameters.from.temperature_model == solid)))
            throw std::invalid_argument("vessel heat contact requires one phase port and one solid temperature port");
    }
    if (parameters.from.component_id == parameters.to.component_id &&
        parameters.from.port_id == parameters.to.port_id) {
        throw std::invalid_argument(
            "thermal connection may not connect a port to itself");
    }
    if (!std::isfinite(parameters.conductance_w_k) ||
        parameters.conductance_w_k <= 0.0 ||
        !std::isfinite(parameters.maximum_heat_flow_w) ||
        parameters.maximum_heat_flow_w <= 0.0) {
        throw std::invalid_argument(
            "thermal-connection parameters are outside their domain");
    }
}

std::vector<std::size_t> endpoint_columns(
    const ThermalEndpoint& endpoint,
    const solver::DofLayout& layout) {
    std::vector<std::size_t> columns;
    columns.reserve(endpoint.device_value_count);
    for (std::size_t index = 0U; index < endpoint.device_value_count; ++index) {
        columns.push_back(layout.device_dof(endpoint.device_value_indices[index]));
    }
    return columns;
}

struct ThermalPhaseChangeSlots {
    bool active{};
    // Positive heat_into_sign means connection heat is entering this endpoint.
    double heat_into_sign{};
    std::array<std::size_t, 4> rows{};
    std::array<std::size_t, 16> state_slots{};
    std::array<std::size_t, 4> heat_slots{};
};

struct ThermalBalanceSlots {
    std::size_t count{1U};
    double residual_sign{};
    std::array<std::size_t, 2> rows{};
    std::array<std::size_t, 2> heat_slots{};
    std::array<std::optional<std::size_t>, 2> fraction_slots{};
};

FiniteThermalConnectionEvaluation evaluate_connection(
    const FiniteThermalConnectionParameters& parameters, const core::ModelState& candidate);

class CompiledFiniteThermalConnectionBlock final
    : public solver::CompiledEquationBlock {
public:
    CompiledFiniteThermalConnectionBlock(
        FiniteThermalConnectionParameters parameters,
        solver::EquationBlockDescriptor descriptor,
        const solver::EquationBlockLocation location,
        const solver::CscPattern& pattern)
        : parameters_(std::move(parameters)),
          descriptor_(std::move(descriptor)),
          location_(location) {
        if (parameters_.heat_flow_device_value != location_.device_value_begin) {
            throw std::logic_error(
                "thermal-connection heat-flow coordinate is misaligned");
        }
        const auto from_columns = endpoint_columns(parameters_.from, pattern.layout());
        const auto to_columns = endpoint_columns(parameters_.to, pattern.layout());
        columns_.reserve(from_columns.size() + to_columns.size() + 1U);
        columns_.insert(columns_.end(), from_columns.begin(), from_columns.end());
        columns_.insert(columns_.end(), to_columns.begin(), to_columns.end());
        columns_.push_back(location_.global_variable_begin);
        from_balance_slots_ = make_balance_slots(
            parameters_.from, 1.0, pattern,
            location_.global_variable_begin);
        to_balance_slots_ = make_balance_slots(
            parameters_.to, -1.0, pattern,
            location_.global_variable_begin);
        constitutive_slots_.reserve(columns_.size());
        for (const std::size_t column : columns_) {
            constitutive_slots_.push_back(required_slot(
                pattern, location_.global_equation_begin, column));
        }
        from_phase_slots_ = make_phase_change_slots(
            parameters_.from, -1.0, pattern,
            location_.global_variable_begin);
        to_phase_slots_ = make_phase_change_slots(
            parameters_.to, 1.0, pattern,
            location_.global_variable_begin);
        if (parameters_.vessel_contact) {
            contact_fraction_slot_ = required_slot(pattern, location_.global_equation_begin,
                pattern.layout().device_dof(parameters_.vessel_contact->void_fraction_device_value));
        }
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
        if (initial.device_values.size() <= parameters_.heat_flow_device_value ||
            !inputs.empty()) {
            throw std::invalid_argument(
                "thermal-connection initial shape is invalid");
        }
        static_cast<void>(evaluate_thermal_endpoint(parameters_.from, initial));
        static_cast<void>(evaluate_thermal_endpoint(parameters_.to, initial));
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
            row_scales.size() <= location_.global_equation_begin ||
            column_scales.size() <= location_.global_variable_begin) {
            throw std::invalid_argument(
                "thermal-connection scale context is invalid");
        }
        const auto evaluation = evaluate_connection(parameters_, previous);
        row_scales[location_.global_equation_begin] = std::max(
            evaluation.effective_conductance_w_k *
                std::abs(evaluation.from.temperature_k - evaluation.to.temperature_k),
            1.0);
        column_scales[location_.global_variable_begin] =
            parameters_.maximum_heat_flow_w;
    }

    void accumulate_flow_local_loss(
        const core::ModelState&,
        const std::span<double>) const override {}

    void assemble(
        const solver::EquationBlockAssemblyContext& context,
        solver::SparseSystem& system) const override {
        if (!context.inputs.empty()) {
            throw std::invalid_argument(
                "thermal connection received unexpected inputs");
        }
        if (parameters_.heat_flow_device_value >=
            context.candidate.device_values.size()) {
            throw std::invalid_argument(
                "thermal-connection heat-flow coordinate is outside the state");
        }
        const auto evaluation = evaluate_connection(parameters_, context.candidate);
        latest_thermal_observation_ = {.block_index=location_.block_index,
            .interval_s=context.step_s,.connection_heat_flow_w=evaluation.heat_flow_w};
        assemble_energy_balance(
            parameters_.from, from_balance_slots_, evaluation.heat_flow_w,
            context.candidate, system);
        assemble_energy_balance(
            parameters_.to, to_balance_slots_, evaluation.heat_flow_w,
            context.candidate, system);
        system.add_residual(
            location_.global_equation_begin,
            evaluation.constitutive_residual_w);
        std::size_t slot = 0U;
        for (std::size_t index = 0U;
             index < evaluation.from.derivative_count; ++index) {
            system.add_jacobian(
                constitutive_slots_[slot++],
                -evaluation.effective_conductance_w_k *
                    evaluation.from.derivatives[index]);
        }
        for (std::size_t index = 0U;
             index < evaluation.to.derivative_count; ++index) {
            system.add_jacobian(
                constitutive_slots_[slot++],
                evaluation.effective_conductance_w_k *
                    evaluation.to.derivatives[index]);
        }
        system.add_jacobian(constitutive_slots_.back(), 1.0);
        if (contact_fraction_slot_) {
            system.add_jacobian(*contact_fraction_slot_, -evaluation.d_conductance_d_alpha *
                (evaluation.from.temperature_k - evaluation.to.temperature_k));
        }
        assemble_wall_phase_change(
            parameters_.from, from_phase_slots_,
            parameters_.heat_flow_device_value, context, system);
        assemble_wall_phase_change(
            parameters_.to, to_phase_slots_,
            parameters_.heat_flow_device_value, context, system);
    }

    [[nodiscard]] const solver::ThermalObservation*
    latest_thermal_observation() const noexcept override { return &latest_thermal_observation_; }

    [[nodiscard]] bool state_is_valid(
        const core::ModelState& candidate) const noexcept override {
        if (candidate.device_values.size() <= parameters_.heat_flow_device_value) {
            return false;
        }
        const double heat_flow =
            candidate.device_values[parameters_.heat_flow_device_value];
        return std::isfinite(heat_flow) &&
            std::abs(heat_flow) <= parameters_.maximum_heat_flow_w;
    }

private:
    static std::size_t required_slot(
        const solver::CscPattern& pattern,
        const std::size_t row,
        const std::size_t column) {
        const std::optional<std::size_t> slot = pattern.find_slot(row, column);
        if (!slot.has_value()) {
            throw std::logic_error(
                "thermal-connection sparse entry was not declared");
        }
        return *slot;
    }

    static ThermalBalanceSlots make_balance_slots(
        const ThermalEndpoint& endpoint,
        const double residual_sign,
        const solver::CscPattern& pattern,
        const std::size_t heat_column) {
        ThermalBalanceSlots result{
            .count = endpoint.secondary_energy_equation_index.has_value()
                ? 2U : 1U,
            .residual_sign = residual_sign,
        };
        result.rows[0] = pattern.layout().device_row(
            endpoint.energy_equation_index);
        if (result.count == 2U) {
            result.rows[1] = pattern.layout().device_row(
                *endpoint.secondary_energy_equation_index);
        }
        const std::optional<std::size_t> fraction_column = result.count == 2U
            ? std::optional<std::size_t>{pattern.layout().device_dof(
                  endpoint.device_value_indices[1U])}
            : std::nullopt;
        for (std::size_t index = 0U; index < result.count; ++index) {
            result.heat_slots[index] = required_slot(
                pattern, result.rows[index], heat_column);
            if (result.count == 2U) {
                result.fraction_slots[index] = required_slot(
                    pattern, result.rows[index], *fraction_column);
            }
        }
        return result;
    }

    static void assemble_energy_balance(
        const ThermalEndpoint& endpoint,
        const ThermalBalanceSlots& slots,
        const double heat_flow_w,
        const core::ModelState& candidate,
        solver::SparseSystem& system) {
        std::array<double, 2> weights{1.0, 0.0};
        std::array<double, 2> derivatives{0.0, 0.0};
        if (slots.count == 2U) {
            const double alpha = candidate.device_values[
                endpoint.device_value_indices[1U]];
            weights = {alpha, 1.0 - alpha};
            derivatives = {1.0, -1.0};
        }
        for (std::size_t index = 0U; index < slots.count; ++index) {
            system.add_residual(
                slots.rows[index],
                slots.residual_sign * weights[index] * heat_flow_w);
            system.add_jacobian(
                slots.heat_slots[index],
                slots.residual_sign * weights[index]);
            if (slots.fraction_slots[index].has_value()) {
                system.add_jacobian(
                    *slots.fraction_slots[index],
                    slots.residual_sign * derivatives[index] * heat_flow_w);
            }
        }
    }

    static ThermalPhaseChangeSlots make_phase_change_slots(
        const ThermalEndpoint& endpoint,
        const double heat_into_sign,
        const solver::CscPattern& pattern,
        const std::size_t heat_column) {
        ThermalPhaseChangeSlots result;
        if (!endpoint.phase_change_target.has_value()) {
            return result;
        }
        result.active = true;
        result.heat_into_sign = heat_into_sign;
        const auto& target = *endpoint.phase_change_target;
        for (std::size_t row = 0U; row < result.rows.size(); ++row) {
            result.rows[row] = pattern.layout().device_row(
                target.balance_equation_indices[row]);
            result.heat_slots[row] = required_slot(
                pattern, result.rows[row], heat_column);
            for (std::size_t column = 0U;
                 column < target.state_device_value_indices.size(); ++column) {
                result.state_slots[row * 4U + column] = required_slot(
                    pattern,
                    result.rows[row],
                    pattern.layout().device_dof(
                        target.state_device_value_indices[column]));
            }
        }
        return result;
    }

    static void assemble_wall_phase_change(
        const ThermalEndpoint& endpoint,
        const ThermalPhaseChangeSlots& slots,
        const std::size_t heat_flow_device_value,
        const solver::EquationBlockAssemblyContext& context,
        solver::SparseSystem& system) {
        if (!slots.active || !endpoint.phase_change_target.has_value()) {
            return;
        }
        const auto& target = *endpoint.phase_change_target;
        for (const std::size_t index : target.state_device_value_indices) {
            if (index >= context.previous.device_values.size() ||
                index >= context.candidate.device_values.size()) {
                throw std::invalid_argument(
                    "thermal phase-change state coordinate is outside the state");
            }
        }
        const double previous_alpha = context.previous.device_values[
            target.state_device_value_indices[1U]];
        // Pure-phase active equations first change the resident-phase enthalpy.
        // The control volume creates the missing phase after convergence; this
        // connection starts latent transfer on the following outer cycle.
        if (previous_alpha <= 0.0 || previous_alpha >= 1.0) {
            return;
        }
        const core::NodeState state{
            .pressure_pa = context.candidate.device_values[
                target.state_device_value_indices[0U]],
            .void_fraction = context.candidate.device_values[
                target.state_device_value_indices[1U]],
            .vapor_enthalpy_j_kg = context.candidate.device_values[
                target.state_device_value_indices[2U]],
            .liquid_enthalpy_j_kg = context.candidate.device_values[
                target.state_device_value_indices[3U]],
        };
        const auto properties = endpoint.phase_property_backend != nullptr
            ? endpoint.phase_property_backend
            : thermo::default_water_steam_phase_property_backend();
        const thermo::PhaseState vapor = properties->evaluate({
            thermo::Phase::vapor,
            state.pressure_pa,
            state.vapor_enthalpy_j_kg,
        });
        const thermo::PhaseState liquid = properties->evaluate({
            thermo::Phase::liquid,
            state.pressure_pa,
            state.liquid_enthalpy_j_kg,
        });
        if (heat_flow_device_value >= context.candidate.device_values.size()) {
            throw std::invalid_argument(
                "thermal phase-change heat-flow coordinate is outside the state");
        }
        const double heat_into_w = slots.heat_into_sign *
            context.candidate.device_values[heat_flow_device_value];
        const bool aggregate_two_phase = endpoint.temperature_model ==
            solver::ThermalAcrossModel::two_phase_volume_weighted_temperature_ph;
        const bool vapor_side = endpoint.temperature_model ==
            solver::ThermalAcrossModel::vapor_temperature_ph;
        const double vapor_fraction = aggregate_two_phase
            ? state.void_fraction : vapor_side ? 1.0 : 0.0;
        const double liquid_fraction = aggregate_two_phase
            ? 1.0 - state.void_fraction : vapor_side ? 0.0 : 1.0;
        const physics::PhaseChangeEvaluation evaluation =
            physics::evaluate_wall_driven_phase_change({
                .state = state,
                .vapor = vapor,
                .liquid = liquid,
                .saturation = properties->evaluate_saturation(state.pressure_pa),
                .parameters = {
                    .enabled = true,
                    .evaporation_relaxation_s = 1.0,
                    .condensation_relaxation_s = 1.0,
                },
                .step_s = context.step_s,
                .vapor_wall_heat_w_m3 =
                    vapor_fraction * heat_into_w / target.volume_m3,
                .liquid_wall_heat_w_m3 =
                    liquid_fraction * heat_into_w / target.volume_m3,
            });
        const std::array<double, 4> sources{
            evaluation.mass_transfer_kg_m3_s,
            -evaluation.mass_transfer_kg_m3_s,
            evaluation.vapor_energy_source_w_m3,
            evaluation.liquid_energy_source_w_m3,
        };
        const std::array<double, 4> heat_derivatives{
            vapor_fraction * evaluation.d_mass_transfer_d_wall_heat[0U] +
                liquid_fraction * evaluation.d_mass_transfer_d_wall_heat[1U],
            -(vapor_fraction * evaluation.d_mass_transfer_d_wall_heat[0U] +
                liquid_fraction * evaluation.d_mass_transfer_d_wall_heat[1U]),
            vapor_fraction *
                    evaluation.d_vapor_energy_source_d_wall_heat[0U] +
                liquid_fraction *
                    evaluation.d_vapor_energy_source_d_wall_heat[1U],
            vapor_fraction *
                    evaluation.d_liquid_energy_source_d_wall_heat[0U] +
                liquid_fraction *
                    evaluation.d_liquid_energy_source_d_wall_heat[1U],
        };
        for (std::size_t row = 0U; row < sources.size(); ++row) {
            system.add_residual(
                slots.rows[row], -target.volume_m3 * sources[row]);
            for (std::size_t column = 0U;
                 column < target.state_device_value_indices.size(); ++column) {
                double derivative = row == 0U
                    ? evaluation.d_mass_transfer[column]
                    : (row == 1U
                           ? -evaluation.d_mass_transfer[column]
                           : (row == 2U
                                  ? evaluation.d_vapor_energy_source[column]
                                  : evaluation.d_liquid_energy_source[column]));
                if (aggregate_two_phase && column == 1U) {
                    const std::array<double, 4> vapor_wall_derivatives{
                        evaluation.d_mass_transfer_d_wall_heat[0U],
                        -evaluation.d_mass_transfer_d_wall_heat[0U],
                        evaluation.d_vapor_energy_source_d_wall_heat[0U],
                        evaluation.d_liquid_energy_source_d_wall_heat[0U],
                    };
                    const std::array<double, 4> liquid_wall_derivatives{
                        evaluation.d_mass_transfer_d_wall_heat[1U],
                        -evaluation.d_mass_transfer_d_wall_heat[1U],
                        evaluation.d_vapor_energy_source_d_wall_heat[1U],
                        evaluation.d_liquid_energy_source_d_wall_heat[1U],
                    };
                    derivative += heat_into_w / target.volume_m3 *
                        (vapor_wall_derivatives[row] -
                         liquid_wall_derivatives[row]);
                }
                system.add_jacobian(
                    slots.state_slots[row * 4U + column],
                    -target.volume_m3 * derivative);
            }
            // q_wall = sign * q_connection / V and source = V*f(q_wall),
            // so volume cancels from the connection-heat derivative.
            system.add_jacobian(
                slots.heat_slots[row],
                -slots.heat_into_sign * heat_derivatives[row]);
        }
    }

    FiniteThermalConnectionParameters parameters_;
    solver::EquationBlockDescriptor descriptor_;
    solver::EquationBlockLocation location_;
    std::vector<std::size_t> columns_;
    ThermalBalanceSlots from_balance_slots_;
    ThermalBalanceSlots to_balance_slots_;
    std::vector<std::size_t> constitutive_slots_;
    ThermalPhaseChangeSlots from_phase_slots_;
    ThermalPhaseChangeSlots to_phase_slots_;
    std::optional<std::size_t> contact_fraction_slot_;
    mutable solver::ThermalObservation latest_thermal_observation_{};
};

}  // namespace

ThermalEndpointEvaluation evaluate_thermal_endpoint(
    const ThermalEndpoint& endpoint,
    const core::ModelState& state) {
    validate_endpoint(endpoint);
    for (std::size_t index = 0U; index < endpoint.device_value_count; ++index) {
        if (endpoint.device_value_indices[index] >= state.device_values.size()) {
            throw std::invalid_argument(
                "thermal endpoint coordinate is outside the state");
        }
    }
    if (endpoint.temperature_model ==
        solver::ThermalAcrossModel::explicit_temperature) {
        return {
            .temperature_k = state.device_values[endpoint.device_value_indices[0]],
            .derivatives = {1.0, 0.0, 0.0, 0.0},
            .derivative_count = 1U,
        };
    }
    const auto properties = endpoint.phase_property_backend != nullptr
        ? endpoint.phase_property_backend
        : thermo::default_water_steam_phase_property_backend();
    if (endpoint.temperature_model == solver::ThermalAcrossModel::
            two_phase_volume_weighted_temperature_ph) {
        const double pressure = state.device_values[
            endpoint.device_value_indices[0U]];
        const double alpha = state.device_values[
            endpoint.device_value_indices[1U]];
        const thermo::PhaseState vapor = properties->evaluate({
            thermo::Phase::vapor,
            pressure,
            state.device_values[endpoint.device_value_indices[2U]],
        });
        const thermo::PhaseState liquid = properties->evaluate({
            thermo::Phase::liquid,
            pressure,
            state.device_values[endpoint.device_value_indices[3U]],
        });
        return {
            .temperature_k = alpha * vapor.temperature_k +
                (1.0 - alpha) * liquid.temperature_k,
            .derivatives = {
                alpha * vapor.d_temperature_d_pressure +
                    (1.0 - alpha) * liquid.d_temperature_d_pressure,
                vapor.temperature_k - liquid.temperature_k,
                alpha * vapor.d_temperature_d_enthalpy,
                (1.0 - alpha) * liquid.d_temperature_d_enthalpy,
            },
            .derivative_count = 4U,
        };
    }
    const thermo::Phase phase = endpoint.temperature_model ==
            solver::ThermalAcrossModel::vapor_temperature_ph
        ? thermo::Phase::vapor
        : thermo::Phase::liquid;
    const thermo::PhaseState value = properties->evaluate({
        phase,
        state.device_values[endpoint.device_value_indices[0]],
        state.device_values[endpoint.device_value_indices[1]],
    });
    return {
        .temperature_k = value.temperature_k,
        .derivatives = {
            value.d_temperature_d_pressure,
            value.d_temperature_d_enthalpy,
            0.0,
            0.0,
        },
        .derivative_count = 2U,
    };
}

namespace {
FiniteThermalConnectionEvaluation evaluate_connection(
    const FiniteThermalConnectionParameters& parameters,
    const core::ModelState& candidate) {
    if (candidate.device_values.size() <= parameters.heat_flow_device_value) {
        throw std::invalid_argument(
            "thermal connection heat-flow coordinate is outside the state");
    }
    const ThermalEndpointEvaluation from =
        evaluate_thermal_endpoint(parameters.from, candidate);
    const ThermalEndpointEvaluation to =
        evaluate_thermal_endpoint(parameters.to, candidate);
    const double heat_flow =
        candidate.device_values[parameters.heat_flow_device_value];
    double fraction = 1, derivative = 0;
    if (parameters.vessel_contact) {
        const auto& contact = *parameters.vessel_contact;
        if (contact.void_fraction_device_value >= candidate.device_values.size())
            throw std::invalid_argument("heat-contact coordinate is outside the state");
        const auto wet = physics::evaluate_vessel_heat_contact(contact.geometry,
            candidate.device_values[contact.void_fraction_device_value]);
        fraction = contact.vapor_contact ? 1 - wet.liquid_fraction : wet.liquid_fraction;
        derivative = (contact.vapor_contact ? -1 : 1) * wet.d_liquid_fraction_d_alpha;
    }
    const double conductance = parameters.conductance_w_k * fraction;
    return {
        .from = from,
        .to = to,
        .heat_flow_w = heat_flow,
        .constitutive_residual_w = heat_flow - conductance *
            (from.temperature_k - to.temperature_k),
        .effective_conductance_w_k = conductance,
        .d_conductance_d_alpha = parameters.conductance_w_k * derivative,
    };
}
} // namespace

FiniteThermalConnectionEvaluation evaluate_finite_thermal_connection(
    const FiniteThermalConnectionParameters& parameters, const core::ModelState& candidate) {
    validate_parameters(parameters);
    return evaluate_connection(parameters, candidate);
}

FiniteThermalConnectionEquationBlockDefinition::
    FiniteThermalConnectionEquationBlockDefinition(
        FiniteThermalConnectionParameters parameters)
    : parameters_(std::move(parameters)),
      descriptor_{
          .type_id = "finite_thermal_connection_v1",
          .variables = {{
              .id = "heat_flow_w",
              .kind = solver::EquationVariableKind::algebraic,
              .nominal_scale = parameters_.maximum_heat_flow_w,
              .minimum = -parameters_.maximum_heat_flow_w,
              .maximum = parameters_.maximum_heat_flow_w,
              .snapshot_required = true,
              .unit = "W",
          }},
          .equation_count = 1U,
      } {
    validate_parameters(parameters_);
}

const solver::EquationBlockDescriptor&
FiniteThermalConnectionEquationBlockDefinition::descriptor() const noexcept {
    return descriptor_;
}

void FiniteThermalConnectionEquationBlockDefinition::append_sparsity(
    const solver::EquationBlockLocation location,
    const solver::DofLayout& layout,
    std::vector<solver::SparseEntry>& entries) const {
    const auto from_columns = endpoint_columns(parameters_.from, layout);
    const auto to_columns = endpoint_columns(parameters_.to, layout);
    const std::size_t heat_column = location.global_variable_begin;
    if (parameters_.vessel_contact) {
        entries.push_back({location.global_equation_begin,
            layout.device_dof(parameters_.vessel_contact->void_fraction_device_value)});
    }
    const auto append_balance = [&] (const ThermalEndpoint& endpoint) {
        const std::array<std::optional<std::size_t>, 2> equations{
            endpoint.energy_equation_index,
            endpoint.secondary_energy_equation_index,
        };
        const std::size_t count = endpoint.secondary_energy_equation_index
            .has_value() ? 2U : 1U;
        for (std::size_t index = 0U; index < count; ++index) {
            const std::size_t row = layout.device_row(*equations[index]);
            entries.push_back({.row = row, .column = heat_column});
            if (count == 2U) {
                entries.push_back({
                    .row = row,
                    .column = layout.device_dof(
                        endpoint.device_value_indices[1U]),
                });
            }
        }
    };
    append_balance(parameters_.from);
    append_balance(parameters_.to);
    for (const std::size_t column : from_columns) {
        entries.push_back({
            .row = location.global_equation_begin,
            .column = column,
        });
    }
    for (const std::size_t column : to_columns) {
        entries.push_back({
            .row = location.global_equation_begin,
            .column = column,
        });
    }
    entries.push_back({
        .row = location.global_equation_begin,
        .column = heat_column,
    });
    const auto append_phase_change = [&] (const ThermalEndpoint& endpoint) {
        if (!endpoint.phase_change_target.has_value()) {
            return;
        }
        const auto& target = *endpoint.phase_change_target;
        for (const std::size_t equation : target.balance_equation_indices) {
            const std::size_t row = layout.device_row(equation);
            entries.push_back({.row = row, .column = heat_column});
            for (const std::size_t value :
                 target.state_device_value_indices) {
                entries.push_back({
                    .row = row,
                    .column = layout.device_dof(value),
                });
            }
        }
    };
    append_phase_change(parameters_.from);
    append_phase_change(parameters_.to);
}

std::unique_ptr<solver::CompiledEquationBlock>
FiniteThermalConnectionEquationBlockDefinition::compile(
    const solver::EquationBlockLocation location,
    const solver::CscPattern& pattern) const {
    return std::make_unique<CompiledFiniteThermalConnectionBlock>(
        parameters_, descriptor_, location, pattern);
}

std::shared_ptr<const solver::EquationBlockDefinition>
make_finite_thermal_connection_equation_block(
    FiniteThermalConnectionParameters parameters) {
    return std::make_shared<FiniteThermalConnectionEquationBlockDefinition>(
        std::move(parameters));
}

}  // namespace pts::devices
