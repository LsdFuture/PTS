#include "pts/devices/single_phase_compressible_flow_connection.hpp"

#include <algorithm>
#include <cmath>
#include <optional>
#include <stdexcept>
#include <utility>

namespace pts::devices {
namespace {

constexpr std::size_t endpoint_width = 2U;
constexpr std::size_t derivative_count = 5U;
constexpr std::size_t from_pressure = 0U;
constexpr std::size_t from_enthalpy = 1U;
constexpr std::size_t to_pressure = 2U;
constexpr std::size_t to_enthalpy = 3U;
constexpr std::size_t mass_flow = 4U;

void validate_endpoint(const SinglePhaseCompressibleFluidEndpoint& endpoint) {
    if (endpoint.component_id.empty() || endpoint.port_id.empty() ||
        !std::isfinite(endpoint.elevation_m) ||
        endpoint.fluid_medium == solver::FluidMedium::unspecified ||
        endpoint.fluid_phase_capability ==
            solver::FluidPhaseCapability::none ||
        endpoint.property_backend == nullptr ||
        endpoint.device_value_indices[0] == endpoint.device_value_indices[1] ||
        endpoint.device_equation_indices[0] ==
            endpoint.device_equation_indices[1]) {
        throw std::invalid_argument(
            "single-phase compressible endpoint mapping is invalid");
    }
}

void validate_parameters(
    const SinglePhaseCompressibleFlowConnectionParameters& parameters) {
    validate_endpoint(parameters.from);
    validate_endpoint(parameters.to);
    if (parameters.from.component_id == parameters.to.component_id) {
        throw std::invalid_argument(
            "single-phase compressible connection endpoints must belong to "
            "different components");
    }
    if (!solver::fluid_ports_are_compatible(
            parameters.from.fluid_medium,
            parameters.from.fluid_phase_capability,
            parameters.to.fluid_medium,
            parameters.to.fluid_phase_capability)) {
        throw std::invalid_argument(
            "single-phase compressible connection endpoints are "
            "medium/phase incompatible");
    }
    if (!parameters.from.property_backend->is_compatible_with(
            *parameters.to.property_backend) ||
        !parameters.to.property_backend->is_compatible_with(
            *parameters.from.property_backend)) {
        throw std::invalid_argument(
            "single-phase compressible connection endpoints use "
            "incompatible property configurations");
    }
    if (!std::isfinite(parameters.flow_inertia_pa_s2_kg) ||
        parameters.flow_inertia_pa_s2_kg <= 0.0 ||
        !std::isfinite(parameters.linear_resistance_pa_s_kg) ||
        parameters.linear_resistance_pa_s_kg < 0.0 ||
        !std::isfinite(parameters.upwind_smoothing_mass_flow_kg_s) ||
        parameters.upwind_smoothing_mass_flow_kg_s <= 0.0 ||
        !std::isfinite(parameters.maximum_mass_flow_kg_s) ||
        parameters.maximum_mass_flow_kg_s <= 0.0) {
        throw std::invalid_argument(
            "single-phase compressible connection parameters are invalid");
    }
    if (parameters.regulating_valve) {
        if (!std::isfinite(parameters.valve_flow_area_m2) || parameters.valve_flow_area_m2 <= 0.0)
            throw std::invalid_argument("compressible regulating valve requires a positive flow area");
        const auto& v=*parameters.regulating_valve;
        static_cast<void>(evaluate_connection_regulating_valve(v,v.minimum_opening));
        static_cast<void>(evaluate_connection_regulating_valve(v,v.maximum_opening));
        static_cast<void>(evaluate_connection_regulating_valve(v,v.default_opening));
    } else if (parameters.valve_flow_area_m2 != 0.0) {
        throw std::invalid_argument("valve flow area requires a regulating valve");
    }
}

std::array<std::size_t, endpoint_width> endpoint_columns(
    const SinglePhaseCompressibleFluidEndpoint& endpoint,
    const solver::DofLayout& layout) {
    return {
        layout.device_dof(endpoint.device_value_indices[0]),
        layout.device_dof(endpoint.device_value_indices[1]),
    };
}

std::array<std::size_t, endpoint_width> endpoint_rows(
    const SinglePhaseCompressibleFluidEndpoint& endpoint,
    const solver::DofLayout& layout) {
    return {
        layout.device_row(endpoint.device_equation_indices[0]),
        layout.device_row(endpoint.device_equation_indices[1]),
    };
}

std::size_t endpoint_slot_index(
    const std::size_t endpoint,
    const std::size_t row,
    const std::size_t variable) {
    return (endpoint * endpoint_width + row) * derivative_count + variable;
}

class CompiledSinglePhaseCompressibleFlowConnectionBlock final
    : public solver::CompiledEquationBlock {
public:
    CompiledSinglePhaseCompressibleFlowConnectionBlock(
        SinglePhaseCompressibleFlowConnectionParameters parameters,
        solver::EquationBlockDescriptor descriptor,
        const solver::EquationBlockLocation location,
        const solver::CscPattern& pattern)
        : parameters_(std::move(parameters)),
          descriptor_(std::move(descriptor)),
          location_(location),
          from_rows_(endpoint_rows(parameters_.from, pattern.layout())),
          to_rows_(endpoint_rows(parameters_.to, pattern.layout())) {
        if (parameters_.mass_flow_device_value !=
            location_.device_value_begin) {
            throw std::logic_error(
                "single-phase compressible connection flow coordinate is "
                "misaligned");
        }
        const auto from_columns =
            endpoint_columns(parameters_.from, pattern.layout());
        const auto to_columns =
            endpoint_columns(parameters_.to, pattern.layout());
        columns_ = {
            from_columns[0],
            from_columns[1],
            to_columns[0],
            to_columns[1],
            location_.global_variable_begin,
        };
        for (std::size_t endpoint = 0U; endpoint < 2U; ++endpoint) {
            for (std::size_t row = 0U; row < endpoint_width; ++row) {
                const std::size_t global_row = endpoint == 0U
                    ? from_rows_[row]
                    : to_rows_[row];
                for (std::size_t variable = 0U;
                     variable < derivative_count;
                     ++variable) {
                    endpoint_slots_[endpoint_slot_index(
                        endpoint, row, variable)] = required_slot(
                            pattern, global_row, columns_[variable]);
                }
            }
        }
        for (std::size_t variable = 0U;
             variable < derivative_count;
             ++variable) {
            momentum_slots_[variable] = required_slot(
                pattern,
                location_.global_equation_begin,
                columns_[variable]);
        }
    }

    [[nodiscard]] const solver::EquationBlockDescriptor& descriptor()
        const noexcept override {
        return descriptor_;
    }

    [[nodiscard]] solver::EquationBlockLocation location() const noexcept
        override {
        return location_;
    }

    void initialize_inputs(
        const core::ModelState& initial,
        const std::span<double> inputs) const override {
        if (initial.device_values.size() <= location_.device_value_begin ||
            inputs.size() != descriptor_.inputs.size()) {
            throw std::invalid_argument(
                "single-phase compressible connection initial shape is invalid");
        }
        if (!inputs.empty()) inputs[0]=parameters_.regulating_valve->default_opening;
    }

    [[nodiscard]] bool input_is_valid(
        const std::size_t index,
        const double value) const noexcept override {
        return parameters_.regulating_valve && index==0U && std::isfinite(value) &&
            value>=parameters_.regulating_valve->minimum_opening &&
            value<=parameters_.regulating_valve->maximum_opening;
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
                "single-phase compressible connection scale context is invalid");
        }
        const auto from = single_phase_compressible_endpoint_state(
            parameters_.from, previous);
        const auto to = single_phase_compressible_endpoint_state(
            parameters_.to, previous);
        row_scales[location_.global_equation_begin] = std::max(
            {std::abs(from.pressure_pa - to.pressure_pa),
             parameters_.linear_resistance_pa_s_kg *
                 parameters_.maximum_mass_flow_kg_s,
             1.0});
        column_scales[location_.global_variable_begin] =
            descriptor_.variables.front().nominal_scale;
    }

    void accumulate_flow_local_loss(
        const core::ModelState&,
        const std::span<double>) const override {}

    void assemble(
        const solver::EquationBlockAssemblyContext& context,
        solver::SparseSystem& system) const override {
        if (context.inputs.size() != descriptor_.inputs.size()) {
            throw std::invalid_argument(
                "single-phase compressible connection received unexpected inputs");
        }
        const auto evaluation =
            evaluate_single_phase_compressible_flow_connection(
                parameters_,
                context.previous,
                context.candidate,
                context.step_s,
                context.inputs.empty() ? std::nullopt : std::optional<double>(context.inputs[0]));
        const auto from = single_phase_compressible_endpoint_state(
            parameters_.from, context.candidate);
        const auto to = single_phase_compressible_endpoint_state(
            parameters_.to, context.candidate);
        const double flow = evaluation.mass_flow_kg_s;
        const double direction = std::tanh(
            flow / parameters_.upwind_smoothing_mass_flow_kg_s);
        const double upwind_enthalpy =
            0.5 * (1.0 + direction) * from.specific_enthalpy_j_kg +
            0.5 * (1.0 - direction) * to.specific_enthalpy_j_kg;
        const double resistance_pressure_loss =
            parameters_.linear_resistance_pa_s_kg * flow + evaluation.valve_pressure_loss_pa;
        const double inertia_pressure = parameters_.flow_inertia_pa_s2_kg *
            (flow - context.previous.device_values[
                parameters_.mass_flow_device_value]) /
            context.step_s;
        latest_flow_observation_ = {
            .kind = solver::CommittedFlowObservationKind::
                single_phase_compressible,
            .total_mass_flow_kg_s = flow,
            .from_pressure_pa = from.pressure_pa,
            .to_pressure_pa = to.pressure_pa,
            .upwind_specific_enthalpy_j_kg = upwind_enthalpy,
            .enthalpy_flow_w = evaluation.enthalpy_flow_w,
            .resistance_pressure_loss_pa = resistance_pressure_loss,
            .valve_pressure_loss_pa = evaluation.valve_pressure_loss_pa,
            .inertia_pressure_pa = inertia_pressure,
            .modeled_pressure_difference_pa =
                resistance_pressure_loss + inertia_pressure,
            .momentum_balance_residual_pa = evaluation.momentum_residual_pa,
        };
        const std::array<double, endpoint_width> fluxes{
            evaluation.mass_flow_kg_s,
            evaluation.enthalpy_flow_w,
        };
        const std::array<
            const std::array<double, derivative_count>*,
            endpoint_width> derivatives{
                &evaluation.d_mass_flow,
                &evaluation.d_enthalpy_flow,
            };
        for (std::size_t row = 0U; row < endpoint_width; ++row) {
            system.add_residual(from_rows_[row], fluxes[row]);
            system.add_residual(to_rows_[row], -fluxes[row]);
            for (std::size_t variable = 0U;
                 variable < derivative_count;
                 ++variable) {
                const double derivative = (*derivatives[row])[variable];
                system.add_jacobian(
                    endpoint_slots_[endpoint_slot_index(
                        0U, row, variable)],
                    derivative);
                system.add_jacobian(
                    endpoint_slots_[endpoint_slot_index(
                        1U, row, variable)],
                    -derivative);
            }
        }
        system.add_residual(
            location_.global_equation_begin,
            evaluation.momentum_residual_pa);
        for (std::size_t variable = 0U;
             variable < derivative_count;
             ++variable) {
            system.add_jacobian(
                momentum_slots_[variable],
                evaluation.d_momentum_residual[variable]);
        }
    }

    [[nodiscard]] bool state_is_valid(
        const core::ModelState& candidate) const noexcept override {
        if (candidate.device_values.size() <= location_.device_value_begin) {
            return false;
        }
        const double value =
            candidate.device_values[location_.device_value_begin];
        return std::isfinite(value) &&
            std::abs(value) <= parameters_.maximum_mass_flow_kg_s;
    }

    void commit_flow_observation() const noexcept override {
        committed_flow_observation_ = latest_flow_observation_;
    }

    [[nodiscard]] const solver::CommittedFlowObservation*
    committed_flow_observation() const noexcept override {
        return committed_flow_observation_.kind ==
                solver::CommittedFlowObservationKind::none
            ? nullptr
            : &committed_flow_observation_;
    }

private:
    static std::size_t required_slot(
        const solver::CscPattern& pattern,
        const std::size_t row,
        const std::size_t column) {
        const std::optional<std::size_t> slot =
            pattern.find_slot(row, column);
        if (!slot.has_value()) {
            throw std::logic_error(
                "single-phase compressible connection sparse entry was not "
                "declared");
        }
        return *slot;
    }

    SinglePhaseCompressibleFlowConnectionParameters parameters_;
    solver::EquationBlockDescriptor descriptor_;
    solver::EquationBlockLocation location_;
    std::array<std::size_t, endpoint_width> from_rows_{};
    std::array<std::size_t, endpoint_width> to_rows_{};
    std::array<std::size_t, derivative_count> columns_{};
    std::array<
        std::size_t,
        2U * endpoint_width * derivative_count> endpoint_slots_{};
    std::array<std::size_t, derivative_count> momentum_slots_{};
    mutable solver::CommittedFlowObservation latest_flow_observation_{};
    mutable solver::CommittedFlowObservation committed_flow_observation_{};
};

}  // namespace

SinglePhaseCompressibleState single_phase_compressible_endpoint_state(
    const SinglePhaseCompressibleFluidEndpoint& endpoint,
    const core::ModelState& state) {
    for (const std::size_t value : endpoint.device_value_indices) {
        if (value >= state.device_values.size()) {
            throw std::invalid_argument(
                "single-phase compressible endpoint coordinate is outside "
                "the state");
        }
    }
    return {
        .pressure_pa =
            state.device_values[endpoint.device_value_indices[0]],
        .specific_enthalpy_j_kg =
            state.device_values[endpoint.device_value_indices[1]],
    };
}

SinglePhaseCompressibleFlowEvaluation
evaluate_single_phase_compressible_flow_connection(
    const SinglePhaseCompressibleFlowConnectionParameters& parameters,
    const core::ModelState& previous,
    const core::ModelState& candidate,
    const double step_s,
    const std::optional<double> regulating_valve_opening) {
    validate_parameters(parameters);
    if (!std::isfinite(step_s) || step_s <= 0.0 ||
        previous.device_values.size() <= parameters.mass_flow_device_value ||
        candidate.device_values.size() <= parameters.mass_flow_device_value) {
        throw std::invalid_argument(
            "single-phase compressible connection state or step is invalid");
    }
    const SinglePhaseCompressibleState from =
        single_phase_compressible_endpoint_state(parameters.from, candidate);
    const SinglePhaseCompressibleState to =
        single_phase_compressible_endpoint_state(parameters.to, candidate);
    const double previous_flow =
        previous.device_values[parameters.mass_flow_device_value];
    const double candidate_flow =
        candidate.device_values[parameters.mass_flow_device_value];
    const double scaled_flow =
        candidate_flow / parameters.upwind_smoothing_mass_flow_kg_s;
    const double direction = std::tanh(scaled_flow);
    const double from_weight = 0.5 * (1.0 + direction);
    const double to_weight = 0.5 * (1.0 - direction);
    const double face_enthalpy =
        from_weight * from.specific_enthalpy_j_kg +
        to_weight * to.specific_enthalpy_j_kg;
    const double d_direction_d_flow =
        (1.0 - direction * direction) /
        parameters.upwind_smoothing_mass_flow_kg_s;
    const double d_face_enthalpy_d_flow =
        0.5 *
        (from.specific_enthalpy_j_kg - to.specific_enthalpy_j_kg) *
        d_direction_d_flow;

    SinglePhaseCompressibleFlowEvaluation result{
        .mass_flow_kg_s = candidate_flow,
        .enthalpy_flow_w = candidate_flow * face_enthalpy,
        .momentum_residual_pa =
            parameters.flow_inertia_pa_s2_kg *
                (candidate_flow - previous_flow) / step_s +
            parameters.linear_resistance_pa_s_kg * candidate_flow -
            (from.pressure_pa - to.pressure_pa),
    };
    result.d_mass_flow[mass_flow] = 1.0;
    result.d_enthalpy_flow[from_enthalpy] =
        candidate_flow * from_weight;
    result.d_enthalpy_flow[to_enthalpy] =
        candidate_flow * to_weight;
    result.d_enthalpy_flow[mass_flow] =
        face_enthalpy + candidate_flow * d_face_enthalpy_d_flow;
    result.d_momentum_residual[from_pressure] = -1.0;
    result.d_momentum_residual[to_pressure] = 1.0;
    result.d_momentum_residual[mass_flow] =
        parameters.flow_inertia_pa_s2_kg / step_s +
        parameters.linear_resistance_pa_s_kg;
    if (parameters.regulating_valve) {
        const auto valve=evaluate_connection_regulating_valve(*parameters.regulating_valve,
            regulating_valve_opening.value_or(parameters.regulating_valve->default_opening));
        const auto da=parameters.from.property_backend->evaluate_requested_with_derivatives(
            {from.pressure_pa,from.specific_enthalpy_j_kg},{thermo::property_quantity_bit(thermo::PropertyQuantity::density)});
        const auto db=parameters.to.property_backend->evaluate_requested_with_derivatives(
            {to.pressure_pa,to.specific_enthalpy_j_kg},{thermo::property_quantity_bit(thermo::PropertyQuantity::density)});
        const auto& a=da.result.state;
        const auto& b=db.result.state;
        if (!(a.density_kg_m3>0.0) || !(b.density_kg_m3>0.0))
            throw std::invalid_argument("compressible valve density is invalid");
        // Symmetric face specific volume preserves reversal continuity. This
        // local-loss law is for single-phase, non-choked throttling, not a
        // critical-flow/nozzle or cavitation correlation.
        const double v=0.5*(1.0/a.density_kg_m3+1.0/b.density_kg_m3);
        const double smooth=std::hypot(candidate_flow,parameters.upwind_smoothing_mass_flow_kg_s);
        const double k=valve.local_loss_coefficient/(2.0*parameters.valve_flow_area_m2*parameters.valve_flow_area_m2);
        const double signed_square=candidate_flow*smooth;
        result.valve_pressure_loss_pa=k*signed_square*v;
        result.momentum_residual_pa+=result.valve_pressure_loss_pa;
        result.d_momentum_residual[from_pressure]-=k*signed_square*0.5*da.derivative_wrt_pressure_at_enthalpy.density_kg_m3/(a.density_kg_m3*a.density_kg_m3);
        result.d_momentum_residual[from_enthalpy]-=k*signed_square*0.5*da.derivative_wrt_enthalpy_at_pressure.density_kg_m3/(a.density_kg_m3*a.density_kg_m3);
        result.d_momentum_residual[to_pressure]-=k*signed_square*0.5*db.derivative_wrt_pressure_at_enthalpy.density_kg_m3/(b.density_kg_m3*b.density_kg_m3);
        result.d_momentum_residual[to_enthalpy]-=k*signed_square*0.5*db.derivative_wrt_enthalpy_at_pressure.density_kg_m3/(b.density_kg_m3*b.density_kg_m3);
        result.d_momentum_residual[mass_flow]+=k*v*(smooth+candidate_flow*candidate_flow/smooth);
    }
    return result;
}

SinglePhaseCompressibleFlowConnectionEquationBlockDefinition::
    SinglePhaseCompressibleFlowConnectionEquationBlockDefinition(
        SinglePhaseCompressibleFlowConnectionParameters parameters)
    : parameters_(std::move(parameters)),
      descriptor_{
          .type_id = "single_phase_compressible_flow_connection_v1",
          .variables = {{
              .id = "mass_flow_kg_s",
              .kind = solver::EquationVariableKind::differential,
              .nominal_scale = parameters_.maximum_mass_flow_kg_s,
              .minimum = -parameters_.maximum_mass_flow_kg_s,
              .maximum = parameters_.maximum_mass_flow_kg_s,
              .snapshot_required = true,
              .unit = "kg/s",
          }},
          .equation_count = 1U,
          .equation_ids = {"momentum_balance"},
      } {
    validate_parameters(parameters_);
    if (parameters_.regulating_valve) {
        const auto& v=*parameters_.regulating_valve;
        descriptor_.inputs.push_back({.id="opening_command",.nominal_scale=1.0,
            .minimum=v.minimum_opening,.maximum=v.maximum_opening,.default_value=v.default_opening,.unit="1"});
    }
}

const solver::EquationBlockDescriptor&
SinglePhaseCompressibleFlowConnectionEquationBlockDefinition::descriptor()
    const noexcept {
    return descriptor_;
}

void SinglePhaseCompressibleFlowConnectionEquationBlockDefinition::
    append_sparsity(
        const solver::EquationBlockLocation location,
        const solver::DofLayout& layout,
        std::vector<solver::SparseEntry>& entries) const {
    if (location.device_value_begin >= layout.device_value_count()) {
        throw std::out_of_range(
            "single-phase compressible connection location is outside the "
            "layout");
    }
    const auto from_columns = endpoint_columns(parameters_.from, layout);
    const auto to_columns = endpoint_columns(parameters_.to, layout);
    const std::array<std::size_t, derivative_count> columns{
        from_columns[0],
        from_columns[1],
        to_columns[0],
        to_columns[1],
        location.global_variable_begin,
    };
    const auto from_rows = endpoint_rows(parameters_.from, layout);
    const auto to_rows = endpoint_rows(parameters_.to, layout);
    for (const std::size_t row : {
             from_rows[0], from_rows[1], to_rows[0], to_rows[1],
             location.global_equation_begin}) {
        for (const std::size_t column : columns) {
            entries.push_back({.row = row, .column = column});
        }
    }
}

std::unique_ptr<solver::CompiledEquationBlock>
SinglePhaseCompressibleFlowConnectionEquationBlockDefinition::compile(
    const solver::EquationBlockLocation location,
    const solver::CscPattern& pattern) const {
    return std::make_unique<
        CompiledSinglePhaseCompressibleFlowConnectionBlock>(
            parameters_, descriptor_, location, pattern);
}

std::shared_ptr<const solver::EquationBlockDefinition>
make_single_phase_compressible_flow_connection_equation_block(
    SinglePhaseCompressibleFlowConnectionParameters parameters) {
    return std::make_shared<
        SinglePhaseCompressibleFlowConnectionEquationBlockDefinition>(
            std::move(parameters));
}

}  // namespace pts::devices
