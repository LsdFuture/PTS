#include "pts/devices/two_phase_flow_connection.hpp"

#include "pts/physics/flow_domain.hpp"
#include "pts/thermo/phase_property_access.hpp"

#include <algorithm>
#include <cmath>
#include <optional>
#include <stdexcept>
#include <utility>

namespace pts::devices {
namespace {

constexpr std::size_t width = 4U;
constexpr std::size_t derivative_count = 9U;

physics::RegulatingValveParameters valve_characteristic(
    const ConnectionRegulatingValveParameters& parameters) {
    return {
        .characteristic = parameters.characteristic,
        .full_open_loss_coefficient =
            parameters.full_open_loss_coefficient,
        .leakage_relative_flow_coefficient =
            parameters.leakage_relative_flow_coefficient,
        .rangeability = parameters.rangeability,
        .table = parameters.table,
    };
}

void validate_endpoint(const TwoPhaseFluidEndpoint& endpoint) {
    if (endpoint.component_id.empty() || !std::isfinite(endpoint.elevation_m) ||
        endpoint.fluid_medium == solver::FluidMedium::unspecified ||
        endpoint.fluid_phase_capability ==
            solver::FluidPhaseCapability::none) {
        throw std::invalid_argument(
            "two-phase fluid endpoint identity or elevation is invalid");
    }
    if (endpoint.kind == TwoPhaseFluidEndpointKind::equation_block) {
        if (endpoint.port_id.empty()) {
            throw std::invalid_argument(
                "two-phase equation-block endpoint requires a port id");
        }
        for (std::size_t left = 0U; left < width; ++left) {
            for (std::size_t right = left + 1U; right < width; ++right) {
                if (endpoint.device_value_indices[left] ==
                        endpoint.device_value_indices[right] ||
                    endpoint.device_equation_indices[left] ==
                        endpoint.device_equation_indices[right]) {
                    throw std::invalid_argument(
                        "two-phase fluid endpoint mapping contains duplicate coordinates");
                }
            }
        }
    } else if (!endpoint.port_id.empty()) {
        throw std::invalid_argument(
            "pipe-segment fluid endpoint may not declare a device port");
    }
}

void validate_parameters(const TwoPhaseFlowConnectionParameters& parameters) {
    validate_endpoint(parameters.from);
    validate_endpoint(parameters.to);
    const double pickup = parameters.inlet_vapor_pickup_fraction;
    if (!(pickup > 0.0 && pickup <= 1.0) ||
        (pickup != 1.0 && (parameters.from.kind != TwoPhaseFluidEndpointKind::network_node ||
         parameters.from.fluid_phase_capability != solver::FluidPhaseCapability::liquid_vapor ||
         parameters.drift_flux.mode != physics::DriftFluxMode::homogeneous))) {
        throw std::invalid_argument("liquid-enriched pickup requires a two-phase pipe inlet, homogeneous transport and a vapor pickup fraction in (0, 1]");
    }
    if ((parameters.from_vessel_port && parameters.from.kind != TwoPhaseFluidEndpointKind::equation_block) ||
        (parameters.to_vessel_port && parameters.to.kind != TwoPhaseFluidEndpointKind::equation_block)) {
        throw std::invalid_argument("level-aware vessel ports require a vessel equation-block endpoint");
    }
    if (parameters.from_vessel_port || parameters.to_vessel_port) {
        if (parameters.drift_flux.mode != physics::DriftFluxMode::homogeneous ||
            parameters.from.fluid_phase_capability != solver::FluidPhaseCapability::liquid_vapor ||
            parameters.to.fluid_phase_capability != solver::FluidPhaseCapability::liquid_vapor) {
            throw std::invalid_argument("open vessel nozzles require homogeneous transport and both-phase-capable endpoints");
        }
        if (parameters.from_vessel_port) physics::validate_vessel_port_geometry(*parameters.from_vessel_port);
        if (parameters.to_vessel_port) physics::validate_vessel_port_geometry(*parameters.to_vessel_port);
    }
    if (!solver::fluid_ports_are_compatible(
            parameters.from.fluid_medium,
            parameters.from.fluid_phase_capability,
            parameters.to.fluid_medium,
            parameters.to.fluid_phase_capability)) {
        throw std::invalid_argument(
            "two-phase fluid-connection endpoints are medium/phase incompatible");
    }
    const physics::FlowPathGeometry& geometry = parameters.geometry;
    if (!std::isfinite(geometry.length_m) || geometry.length_m <= 0.0 ||
        !std::isfinite(geometry.hydraulic_diameter_m) ||
        geometry.hydraulic_diameter_m <= 0.0 ||
        !std::isfinite(geometry.area_m2) || geometry.area_m2 <= 0.0 ||
        !std::isfinite(geometry.roughness_m) || geometry.roughness_m < 0.0 ||
        geometry.roughness_m / geometry.hydraulic_diameter_m > 0.05 ||
        !std::isfinite(geometry.local_loss_coefficient) ||
        geometry.local_loss_coefficient < 0.0 ||
        !std::isfinite(geometry.design_mass_flux_kg_m2_s) ||
        geometry.design_mass_flux_kg_m2_s <= 0.0 ||
        geometry.design_mass_flux_kg_m2_s > physics::maximum_allowed_mass_flux_kg_m2_s ||
        !std::isfinite(geometry.axial_gravity_m_s2) ||
        std::abs(geometry.axial_gravity_m_s2) > 9.80665 * (1.0 + 1.0e-12)) {
        throw std::invalid_argument(
            "two-phase fluid-connection geometry is outside its domain");
    }
    if (parameters.regulating_valve.has_value()) {
        const auto& valve = *parameters.regulating_valve;
        if (!std::isfinite(valve.minimum_opening) ||
            !std::isfinite(valve.maximum_opening) ||
            !std::isfinite(valve.default_opening) ||
            valve.minimum_opening < 0.0 || valve.maximum_opening > 1.0 ||
            valve.minimum_opening >= valve.maximum_opening ||
            valve.default_opening < valve.minimum_opening ||
            valve.default_opening > valve.maximum_opening) {
            throw std::invalid_argument(
                "two-phase connection regulating-valve travel is outside its domain");
        }
        static_cast<void>(physics::evaluate_regulating_valve(
            valve_characteristic(valve), valve.minimum_opening));
        static_cast<void>(physics::evaluate_regulating_valve(
            valve_characteristic(valve), valve.maximum_opening));
        static_cast<void>(physics::evaluate_regulating_valve(
            valve_characteristic(valve), valve.default_opening));
    }
}

std::array<std::size_t, width> endpoint_columns(
    const TwoPhaseFluidEndpoint& endpoint,
    const solver::DofLayout& layout) {
    std::array<std::size_t, width> columns{};
    for (std::size_t variable = 0U; variable < width; ++variable) {
        columns[variable] = endpoint.kind ==
                TwoPhaseFluidEndpointKind::network_node
            ? layout.node_dof(
                  endpoint.node_index,
                  static_cast<solver::NodeVariable>(variable))
            : layout.device_dof(endpoint.device_value_indices[variable]);
    }
    return columns;
}

std::array<std::size_t, width> endpoint_rows(
    const TwoPhaseFluidEndpoint& endpoint,
    const solver::DofLayout& layout) {
    std::array<std::size_t, width> rows{};
    for (std::size_t equation = 0U; equation < width; ++equation) {
        rows[equation] = endpoint.kind ==
                TwoPhaseFluidEndpointKind::network_node
            ? layout.node_row(
                  endpoint.node_index,
                  static_cast<solver::NodeEquation>(equation))
            : layout.device_row(endpoint.device_equation_indices[equation]);
    }
    return rows;
}

std::size_t endpoint_slot_index(
    const std::size_t endpoint,
    const std::size_t row,
    const std::size_t variable) {
    return (endpoint * width + row) * derivative_count + variable;
}

struct EndpointProperties {
    core::NodeState state;
    thermo::PhaseState vapor;
    thermo::PhaseState liquid;
    thermo::SaturationState saturation;
    std::array<double, 4> d_face_pressure{1.0, 0.0, 0.0, 0.0};
    std::array<double, 4> d_face_alpha{0.0, 1.0, 0.0, 0.0};
};

EndpointProperties evaluate_endpoint(
    const TwoPhaseFluidEndpoint& endpoint,
    const core::ModelState& state,
    const solver::EquationBlockAssemblyContext* context,
    const thermo::PhasePropertyBackend& properties,
    const bool saturation_needed,
    const std::optional<physics::VesselPortGeometry>& vessel_port,
    const double vapor_pickup = 1.0) {
    EndpointProperties result{.state = two_phase_fluid_endpoint_state(endpoint, state)};
    if (vessel_port) {
        const auto face = physics::evaluate_vessel_port(*vessel_port, result.state,
            properties.evaluate({thermo::Phase::vapor, result.state.pressure_pa, result.state.vapor_enthalpy_j_kg}),
            properties.evaluate({thermo::Phase::liquid, result.state.pressure_pa, result.state.liquid_enthalpy_j_kg}));
        result.state.pressure_pa = face.port_pressure_pa;
        result.state.void_fraction = face.vapor_area_fraction;
        result.d_face_pressure = face.d_port_pressure;
        result.d_face_alpha = face.d_vapor_area_fraction;
    }
    if (vapor_pickup != 1.0) {
        const double a = result.state.void_fraction;
        const double denominator = (1.0 - a) + vapor_pickup * a;
        result.state.void_fraction = vapor_pickup * a / denominator;
        result.d_face_alpha[1] = (vapor_pickup / denominator) / denominator;
    }
    if (endpoint.kind == TwoPhaseFluidEndpointKind::network_node && context != nullptr) {
        if (endpoint.node_index >= context->node_vapor_properties.size() ||
            endpoint.node_index >= context->node_liquid_properties.size()) {
            throw std::invalid_argument(
                "fluid connection node-property cache has the wrong shape");
        }
        result.vapor = context->node_vapor_properties[endpoint.node_index];
        result.liquid = context->node_liquid_properties[endpoint.node_index];
        if (saturation_needed) {
            if (endpoint.node_index >=
                context->node_saturation_properties.size()) {
                throw std::invalid_argument(
                    "fluid connection saturation cache has the wrong shape");
            }
            result.saturation =
                context->node_saturation_properties[endpoint.node_index];
        }
        return result;
    }
    result.vapor = properties.evaluate({
        thermo::Phase::vapor, result.state.pressure_pa,
        result.state.vapor_enthalpy_j_kg});
    result.liquid = properties.evaluate({
        thermo::Phase::liquid, result.state.pressure_pa,
        result.state.liquid_enthalpy_j_kg});
    if (saturation_needed) {
        result.saturation = properties.evaluate_saturation(result.state.pressure_pa);
    }
    return result;
}

physics::HomogeneousFlowEvaluation evaluate_connection(
    const TwoPhaseFlowConnectionParameters& parameters,
    const core::ModelState& previous,
    const core::ModelState& candidate,
    const double step_s,
    const solver::EquationBlockAssemblyContext* context,
    const thermo::PhasePropertyBackend& properties,
    const std::size_t connection_value_index,
    const std::optional<double> regulating_valve_opening) {
    if (previous.device_values.size() <= connection_value_index ||
        candidate.device_values.size() <= connection_value_index) {
        throw std::invalid_argument(
            "two-phase fluid-connection state has the wrong shape");
    }
    const bool saturation_needed =
        parameters.drift_flux.mode == physics::DriftFluxMode::ishii_harmathy;
    const EndpointProperties from = evaluate_endpoint(
        parameters.from, candidate, context, properties, saturation_needed, parameters.from_vessel_port,
        parameters.inlet_vapor_pickup_fraction);
    const EndpointProperties to = evaluate_endpoint(
        parameters.to, candidate, context, properties, saturation_needed, parameters.to_vessel_port);
    physics::FlowPathGeometry effective_geometry = parameters.geometry;
    if (parameters.regulating_valve.has_value()) {
        const double opening = regulating_valve_opening.value_or(
            parameters.regulating_valve->default_opening);
        effective_geometry.local_loss_coefficient +=
            evaluate_two_phase_connection_regulating_valve(
                *parameters.regulating_valve, opening)
                .local_loss_coefficient;
    }
    auto result = physics::evaluate_homogeneous_flow(
        effective_geometry,
        physics::HomogeneousFlowInput{
            .left = from.state,
            .right = to.state,
            .left_vapor = from.vapor,
            .left_liquid = from.liquid,
            .right_vapor = to.vapor,
            .right_liquid = to.liquid,
            .mass_flow_kg_s = candidate.device_values[connection_value_index],
            .previous_mass_flow_kg_s = previous.device_values[connection_value_index],
            .step_s = step_s,
            .drift_flux = parameters.drift_flux,
            .left_saturation = from.saturation,
            .right_saturation = to.saturation,
        });
    // Chain face derivatives to the existing bulk coordinates. No extra matrix
    // columns, clipping of inventory, or duplicate algebraic phase coordinates.
    if (parameters.from_vessel_port || parameters.to_vessel_port || parameters.inlet_vapor_pickup_fraction != 1.0) {
        for (auto* derivatives : {&result.d_vapor_mass_flow, &result.d_liquid_mass_flow,
                &result.d_vapor_enthalpy_flow, &result.d_liquid_enthalpy_flow,
                &result.d_pressure_loss, &result.d_gravity_pressure, &result.d_momentum_residual}) {
            const auto face_derivatives = *derivatives;
            for (std::size_t side = 0; side < 2; ++side) {
                if (!(side == 0 ? (parameters.from_vessel_port.has_value() || parameters.inlet_vapor_pickup_fraction != 1.0)
                                : parameters.to_vessel_port.has_value())) continue;
                const auto& endpoint = side == 0 ? from : to;
                const std::size_t offset = side * width;
                for (std::size_t column = 0; column < width; ++column)
                    (*derivatives)[offset + column] =
                        face_derivatives[offset] * endpoint.d_face_pressure[column] +
                        face_derivatives[offset + 1] * endpoint.d_face_alpha[column] +
                        (column >= 2 ? face_derivatives[offset + column] : 0.0);
            }
        }
    }
    return result;
}

class CompiledTwoPhaseFlowConnectionBlock final
    : public solver::CompiledEquationBlock {
public:
    CompiledTwoPhaseFlowConnectionBlock(
        TwoPhaseFlowConnectionParameters parameters,
        solver::EquationBlockDescriptor descriptor,
        const solver::EquationBlockLocation location,
        const solver::CscPattern& pattern)
        : parameters_(std::move(parameters)),
          descriptor_(std::move(descriptor)),
          location_(location),
          from_rows_(endpoint_rows(parameters_.from, pattern.layout())),
          to_rows_(endpoint_rows(parameters_.to, pattern.layout())),
          properties_(parameters_.from.phase_property_backend != nullptr
                  ? parameters_.from.phase_property_backend
                  : parameters_.to.phase_property_backend != nullptr
                      ? parameters_.to.phase_property_backend
                      : thermo::default_water_steam_phase_property_backend()) {
        if (parameters_.mass_flow_device_value != location_.device_value_begin) {
            throw std::logic_error(
                "two-phase fluid-connection flow coordinate is misaligned");
        }
        const auto from_columns = endpoint_columns(parameters_.from, pattern.layout());
        const auto to_columns = endpoint_columns(parameters_.to, pattern.layout());
        std::copy(from_columns.begin(), from_columns.end(), columns_.begin());
        std::copy(to_columns.begin(), to_columns.end(), columns_.begin() + width);
        columns_[8] = location_.global_variable_begin;
        for (std::size_t endpoint = 0U; endpoint < 2U; ++endpoint) {
            for (std::size_t row = 0U; row < width; ++row) {
                const std::size_t global_row =
                    endpoint == 0U ? from_rows_[row] : to_rows_[row];
                for (std::size_t variable = 0U; variable < derivative_count;
                     ++variable) {
                    endpoint_slots_[endpoint_slot_index(endpoint, row, variable)] =
                        required_slot(pattern, global_row, columns_[variable]);
                }
            }
        }
        for (std::size_t variable = 0U; variable < derivative_count; ++variable) {
            momentum_slots_[variable] = required_slot(
                pattern, location_.global_equation_begin, columns_[variable]);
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
        if (initial.device_values.size() <= location_.device_value_begin ||
            inputs.size() != descriptor_.inputs.size()) {
            throw std::invalid_argument(
                "two-phase fluid-connection initial shape is invalid");
        }
        if (parameters_.regulating_valve.has_value()) {
            inputs.front() = parameters_.regulating_valve->default_opening;
        }
    }

    [[nodiscard]] bool input_is_valid(
        const std::size_t input,
        const double value) const noexcept override {
        return parameters_.regulating_valve.has_value() && input == 0U &&
            std::isfinite(value) &&
            value >= parameters_.regulating_valve->minimum_opening &&
            value <= parameters_.regulating_valve->maximum_opening;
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
                "two-phase fluid-connection scale context is invalid");
        }
        const core::NodeState from =
            two_phase_fluid_endpoint_state(parameters_.from, previous, parameters_.from_vessel_port);
        const core::NodeState to =
            two_phase_fluid_endpoint_state(parameters_.to, previous, parameters_.to_vessel_port);
        row_scales[location_.global_equation_begin] =
            std::max(std::abs(from.pressure_pa - to.pressure_pa), 1.0e5);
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
                "two-phase fluid connection received the wrong input count");
        }
        const std::optional<double> opening =
            parameters_.regulating_valve.has_value()
            ? std::optional<double>{context.inputs.front()}
            : std::nullopt;
        const physics::HomogeneousFlowEvaluation evaluation = evaluate_connection(
            parameters_, context.previous, context.candidate, context.step_s,
            &context, *properties_, parameters_.mass_flow_device_value,
            opening);
        const core::NodeState from =
            two_phase_fluid_endpoint_state(parameters_.from, context.candidate, parameters_.from_vessel_port);
        const core::NodeState to =
            two_phase_fluid_endpoint_state(parameters_.to, context.candidate, parameters_.to_vessel_port);
        latest_flow_observation_ =
            solver::make_committed_homogeneous_flow_observation(
                evaluation,
                context.candidate.device_values[
                    parameters_.mass_flow_device_value],
                from.pressure_pa,
                to.pressure_pa);
        const std::array<double, width> fluxes{
            evaluation.vapor_mass_flow_kg_s,
            evaluation.liquid_mass_flow_kg_s,
            evaluation.vapor_enthalpy_flow_w,
            evaluation.liquid_enthalpy_flow_w,
        };
        const std::array<const std::array<double, derivative_count>*, width>
            derivatives{
                &evaluation.d_vapor_mass_flow,
                &evaluation.d_liquid_mass_flow,
                &evaluation.d_vapor_enthalpy_flow,
                &evaluation.d_liquid_enthalpy_flow,
            };
        for (std::size_t row = 0U; row < width; ++row) {
            system.add_residual(from_rows_[row], fluxes[row]);
            system.add_residual(to_rows_[row], -fluxes[row]);
            for (std::size_t variable = 0U; variable < derivative_count;
                 ++variable) {
                const double derivative = (*derivatives[row])[variable];
                system.add_jacobian(
                    endpoint_slots_[endpoint_slot_index(0U, row, variable)],
                    derivative);
                system.add_jacobian(
                    endpoint_slots_[endpoint_slot_index(1U, row, variable)],
                    -derivative);
            }
        }
        system.add_residual(
            location_.global_equation_begin, evaluation.momentum_residual_pa);
        for (std::size_t variable = 0U; variable < derivative_count; ++variable) {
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
        const double mass_flow =
            candidate.device_values[location_.device_value_begin];
        return std::isfinite(mass_flow) &&
            std::abs(mass_flow / parameters_.geometry.area_m2) <=
                physics::maximum_allowed_mass_flux_kg_m2_s;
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
        const std::optional<std::size_t> slot = pattern.find_slot(row, column);
        if (!slot.has_value()) {
            throw std::logic_error(
                "two-phase fluid-connection sparse entry was not declared");
        }
        return *slot;
    }

    TwoPhaseFlowConnectionParameters parameters_;
    solver::EquationBlockDescriptor descriptor_;
    solver::EquationBlockLocation location_;
    std::array<std::size_t, width> from_rows_{};
    std::array<std::size_t, width> to_rows_{};
    std::array<std::size_t, derivative_count> columns_{};
    std::array<std::size_t, 2U * width * derivative_count> endpoint_slots_{};
    std::array<std::size_t, derivative_count> momentum_slots_{};
    std::shared_ptr<const thermo::PhasePropertyBackend> properties_;
    mutable solver::CommittedFlowObservation latest_flow_observation_{};
    mutable solver::CommittedFlowObservation committed_flow_observation_{};
};

}  // namespace

core::NodeState two_phase_fluid_endpoint_state(
    const TwoPhaseFluidEndpoint& endpoint,
    const core::ModelState& state,
    const std::optional<physics::VesselPortGeometry>& vessel_port) {
    if (vessel_port) {
        auto bulk = two_phase_fluid_endpoint_state(endpoint, state);
        const auto properties = endpoint.phase_property_backend != nullptr
            ? endpoint.phase_property_backend : thermo::default_water_steam_phase_property_backend();
        const auto face = physics::evaluate_vessel_port(*vessel_port, bulk,
            properties->evaluate({thermo::Phase::vapor, bulk.pressure_pa, bulk.vapor_enthalpy_j_kg}),
            properties->evaluate({thermo::Phase::liquid, bulk.pressure_pa, bulk.liquid_enthalpy_j_kg}));
        bulk.pressure_pa = face.port_pressure_pa;
        bulk.void_fraction = face.vapor_area_fraction;
        return bulk;
    }
    if (endpoint.kind == TwoPhaseFluidEndpointKind::network_node) {
        if (endpoint.node_index >= state.nodes.size()) {
            throw std::invalid_argument(
                "two-phase fluid endpoint node is outside the state");
        }
        return state.nodes[endpoint.node_index];
    }
    for (const std::size_t value : endpoint.device_value_indices) {
        if (value >= state.device_values.size()) {
            throw std::invalid_argument(
                "two-phase fluid endpoint device coordinate is outside the state");
        }
    }
    return {
        .pressure_pa = state.device_values[endpoint.device_value_indices[0]],
        .void_fraction = state.device_values[endpoint.device_value_indices[1]],
        .vapor_enthalpy_j_kg = state.device_values[endpoint.device_value_indices[2]],
        .liquid_enthalpy_j_kg = state.device_values[endpoint.device_value_indices[3]],
    };
}

physics::HomogeneousFlowEvaluation evaluate_two_phase_flow_connection(
    const TwoPhaseFlowConnectionParameters& parameters,
    const core::ModelState& previous,
    const core::ModelState& candidate,
    const double step_s,
    const std::optional<double> regulating_valve_opening) {
    validate_parameters(parameters);
    if (candidate.device_values.size() <= parameters.mass_flow_device_value) {
        throw std::invalid_argument(
            "two-phase fluid connection has no compiled flow coordinate");
    }
    const auto properties = parameters.from.phase_property_backend != nullptr
        ? parameters.from.phase_property_backend
        : parameters.to.phase_property_backend != nullptr
            ? parameters.to.phase_property_backend
            : thermo::default_water_steam_phase_property_backend();
    return evaluate_connection(
        parameters, previous, candidate, step_s, nullptr, *properties,
        parameters.mass_flow_device_value, regulating_valve_opening);
}

physics::RegulatingValveEvaluation
evaluate_two_phase_connection_regulating_valve(
    const ConnectionRegulatingValveParameters& parameters,
    const double opening) {
    return physics::evaluate_regulating_valve(
        valve_characteristic(parameters), opening);
}

TwoPhaseFlowConnectionEquationBlockDefinition::
    TwoPhaseFlowConnectionEquationBlockDefinition(
        TwoPhaseFlowConnectionParameters parameters)
    : parameters_(std::move(parameters)),
      descriptor_{
          .type_id = "two_phase_flow_connection_v1",
          .variables = {{
              .id = "mass_flow_kg_s",
              .kind = solver::EquationVariableKind::differential,
              .nominal_scale = std::max(
                  parameters_.geometry.area_m2 *
                      parameters_.geometry.design_mass_flux_kg_m2_s,
                  1.0e-6),
              .minimum = -parameters_.geometry.area_m2 *
                  physics::maximum_allowed_mass_flux_kg_m2_s,
              .maximum = parameters_.geometry.area_m2 *
                  physics::maximum_allowed_mass_flux_kg_m2_s,
              .snapshot_required = true,
              .unit = "kg/s",
          }},
          .equation_count = 1U,
      } {
    validate_parameters(parameters_);
    if (parameters_.regulating_valve.has_value()) {
        descriptor_.inputs.push_back({
            .id = "opening_command",
            .nominal_scale = 1.0,
            .minimum = parameters_.regulating_valve->minimum_opening,
            .maximum = parameters_.regulating_valve->maximum_opening,
            .default_value = parameters_.regulating_valve->default_opening,
            .unit = "1",
        });
    }
}

const solver::EquationBlockDescriptor&
TwoPhaseFlowConnectionEquationBlockDefinition::descriptor() const noexcept {
    return descriptor_;
}

void TwoPhaseFlowConnectionEquationBlockDefinition::append_sparsity(
    const solver::EquationBlockLocation location,
    const solver::DofLayout& layout,
    std::vector<solver::SparseEntry>& entries) const {
    const auto from_columns = endpoint_columns(parameters_.from, layout);
    const auto to_columns = endpoint_columns(parameters_.to, layout);
    const auto from_rows = endpoint_rows(parameters_.from, layout);
    const auto to_rows = endpoint_rows(parameters_.to, layout);
    std::array<std::size_t, derivative_count> columns{};
    std::copy(from_columns.begin(), from_columns.end(), columns.begin());
    std::copy(to_columns.begin(), to_columns.end(), columns.begin() + width);
    columns[8] = location.global_variable_begin;
    for (const auto& rows : {from_rows, to_rows}) {
        for (const std::size_t row : rows) {
            for (const std::size_t column : columns) {
                entries.push_back({.row = row, .column = column});
            }
        }
    }
    for (const std::size_t column : columns) {
        entries.push_back({
            .row = location.global_equation_begin,
            .column = column,
        });
    }
}

std::unique_ptr<solver::CompiledEquationBlock>
TwoPhaseFlowConnectionEquationBlockDefinition::compile(
    const solver::EquationBlockLocation location,
    const solver::CscPattern& pattern) const {
    return std::make_unique<CompiledTwoPhaseFlowConnectionBlock>(
        parameters_, descriptor_, location, pattern);
}

std::shared_ptr<const solver::EquationBlockDefinition>
make_two_phase_flow_connection_equation_block(
    TwoPhaseFlowConnectionParameters parameters) {
    return std::make_shared<TwoPhaseFlowConnectionEquationBlockDefinition>(
        std::move(parameters));
}

}  // namespace pts::devices
