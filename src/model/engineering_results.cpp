#include "pts/model/engineering_results.hpp"
#include "pts/devices/electrical_machine.hpp"

#include "pts/devices/actuated_valve.hpp"
#include "pts/devices/check_valve.hpp"
#include "pts/devices/centrifugal_pump.hpp"
#include "pts/devices/closed_feedwater_heater.hpp"
#include "pts/devices/deaerator.hpp"
#include "pts/devices/compressible_gas_compressor.hpp"
#include "pts/devices/compressible_gas_turbine.hpp"
#include "pts/devices/condenser_air_removal_device.hpp"
#include "pts/devices/once_through_steam_generator.hpp"
#include "pts/devices/pwr_u_tube_steam_generator.hpp"
#include "pts/devices/shell_and_tube_surface_condenser.hpp"
#include "pts/devices/single_phase_compressible_control_volume.hpp"
#include "pts/devices/single_phase_compressible_flow_connection.hpp"
#include "pts/devices/surge_tank.hpp"
#include "pts/devices/double_inertia_shaft.hpp"
#include "pts/devices/ideal_shaft_connection.hpp"
#include "pts/devices/multi_medium_recuperator.hpp"
#include "pts/devices/moisture_separator_reheater.hpp"
#include "pts/devices/finite_thermal_connection.hpp"
#include "pts/devices/steam_turbine_stage_group.hpp"
#include "pts/devices/thermal_capacitance.hpp"
#include "pts/devices/two_phase_control_volume.hpp"
#include "pts/devices/immersed_reboiler.hpp"
#include "pts/devices/two_phase_flow_connection.hpp"
#include "pts/devices/two_stream_heat_exchanger.hpp"
#include "pts/physics/homogeneous_flow.hpp"
#include "pts/physics/inventory.hpp"
#include "pts/thermo/phase_property_access.hpp"

#include <algorithm>
#include <cmath>
#include <stdexcept>

namespace pts::model {

std::optional<EngineeringNodeMeasurement>
engineering_node_measurement_from_id(const std::string_view id) noexcept {
    if (id == "pressure_pa") return EngineeringNodeMeasurement::pressure_pa;
    if (id == "vapor_volume_fraction") return EngineeringNodeMeasurement::vapor_volume_fraction;
    if (id == "vapor_mass_fraction") return EngineeringNodeMeasurement::vapor_mass_fraction;
    if (id == "vapor_present") return EngineeringNodeMeasurement::vapor_present;
    if (id == "liquid_present") return EngineeringNodeMeasurement::liquid_present;
    if (id == "saturation_temperature_k") return EngineeringNodeMeasurement::saturation_temperature_k;
    if (id == "vapor_temperature_k") return EngineeringNodeMeasurement::vapor_temperature_k;
    if (id == "liquid_temperature_k") return EngineeringNodeMeasurement::liquid_temperature_k;
    if (id == "vapor_superheat_k") return EngineeringNodeMeasurement::vapor_superheat_k;
    if (id == "liquid_subcooling_k") return EngineeringNodeMeasurement::liquid_subcooling_k;
    if (id == "phase_temperature_difference_k") return EngineeringNodeMeasurement::phase_temperature_difference_k;
    if (id == "vapor_density_kg_m3") return EngineeringNodeMeasurement::vapor_density_kg_m3;
    if (id == "liquid_density_kg_m3") return EngineeringNodeMeasurement::liquid_density_kg_m3;
    if (id == "mixture_density_kg_m3") return EngineeringNodeMeasurement::mixture_density_kg_m3;
    if (id == "vapor_mass_kg") return EngineeringNodeMeasurement::vapor_mass_kg;
    if (id == "liquid_mass_kg") return EngineeringNodeMeasurement::liquid_mass_kg;
    if (id == "total_mass_kg") return EngineeringNodeMeasurement::total_mass_kg;
    if (id == "mixture_specific_enthalpy_j_kg") return EngineeringNodeMeasurement::mixture_specific_enthalpy_j_kg;
    return std::nullopt;
}

std::string_view engineering_node_measurement_unit(
    const EngineeringNodeMeasurement measurement) noexcept {
    switch (measurement) {
        case EngineeringNodeMeasurement::pressure_pa:
            return "Pa";
        case EngineeringNodeMeasurement::vapor_volume_fraction:
        case EngineeringNodeMeasurement::vapor_mass_fraction:
        case EngineeringNodeMeasurement::vapor_present:
        case EngineeringNodeMeasurement::liquid_present:
            return "1";
        case EngineeringNodeMeasurement::saturation_temperature_k:
        case EngineeringNodeMeasurement::vapor_temperature_k:
        case EngineeringNodeMeasurement::liquid_temperature_k:
        case EngineeringNodeMeasurement::vapor_superheat_k:
        case EngineeringNodeMeasurement::liquid_subcooling_k:
        case EngineeringNodeMeasurement::phase_temperature_difference_k:
            return "K";
        case EngineeringNodeMeasurement::vapor_density_kg_m3:
        case EngineeringNodeMeasurement::liquid_density_kg_m3:
        case EngineeringNodeMeasurement::mixture_density_kg_m3:
            return "kg/m3";
        case EngineeringNodeMeasurement::vapor_mass_kg:
        case EngineeringNodeMeasurement::liquid_mass_kg:
        case EngineeringNodeMeasurement::total_mass_kg:
            return "kg";
        case EngineeringNodeMeasurement::mixture_specific_enthalpy_j_kg:
            return "J/kg";
    }
    return {};
}

EngineeringNodeResult make_engineering_node_result(
    const core::NodeState& state,
    const double volume_m3,
    const thermo::PhaseState& vapor,
    const thermo::PhaseState& liquid,
    const thermo::SaturationState& saturation) {
    const double alpha = state.void_fraction;
    const double vapor_inventory_density = alpha * vapor.density_kg_m3;
    const double liquid_inventory_density =
        (1.0 - alpha) * liquid.density_kg_m3;
    const double mixture_density =
        vapor_inventory_density + liquid_inventory_density;
    const double vapor_mass = vapor_inventory_density * volume_m3;
    const double liquid_mass = liquid_inventory_density * volume_m3;
    const double total_mass = vapor_mass + liquid_mass;
    return {
        .pressure_pa = state.pressure_pa,
        .vapor_volume_fraction = alpha,
        .vapor_mass_fraction = mixture_density > 0.0
            ? vapor_inventory_density / mixture_density
            : 0.0,
        .vapor_present = alpha > 0.0 ? 1 : 0,
        .liquid_present = alpha < 1.0 ? 1 : 0,
        .saturation_temperature_k = saturation.temperature_k,
        .vapor_temperature_k = vapor.temperature_k,
        .liquid_temperature_k = liquid.temperature_k,
        .vapor_superheat_k = vapor.temperature_k - saturation.temperature_k,
        .liquid_subcooling_k = saturation.temperature_k - liquid.temperature_k,
        .phase_temperature_difference_k = vapor.temperature_k - liquid.temperature_k,
        .vapor_density_kg_m3 = vapor.density_kg_m3,
        .liquid_density_kg_m3 = liquid.density_kg_m3,
        .mixture_density_kg_m3 = mixture_density,
        .vapor_mass_kg = vapor_mass,
        .liquid_mass_kg = liquid_mass,
        .total_mass_kg = total_mass,
        .mixture_specific_enthalpy_j_kg = total_mass > 0.0
            ? (vapor_mass * state.vapor_enthalpy_j_kg +
               liquid_mass * state.liquid_enthalpy_j_kg) / total_mass
            : 0.0,
    };
}

double engineering_node_measurement_value(
    const EngineeringNodeResult& result,
    const EngineeringNodeMeasurement measurement) noexcept {
    switch (measurement) {
        case EngineeringNodeMeasurement::pressure_pa: return result.pressure_pa;
        case EngineeringNodeMeasurement::vapor_volume_fraction: return result.vapor_volume_fraction;
        case EngineeringNodeMeasurement::vapor_mass_fraction: return result.vapor_mass_fraction;
        case EngineeringNodeMeasurement::vapor_present: return static_cast<double>(result.vapor_present);
        case EngineeringNodeMeasurement::liquid_present: return static_cast<double>(result.liquid_present);
        case EngineeringNodeMeasurement::saturation_temperature_k: return result.saturation_temperature_k;
        case EngineeringNodeMeasurement::vapor_temperature_k: return result.vapor_temperature_k;
        case EngineeringNodeMeasurement::liquid_temperature_k: return result.liquid_temperature_k;
        case EngineeringNodeMeasurement::vapor_superheat_k: return result.vapor_superheat_k;
        case EngineeringNodeMeasurement::liquid_subcooling_k: return result.liquid_subcooling_k;
        case EngineeringNodeMeasurement::phase_temperature_difference_k: return result.phase_temperature_difference_k;
        case EngineeringNodeMeasurement::vapor_density_kg_m3: return result.vapor_density_kg_m3;
        case EngineeringNodeMeasurement::liquid_density_kg_m3: return result.liquid_density_kg_m3;
        case EngineeringNodeMeasurement::mixture_density_kg_m3: return result.mixture_density_kg_m3;
        case EngineeringNodeMeasurement::vapor_mass_kg: return result.vapor_mass_kg;
        case EngineeringNodeMeasurement::liquid_mass_kg: return result.liquid_mass_kg;
        case EngineeringNodeMeasurement::total_mass_kg: return result.total_mass_kg;
        case EngineeringNodeMeasurement::mixture_specific_enthalpy_j_kg: return result.mixture_specific_enthalpy_j_kg;
    }
    return 0.0;
}

std::optional<EngineeringFlowMeasurement>
engineering_flow_measurement_from_id(const std::string_view id) noexcept {
#define PTS_FLOW_ID(name) if (id == #name) return EngineeringFlowMeasurement::name
    PTS_FLOW_ID(total_mass_flow_kg_s);
    PTS_FLOW_ID(vapor_mass_flow_kg_s);
    PTS_FLOW_ID(liquid_mass_flow_kg_s);
    PTS_FLOW_ID(mass_flux_kg_m2_s);
    PTS_FLOW_ID(mixture_volumetric_flux_m_s);
    PTS_FLOW_ID(vapor_velocity_m_s);
    PTS_FLOW_ID(liquid_velocity_m_s);
    PTS_FLOW_ID(mixture_density_kg_m3);
    PTS_FLOW_ID(mixture_dynamic_viscosity_pa_s);
    PTS_FLOW_ID(reynolds_number);
    PTS_FLOW_ID(darcy_friction_factor);
    PTS_FLOW_ID(endpoint_pressure_difference_pa);
    PTS_FLOW_ID(friction_local_pressure_loss_pa);
    PTS_FLOW_ID(gravity_pressure_pa);
    PTS_FLOW_ID(outer_cycle_inertia_pressure_pa);
    PTS_FLOW_ID(modeled_pressure_difference_pa);
    PTS_FLOW_ID(outer_momentum_balance_residual_pa);
    PTS_FLOW_ID(distribution_parameter);
    PTS_FLOW_ID(drift_velocity_m_s);
    PTS_FLOW_ID(vapor_enthalpy_flow_w);
    PTS_FLOW_ID(liquid_enthalpy_flow_w);
    PTS_FLOW_ID(compressible_mass_flow_kg_s);
    PTS_FLOW_ID(compressible_upwind_specific_enthalpy_j_kg);
    PTS_FLOW_ID(compressible_enthalpy_flow_w);
    PTS_FLOW_ID(compressible_from_pressure_pa);
    PTS_FLOW_ID(compressible_to_pressure_pa);
    PTS_FLOW_ID(compressible_endpoint_pressure_difference_pa);
    PTS_FLOW_ID(compressible_linear_resistance_pressure_loss_pa);
    PTS_FLOW_ID(compressible_valve_pressure_loss_pa);
    PTS_FLOW_ID(compressible_outer_cycle_inertia_pressure_pa);
    PTS_FLOW_ID(compressible_momentum_balance_residual_pa);
#undef PTS_FLOW_ID
    return std::nullopt;
}

std::string_view engineering_flow_measurement_unit(
    const EngineeringFlowMeasurement measurement) noexcept {
    switch (measurement) {
        case EngineeringFlowMeasurement::total_mass_flow_kg_s:
        case EngineeringFlowMeasurement::vapor_mass_flow_kg_s:
        case EngineeringFlowMeasurement::liquid_mass_flow_kg_s:
        case EngineeringFlowMeasurement::compressible_mass_flow_kg_s:
            return "kg/s";
        case EngineeringFlowMeasurement::mass_flux_kg_m2_s: return "kg/(m2*s)";
        case EngineeringFlowMeasurement::mixture_volumetric_flux_m_s:
        case EngineeringFlowMeasurement::vapor_velocity_m_s:
        case EngineeringFlowMeasurement::liquid_velocity_m_s:
        case EngineeringFlowMeasurement::drift_velocity_m_s:
            return "m/s";
        case EngineeringFlowMeasurement::mixture_density_kg_m3: return "kg/m3";
        case EngineeringFlowMeasurement::mixture_dynamic_viscosity_pa_s: return "Pa*s";
        case EngineeringFlowMeasurement::reynolds_number:
        case EngineeringFlowMeasurement::darcy_friction_factor:
        case EngineeringFlowMeasurement::distribution_parameter:
            return "1";
        case EngineeringFlowMeasurement::endpoint_pressure_difference_pa:
        case EngineeringFlowMeasurement::friction_local_pressure_loss_pa:
        case EngineeringFlowMeasurement::gravity_pressure_pa:
        case EngineeringFlowMeasurement::outer_cycle_inertia_pressure_pa:
        case EngineeringFlowMeasurement::modeled_pressure_difference_pa:
        case EngineeringFlowMeasurement::outer_momentum_balance_residual_pa:
        case EngineeringFlowMeasurement::compressible_from_pressure_pa:
        case EngineeringFlowMeasurement::compressible_to_pressure_pa:
        case EngineeringFlowMeasurement::compressible_endpoint_pressure_difference_pa:
        case EngineeringFlowMeasurement::compressible_linear_resistance_pressure_loss_pa:
        case EngineeringFlowMeasurement::compressible_valve_pressure_loss_pa:
        case EngineeringFlowMeasurement::compressible_outer_cycle_inertia_pressure_pa:
        case EngineeringFlowMeasurement::compressible_momentum_balance_residual_pa:
            return "Pa";
        case EngineeringFlowMeasurement::vapor_enthalpy_flow_w:
        case EngineeringFlowMeasurement::liquid_enthalpy_flow_w:
        case EngineeringFlowMeasurement::compressible_enthalpy_flow_w:
            return "W";
        case EngineeringFlowMeasurement::compressible_upwind_specific_enthalpy_j_kg:
            return "J/kg";
    }
    return {};
}

bool engineering_flow_measurement_supported(
    const solver::CommittedFlowObservationKind kind,
    const EngineeringFlowMeasurement measurement) noexcept {
    const bool compressible = measurement >=
        EngineeringFlowMeasurement::compressible_mass_flow_kg_s;
    return kind == solver::CommittedFlowObservationKind::homogeneous_two_phase
        ? !compressible
        : kind == solver::CommittedFlowObservationKind::single_phase_compressible
            ? compressible
            : false;
}

double engineering_flow_measurement_value(
    const solver::CommittedFlowObservation& value,
    const EngineeringFlowMeasurement measurement) noexcept {
    switch (measurement) {
        case EngineeringFlowMeasurement::total_mass_flow_kg_s: return value.total_mass_flow_kg_s;
        case EngineeringFlowMeasurement::vapor_mass_flow_kg_s: return value.vapor_mass_flow_kg_s;
        case EngineeringFlowMeasurement::liquid_mass_flow_kg_s: return value.liquid_mass_flow_kg_s;
        case EngineeringFlowMeasurement::mass_flux_kg_m2_s: return value.mass_flux_kg_m2_s;
        case EngineeringFlowMeasurement::mixture_volumetric_flux_m_s: return value.mixture_volumetric_flux_m_s;
        case EngineeringFlowMeasurement::vapor_velocity_m_s: return value.vapor_velocity_m_s;
        case EngineeringFlowMeasurement::liquid_velocity_m_s: return value.liquid_velocity_m_s;
        case EngineeringFlowMeasurement::mixture_density_kg_m3: return value.mixture_density_kg_m3;
        case EngineeringFlowMeasurement::mixture_dynamic_viscosity_pa_s: return value.mixture_dynamic_viscosity_pa_s;
        case EngineeringFlowMeasurement::reynolds_number: return value.reynolds_number;
        case EngineeringFlowMeasurement::darcy_friction_factor: return value.darcy_friction_factor;
        case EngineeringFlowMeasurement::endpoint_pressure_difference_pa: return value.from_pressure_pa - value.to_pressure_pa;
        case EngineeringFlowMeasurement::friction_local_pressure_loss_pa: return value.pressure_loss_pa;
        case EngineeringFlowMeasurement::gravity_pressure_pa: return value.gravity_pressure_pa;
        case EngineeringFlowMeasurement::outer_cycle_inertia_pressure_pa: return value.inertia_pressure_pa;
        case EngineeringFlowMeasurement::modeled_pressure_difference_pa: return value.modeled_pressure_difference_pa;
        case EngineeringFlowMeasurement::outer_momentum_balance_residual_pa: return value.momentum_balance_residual_pa;
        case EngineeringFlowMeasurement::distribution_parameter: return value.distribution_parameter;
        case EngineeringFlowMeasurement::drift_velocity_m_s: return value.drift_velocity_m_s;
        case EngineeringFlowMeasurement::vapor_enthalpy_flow_w: return value.vapor_enthalpy_flow_w;
        case EngineeringFlowMeasurement::liquid_enthalpy_flow_w: return value.liquid_enthalpy_flow_w;
        case EngineeringFlowMeasurement::compressible_mass_flow_kg_s: return value.total_mass_flow_kg_s;
        case EngineeringFlowMeasurement::compressible_upwind_specific_enthalpy_j_kg: return value.upwind_specific_enthalpy_j_kg;
        case EngineeringFlowMeasurement::compressible_enthalpy_flow_w: return value.enthalpy_flow_w;
        case EngineeringFlowMeasurement::compressible_from_pressure_pa: return value.from_pressure_pa;
        case EngineeringFlowMeasurement::compressible_to_pressure_pa: return value.to_pressure_pa;
        case EngineeringFlowMeasurement::compressible_endpoint_pressure_difference_pa: return value.from_pressure_pa - value.to_pressure_pa;
        case EngineeringFlowMeasurement::compressible_linear_resistance_pressure_loss_pa: return value.resistance_pressure_loss_pa-value.valve_pressure_loss_pa;
        case EngineeringFlowMeasurement::compressible_valve_pressure_loss_pa: return value.valve_pressure_loss_pa;
        case EngineeringFlowMeasurement::compressible_outer_cycle_inertia_pressure_pa: return value.inertia_pressure_pa;
        case EngineeringFlowMeasurement::compressible_momentum_balance_residual_pa: return value.momentum_balance_residual_pa;
    }
    return 0.0;
}

double engineering_flow_measurement_value(
    const EngineeringFlowResult& value,
    const EngineeringFlowMeasurement measurement) noexcept {
    solver::CommittedFlowObservation observation{
        .kind = solver::CommittedFlowObservationKind::homogeneous_two_phase,
        .total_mass_flow_kg_s = value.total_mass_flow_kg_s,
        .vapor_mass_flow_kg_s = value.vapor_mass_flow_kg_s,
        .liquid_mass_flow_kg_s = value.liquid_mass_flow_kg_s,
        .vapor_enthalpy_flow_w = value.vapor_enthalpy_flow_w,
        .liquid_enthalpy_flow_w = value.liquid_enthalpy_flow_w,
        .mass_flux_kg_m2_s = value.mass_flux_kg_m2_s,
        .mixture_volumetric_flux_m_s = value.mixture_volumetric_flux_m_s,
        .vapor_velocity_m_s = value.vapor_velocity_m_s,
        .liquid_velocity_m_s = value.liquid_velocity_m_s,
        .mixture_density_kg_m3 = value.mixture_density_kg_m3,
        .mixture_dynamic_viscosity_pa_s = value.mixture_dynamic_viscosity_pa_s,
        .reynolds_number = value.reynolds_number,
        .darcy_friction_factor = value.darcy_friction_factor,
        .pressure_loss_pa = value.friction_local_pressure_loss_pa,
        .gravity_pressure_pa = value.gravity_pressure_pa,
        .distribution_parameter = value.distribution_parameter,
        .drift_velocity_m_s = value.drift_velocity_m_s,
        .from_pressure_pa = value.endpoint_pressure_difference_pa,
        .inertia_pressure_pa = value.outer_cycle_inertia_pressure_pa,
        .modeled_pressure_difference_pa = value.modeled_pressure_difference_pa,
        .momentum_balance_residual_pa =
            value.outer_momentum_balance_residual_pa,
    };
    return engineering_flow_measurement_value(observation, measurement);
}

double engineering_flow_measurement_value(
    const EngineeringDeviceResult& value,
    const EngineeringFlowMeasurement measurement) noexcept {
    if (value.kind == EngineeringDeviceKind::single_phase_compressible_flow_connection) {
        switch (measurement) {
            case EngineeringFlowMeasurement::compressible_mass_flow_kg_s: return value.compressible_mass_flow_kg_s;
            case EngineeringFlowMeasurement::compressible_upwind_specific_enthalpy_j_kg: return value.compressible_upwind_specific_enthalpy_j_kg;
            case EngineeringFlowMeasurement::compressible_enthalpy_flow_w: return value.compressible_enthalpy_flow_w;
            case EngineeringFlowMeasurement::compressible_from_pressure_pa: return value.compressible_from_pressure_pa;
            case EngineeringFlowMeasurement::compressible_to_pressure_pa: return value.compressible_to_pressure_pa;
            case EngineeringFlowMeasurement::compressible_endpoint_pressure_difference_pa: return value.compressible_endpoint_pressure_difference_pa;
            case EngineeringFlowMeasurement::compressible_linear_resistance_pressure_loss_pa: return value.compressible_linear_resistance_pressure_loss_pa;
            case EngineeringFlowMeasurement::compressible_valve_pressure_loss_pa: return value.compressible_valve_pressure_loss_pa;
            case EngineeringFlowMeasurement::compressible_outer_cycle_inertia_pressure_pa: return value.compressible_outer_cycle_inertia_pressure_pa;
            case EngineeringFlowMeasurement::compressible_momentum_balance_residual_pa: return value.compressible_momentum_balance_residual_pa;
            default: return 0.0;
        }
    }
    EngineeringFlowResult flow{
        .total_mass_flow_kg_s = value.total_mass_flow_kg_s,
        .vapor_mass_flow_kg_s = value.vapor_mass_flow_kg_s,
        .liquid_mass_flow_kg_s = value.liquid_mass_flow_kg_s,
        .mass_flux_kg_m2_s = value.mass_flux_kg_m2_s,
        .mixture_volumetric_flux_m_s = value.mixture_volumetric_flux_m_s,
        .vapor_velocity_m_s = value.vapor_velocity_m_s,
        .liquid_velocity_m_s = value.liquid_velocity_m_s,
        .mixture_density_kg_m3 = value.mixture_density_kg_m3,
        .mixture_dynamic_viscosity_pa_s = value.mixture_dynamic_viscosity_pa_s,
        .reynolds_number = value.reynolds_number,
        .darcy_friction_factor = value.darcy_friction_factor,
        .endpoint_pressure_difference_pa = value.endpoint_pressure_difference_pa,
        .friction_local_pressure_loss_pa = value.friction_local_pressure_loss_pa,
        .gravity_pressure_pa = value.gravity_pressure_pa,
        .outer_cycle_inertia_pressure_pa = value.outer_cycle_inertia_pressure_pa,
        .modeled_pressure_difference_pa = value.modeled_pressure_difference_pa,
        .outer_momentum_balance_residual_pa = value.outer_momentum_balance_residual_pa,
        .distribution_parameter = value.distribution_parameter,
        .drift_velocity_m_s = value.drift_velocity_m_s,
        .vapor_enthalpy_flow_w = value.vapor_enthalpy_flow_w,
        .liquid_enthalpy_flow_w = value.liquid_enthalpy_flow_w,
    };
    return engineering_flow_measurement_value(flow, measurement);
}

EngineeringResultEvaluator::EngineeringResultEvaluator(
    const solver::BasicNetworkModel& model)
    : model_(&model),
      vapor_properties_(model.nodes.size()),
      liquid_properties_(model.nodes.size()),
      saturation_properties_(model.nodes.size()) {
    if (model.node_phase_property_backends.empty()) {
        node_phase_property_backends_.assign(
            model.nodes.size(),
            thermo::default_water_steam_phase_property_backend());
    } else {
        node_phase_property_backends_ = model.node_phase_property_backends;
    }
    frame_.nodes.resize(model.nodes.size());
    frame_.flows.resize(model.flows.size());
    frame_.walls.resize(model.heat_walls.size());
    frame_.devices.resize(model.equation_blocks.size());
}

const EngineeringResultFrame& EngineeringResultEvaluator::evaluate(
    const core::ModelState& current,
    const core::ModelState& previous,
    const double outer_step_s,
    const std::span<const double> equation_block_inputs,
    const std::span<const solver::ThermalObservation> thermal_observations) {
    std::size_t expected_input_count = 0U;
    if (model_ != nullptr) {
        for (const auto& block : model_->equation_blocks) {
            expected_input_count += block->descriptor().inputs.size();
        }
    }
    if (model_ == nullptr || current.nodes.size() != model_->nodes.size() ||
        current.flows.size() != model_->flows.size() ||
        current.walls.size() != model_->heat_walls.size() ||
        current.device_values.size() !=
            solver::equation_block_value_count(model_->equation_blocks) ||
        previous.nodes.size() != current.nodes.size() ||
        previous.flows.size() != current.flows.size() ||
        previous.walls.size() != current.walls.size() ||
        previous.device_values.size() != current.device_values.size() ||
        (!equation_block_inputs.empty() &&
         equation_block_inputs.size() != expected_input_count) ||
        !std::isfinite(outer_step_s) || outer_step_s <= 0.0) {
        throw std::invalid_argument(
            "engineering-result state shape or outer step is invalid");
    }

    for (std::size_t node = 0; node < current.nodes.size(); ++node) {
        const core::NodeState& state = current.nodes[node];
        const auto& properties = *node_phase_property_backends_[node];
        vapor_properties_[node] = properties.evaluate({
            thermo::Phase::vapor,
            state.pressure_pa,
            state.vapor_enthalpy_j_kg,
        });
        liquid_properties_[node] = properties.evaluate({
            thermo::Phase::liquid,
            state.pressure_pa,
            state.liquid_enthalpy_j_kg,
        });
        saturation_properties_[node] =
            properties.evaluate_saturation(state.pressure_pa);
        frame_.nodes[node] = make_engineering_node_result(
            state,
            model_->nodes[node].volume_m3,
            vapor_properties_[node],
            liquid_properties_[node],
            saturation_properties_[node]);
    }

    for (std::size_t flow = 0; flow < current.flows.size(); ++flow) {
        solver::FlowPathModel path = model_->flows[flow];
        std::size_t device_value = 0U;
        for (const auto& block : model_->equation_blocks) {
            const auto* definition = dynamic_cast<
                const devices::ActuatedValveEquationBlockDefinition*>(block.get());
            if (definition != nullptr && definition->parameters().flow_index == flow) {
                const devices::ActuatedValveParameters& parameters =
                    definition->parameters();
                const physics::RegulatingValveParameters valve_parameters{
                    .characteristic = parameters.characteristic,
                    .full_open_loss_coefficient =
                        parameters.full_open_loss_coefficient,
                    .leakage_relative_flow_coefficient =
                        parameters.leakage_relative_flow_coefficient,
                    .rangeability = parameters.rangeability,
                    .table = parameters.table,
                };
                path.geometry.local_loss_coefficient +=
                    physics::evaluate_regulating_valve(
                        valve_parameters,
                        current.device_values[device_value])
                        .local_loss_coefficient;
            } else if (const auto* check_valve = dynamic_cast<
                           const devices::CheckValveEquationBlockDefinition*>(
                               block.get());
                       check_valve != nullptr &&
                       check_valve->parameters().flow_index == flow) {
                // A discrete valve mode is fixed for the complete outer cycle
                // and changes only after convergence. The flow diagnostics must
                // therefore use the pre-cycle mode that produced this flow.
                path.geometry.local_loss_coefficient +=
                    devices::evaluate_check_valve(
                        check_valve->parameters(), previous, device_value)
                        .local_loss_coefficient;
            }
            device_value += block->descriptor().variables.size();
        }
        const std::size_t left = path.connection.from_node;
        const std::size_t right = path.connection.to_node;
        const physics::HomogeneousFlowEvaluation value =
            physics::evaluate_homogeneous_flow(path.geometry, {
                .left = current.nodes[left],
                .right = current.nodes[right],
                .left_vapor = vapor_properties_[left],
                .left_liquid = liquid_properties_[left],
                .right_vapor = vapor_properties_[right],
                .right_liquid = liquid_properties_[right],
                .mass_flow_kg_s = current.flows[flow].mass_flow_kg_s,
                .previous_mass_flow_kg_s = previous.flows[flow].mass_flow_kg_s,
                .step_s = outer_step_s,
                .drift_flux = model_->drift_flux,
                .left_saturation = saturation_properties_[left],
                .right_saturation = saturation_properties_[right],
            });
        const double endpoint_pressure_difference =
            current.nodes[left].pressure_pa - current.nodes[right].pressure_pa;
        const double modeled_pressure_difference = value.pressure_loss_pa +
            value.gravity_pressure_pa + value.inertia_pressure_pa;
        frame_.flows[flow] = {
            .total_mass_flow_kg_s = current.flows[flow].mass_flow_kg_s,
            .vapor_mass_flow_kg_s = value.vapor_mass_flow_kg_s,
            .liquid_mass_flow_kg_s = value.liquid_mass_flow_kg_s,
            .mass_flux_kg_m2_s = value.mass_flux_kg_m2_s,
            .mixture_volumetric_flux_m_s = value.mixture_volumetric_flux_m_s,
            .vapor_velocity_m_s = value.vapor_velocity_m_s,
            .liquid_velocity_m_s = value.liquid_velocity_m_s,
            .mixture_density_kg_m3 = value.mixture_density_kg_m3,
            .mixture_dynamic_viscosity_pa_s =
                value.mixture_dynamic_viscosity_pa_s,
            .reynolds_number = value.reynolds_number,
            .darcy_friction_factor = value.darcy_friction_factor,
            .endpoint_pressure_difference_pa = endpoint_pressure_difference,
            .friction_local_pressure_loss_pa = value.pressure_loss_pa,
            .gravity_pressure_pa = value.gravity_pressure_pa,
            .outer_cycle_inertia_pressure_pa = value.inertia_pressure_pa,
            .modeled_pressure_difference_pa = modeled_pressure_difference,
            .outer_momentum_balance_residual_pa =
                modeled_pressure_difference - endpoint_pressure_difference,
            .distribution_parameter = value.distribution_parameter,
            .drift_velocity_m_s = value.drift_velocity_m_s,
            .vapor_enthalpy_flow_w = value.vapor_enthalpy_flow_w,
            .liquid_enthalpy_flow_w = value.liquid_enthalpy_flow_w,
        };
    }

    for (std::size_t wall = 0; wall < current.walls.size(); ++wall) {
        const solver::BasicHeatWallModel& wall_model = model_->heat_walls[wall];
        const std::size_t node = wall_model.node_index;
        const double alpha = current.nodes[node].void_fraction;
        const double temperature = current.walls[wall].temperature_k;
        const double vapor_heat = alpha *
            wall_model.parameters.vapor_conductance_w_k *
            (temperature - vapor_properties_[node].temperature_k);
        const double liquid_heat = (1.0 - alpha) *
            wall_model.parameters.liquid_conductance_w_k *
            (temperature - liquid_properties_[node].temperature_k);
        frame_.walls[wall] = {
            .temperature_k = temperature,
            .wall_to_vapor_heat_w = vapor_heat,
            .wall_to_liquid_heat_w = liquid_heat,
            .wall_to_fluid_heat_w = vapor_heat + liquid_heat,
            .stored_thermal_energy_j =
                wall_model.parameters.heat_capacity_j_k * temperature,
        };
    }
    std::size_t device_value = 0U;
    std::size_t device_input = 0U;
    for (std::size_t block = 0; block < model_->equation_blocks.size(); ++block) {
        const auto* definition = dynamic_cast<
            const devices::ActuatedValveEquationBlockDefinition*>(
                model_->equation_blocks[block].get());
        if (model_->equation_blocks[block]->descriptor().type_id=="reactor_point_kinetics_v1" ||
            model_->equation_blocks[block]->descriptor().type_id=="heat_pipe_v1") {
            const auto count=model_->equation_blocks[block]->descriptor().variables.size();
            frame_.devices[block]={.kind=EngineeringDeviceKind::lumped_thermal,
                .lumped_state=std::vector<double>(current.device_values.begin()+device_value,current.device_values.begin()+device_value+count)};
        } else if (definition != nullptr) {
            const devices::ActuatedValveParameters& parameters =
                definition->parameters();
            const physics::RegulatingValveEvaluation value =
                physics::evaluate_regulating_valve(
                    {
                        .characteristic = parameters.characteristic,
                        .full_open_loss_coefficient =
                            parameters.full_open_loss_coefficient,
                        .leakage_relative_flow_coefficient =
                            parameters.leakage_relative_flow_coefficient,
                        .rangeability = parameters.rangeability,
                        .table = parameters.table,
                    },
                    current.device_values[device_value]);
            frame_.devices[block] = {
                .kind = EngineeringDeviceKind::actuated_regulating_valve,
                .opening = value.opening,
                .inherent_relative_flow_coefficient =
                    value.inherent_relative_flow_coefficient,
                .effective_relative_flow_coefficient =
                    value.effective_relative_flow_coefficient,
                .local_loss_coefficient = value.local_loss_coefficient,
                .leakage_limited = value.leakage_limited ? 1 : 0,
            };
        } else if (const auto* check_valve = dynamic_cast<
                       const devices::CheckValveEquationBlockDefinition*>(
                           model_->equation_blocks[block].get())) {
            const devices::CheckValveEvaluation value =
                devices::evaluate_check_valve(
                    check_valve->parameters(), current, device_value);
            frame_.devices[block] = {
                .kind = EngineeringDeviceKind::check_valve,
                .local_loss_coefficient = value.local_loss_coefficient,
                .check_valve_open = value.is_open ? 1 : 0,
                .switch_count = value.switch_count,
                .active_relative_flow_coefficient =
                    value.active_relative_flow_coefficient,
                .opening_differential_pressure_pa =
                    check_valve->parameters()
                        .opening_differential_pressure_pa,
                .closing_differential_pressure_pa =
                    check_valve->parameters()
                        .closing_differential_pressure_pa,
                .water_hammer_pressure_pa =
                    value.water_hammer_pressure_pa,
                .estimated_upstream_peak_pressure_pa =
                    value.estimated_upstream_peak_pressure_pa,
                .estimated_downstream_minimum_pressure_pa =
                    value.estimated_downstream_minimum_pressure_pa,
                .closure_reverse_velocity_m_s =
                    check_valve->parameters()
                        .closure_reverse_velocity_m_s,
                .endpoint_pressure_difference_pa =
                    value.endpoint_pressure_difference_pa,
            };
        } else if (const auto* shaft = dynamic_cast<
                       const devices::DoubleInertiaShaftEquationBlockDefinition*>(
                           model_->equation_blocks[block].get())) {
            constexpr double radians_per_minute_to_rpm =
                60.0 / (2.0 * 3.14159265358979323846);
            const devices::DoubleInertiaShaftParameters& parameters =
                shaft->parameters();
            const double driver = current.device_values[device_value];
            const double load = current.device_values[device_value + 1U];
            const double angle = current.device_values[device_value + 2U];
            const double driver_brake_reaction =
                current.device_values[device_value + 3U];
            const double load_brake_reaction =
                current.device_values[device_value + 4U];
            const double brake_command =
                current.device_values[device_value + 5U];
            const bool brake_locked =
                current.device_values[device_value + 6U] == 1.0;
            const double difference = driver - load;
            const double torque =
                parameters.torsional_stiffness_nm_rad * angle +
                parameters.torsional_damping_nm_s_rad * difference;
            frame_.devices[block] = {
                .kind = EngineeringDeviceKind::double_inertia_torsional_shaft,
                .driver_speed_rad_s = driver,
                .load_speed_rad_s = load,
                .driver_speed_rpm = driver * radians_per_minute_to_rpm,
                .load_speed_rpm = load * radians_per_minute_to_rpm,
                .relative_angle_rad = angle,
                .speed_difference_rad_s = difference,
                .transmitted_torque_nm = torque,
                .elastic_energy_j =
                    0.5 * parameters.torsional_stiffness_nm_rad * angle * angle,
                .damping_loss_w =
                    parameters.torsional_damping_nm_s_rad * difference * difference,
                .driver_side_transmitted_power_w = torque * driver,
                .load_side_transmitted_power_w = torque * load,
                .brake_commanded = brake_command >= 0.5 ? 1 : 0,
                .brake_locked = brake_locked ? 1 : 0,
                .brake_engagement_speed_rpm =
                    parameters.brake_engagement_speed_rad_s *
                    radians_per_minute_to_rpm,
                .maximum_brake_torque_nm =
                    parameters.maximum_brake_torque_nm,
                .driver_brake_reaction_torque_nm = driver_brake_reaction,
                .load_brake_reaction_torque_nm = load_brake_reaction,
                .brake_reaction_power_w =
                    driver_brake_reaction * driver +
                    load_brake_reaction * load,
            };
            if (parameters.resistive_generator) {
                const auto& g=*parameters.resistive_generator;
                const auto value=devices::evaluate_resistive_generator(g,load,
                    equation_block_inputs.empty()?g.load_resistance_ohm:equation_block_inputs[device_input+3U]);
                frame_.devices[block].has_resistive_generator=true;
                frame_.devices[block].generator_electrical={value.emf_v,value.voltage_v,value.current_a,
                    value.electrical_power_w,value.copper_loss_w,value.mechanical_power_w,value.torque_nm,
                    value.load_resistance_ohm,value.power_balance_w};
            }
        } else if (const auto* machine = dynamic_cast<const devices::ElectricalMachineEquationBlockDefinition*>(model_->equation_blocks[block].get())) {
            const auto& d=machine->descriptor();
            const double command=equation_block_inputs.empty()?d.inputs[0].default_value:equation_block_inputs[device_input];
            frame_.devices[block].kind=EngineeringDeviceKind::electrical_machine;
            frame_.devices[block].electrical_machine=devices::evaluate_electrical_machine(
                machine->parameters(),current.device_values[device_value],command).measurements;
        } else if (const auto* connection = dynamic_cast<
                       const devices::IdealShaftConnectionEquationBlockDefinition*>(
                           model_->equation_blocks[block].get())) {
            const devices::IdealShaftConnectionParameters& parameters =
                connection->parameters();
            const double from =
                current.device_values[parameters.from_speed_device_value];
            const double to =
                current.device_values[parameters.to_speed_device_value];
            const double torque = current.device_values[device_value];
            frame_.devices[block] = {
                .kind = EngineeringDeviceKind::ideal_shaft_connection,
                .transmitted_torque_nm = torque,
                .from_speed_rad_s = from,
                .to_speed_rad_s = to,
                .speed_mismatch_rad_s = from - to,
                .from_equation_torque_nm = torque,
                .to_equation_torque_nm = -torque,
                .from_side_power_w = torque * from,
                .to_side_power_w = torque * to,
                .connection_power_balance_w = torque * (from - to),
            };
        } else if (const auto* compressible_volume = dynamic_cast<const devices::
                       SinglePhaseCompressibleControlVolumeEquationBlockDefinition*>(
                           model_->equation_blocks[block].get())) {
            const devices::SinglePhaseCompressibleState previous_state{
                .pressure_pa = previous.device_values[device_value],
                .specific_enthalpy_j_kg =
                    previous.device_values[device_value + 1U],
            };
            const devices::SinglePhaseCompressibleState current_state{
                .pressure_pa = current.device_values[device_value],
                .specific_enthalpy_j_kg =
                    current.device_values[device_value + 1U],
            };
            const double input_power_w = equation_block_inputs.empty() || compressible_volume->descriptor().inputs.empty()
                ? 0.0
                : equation_block_inputs[device_input];
            const auto& parameters = compressible_volume->parameters();
            const bool structured_heater =
                devices::electric_heater_has_independent_structure(parameters);
            const double useful_electrical_power_w = input_power_w *
                parameters.input_heat_efficiency;
            double heat_to_fluid_w = useful_electrical_power_w;
            double structure_temperature_k = 0.0;
            double structure_stored_thermal_energy_j = 0.0;
            double structure_energy_storage_rate_w = 0.0;
            double thermal_balance_residual_w = 0.0;
            double structure_heat_input_w=0.0;
            double characteristic_mass_flow_kg_s = 0.0;
            double conductance_multiplier = 1.0;
            double actual_conductance_w_k =
                parameters.structure_to_fluid_conductance_w_k;
            double reynolds_number = 0.0;
            double prandtl_number = 0.0;
            double nusselt_number = 0.0;
            if (structured_heater) {
                std::optional<double> characteristic_flow;
                if (!model_->
                        equation_block_characteristic_mass_flow_device_values
                            .empty()) {
                    const auto coordinate = model_->
                        equation_block_characteristic_mass_flow_device_values
                            .at(block);
                    if (coordinate.has_value()) {
                        characteristic_flow =
                            previous.device_values.at(*coordinate);
                    }
                }
                const auto thermal =
                    devices::evaluate_electric_heater_thermal_storage(
                        parameters, previous_state, current_state,
                        previous.device_values[device_value + 2U],
                        current.device_values[device_value + 2U],
                        outer_step_s, input_power_w, characteristic_flow);
                heat_to_fluid_w = thermal.structure_to_fluid_heat_w;
                structure_temperature_k = thermal.structure_temperature_k;
                structure_stored_thermal_energy_j =
                    thermal.structure_stored_thermal_energy_j;
                structure_energy_storage_rate_w =
                    thermal.structure_energy_storage_rate_w;
                thermal_balance_residual_w = thermal.residuals[2U];
                characteristic_mass_flow_kg_s =
                    thermal.characteristic_mass_flow_kg_s;
                conductance_multiplier =
                    thermal.heat_transfer_conductance_multiplier;
                actual_conductance_w_k =
                    thermal.actual_structure_to_fluid_conductance_w_k;
                reynolds_number = thermal.reynolds_number;
                prandtl_number = thermal.prandtl_number;
                nusselt_number = thermal.nusselt_number;
                for (const auto& observed : thermal_observations) {
                    if (observed.block_index != block || observed.interval_s <= 0.0) continue;
                    heat_to_fluid_w = observed.heat_to_fluid_w;
                    structure_energy_storage_rate_w = observed.structure_storage_rate_w;
                    thermal_balance_residual_w = observed.balance_residual_w;
                    characteristic_mass_flow_kg_s = observed.characteristic_mass_flow_kg_s;
                    conductance_multiplier = observed.conductance_multiplier;
                    actual_conductance_w_k = observed.conductance_w_k;
                    reynolds_number = observed.reynolds_number;
                    prandtl_number = observed.prandtl_number;
                    nusselt_number = observed.nusselt_number;
                    break;
                }
            }
            const devices::SinglePhaseCompressibleStorageEvaluation storage =
                devices::evaluate_single_phase_compressible_storage(
                    parameters, previous_state, current_state,
                    outer_step_s, heat_to_fluid_w);
            const thermo::PropertyResult properties =
                compressible_volume->parameters().property_backend->evaluate({
                    .pressure_pa = current_state.pressure_pa,
                    .specific_enthalpy_j_kg =
                        current_state.specific_enthalpy_j_kg,
                });
            if(parameters.component_type_id=="single_phase_heat_receiver_v1") {
                for(std::size_t link=0;link<model_->equation_blocks.size();++link) {
                    const auto* thermal=dynamic_cast<const devices::FiniteThermalConnectionEquationBlockDefinition*>(model_->equation_blocks[link].get());
                    if(!thermal) continue;
                    const auto& t=thermal->parameters();
                    double heat=current.device_values[t.heat_flow_device_value];
                    for(const auto& observed:thermal_observations)
                        if(observed.block_index==link && observed.interval_s>0.0) {heat=observed.connection_heat_flow_w;break;}
                    if(t.to.energy_equation_index==device_value+2) structure_heat_input_w+=heat;
                    if(t.from.energy_equation_index==device_value+2) structure_heat_input_w-=heat;
                }
                thermal_balance_residual_w-=structure_heat_input_w;
            }
            frame_.devices[block] = {
                .kind = parameters.component_type_id == "single_phase_heat_receiver_v1" ? EngineeringDeviceKind::single_phase_heat_receiver : parameters.component_type_id == "electric_heater_v1"
                    ? EngineeringDeviceKind::electric_heater
                    : EngineeringDeviceKind::
                          single_phase_compressible_control_volume,
                .compressible_pressure_pa = current_state.pressure_pa,
                .compressible_specific_enthalpy_j_kg =
                    current_state.specific_enthalpy_j_kg,
                .compressible_temperature_k = properties.temperature_k,
                .compressible_density_kg_m3 = properties.density_kg_m3,
                .compressible_specific_internal_energy_j_kg =
                    properties.specific_internal_energy_j_kg,
                .compressible_stored_mass_kg = storage.stored_mass_kg,
                .compressible_stored_internal_energy_j =
                    storage.stored_internal_energy_j,
                .compressible_external_heat_w = input_power_w,
                .compressible_mass_storage_rate_kg_s = storage.residuals[0],
                .compressible_internal_energy_storage_rate_w =
                    storage.residuals[1] + heat_to_fluid_w,
                .electric_heater_useful_electrical_power_w =
                    useful_electrical_power_w,
                .electric_heater_structure_temperature_k =
                    structure_temperature_k,
                .electric_heater_structure_heat_capacity_j_k =
                    parameters.structure_heat_capacity_j_k,
                .electric_heater_structure_to_fluid_conductance_w_k =
                    parameters.structure_to_fluid_conductance_w_k,
                .electric_heater_characteristic_mass_flow_kg_s =
                    characteristic_mass_flow_kg_s,
                .electric_heater_heat_transfer_conductance_multiplier =
                    conductance_multiplier,
                .electric_heater_actual_structure_to_fluid_conductance_w_k =
                    actual_conductance_w_k,
                .electric_heater_reynolds_number = reynolds_number,
                .electric_heater_prandtl_number = prandtl_number,
                .electric_heater_nusselt_number = nusselt_number,
                .electric_heater_structure_to_fluid_heat_w = heat_to_fluid_w,
                .electric_heater_structure_stored_thermal_energy_j =
                    structure_stored_thermal_energy_j,
                .electric_heater_structure_energy_storage_rate_w =
                    structure_energy_storage_rate_w,
                .electric_heater_thermal_balance_residual_w =
                    thermal_balance_residual_w,
                .heat_receiver_structure_heat_input_w=structure_heat_input_w,
            };
        } else if (const auto* compressible_connection = dynamic_cast<const devices::
                       SinglePhaseCompressibleFlowConnectionEquationBlockDefinition*>(
                           model_->equation_blocks[block].get())) {
            const devices::SinglePhaseCompressibleFlowConnectionParameters&
                parameters = compressible_connection->parameters();
            const devices::SinglePhaseCompressibleFlowEvaluation value =
                devices::evaluate_single_phase_compressible_flow_connection(
                    parameters, previous, current, outer_step_s,
                    parameters.regulating_valve && !equation_block_inputs.empty()
                        ? std::optional<double>(equation_block_inputs[device_input]) : std::nullopt);
            const devices::SinglePhaseCompressibleState from =
                devices::single_phase_compressible_endpoint_state(
                    parameters.from, current);
            const devices::SinglePhaseCompressibleState to =
                devices::single_phase_compressible_endpoint_state(
                    parameters.to, current);
            const thermo::PropertyResult from_properties =
                parameters.from.property_backend->evaluate({
                    .pressure_pa = from.pressure_pa,
                    .specific_enthalpy_j_kg = from.specific_enthalpy_j_kg,
                });
            const thermo::PropertyResult to_properties =
                parameters.to.property_backend->evaluate({
                    .pressure_pa = to.pressure_pa,
                    .specific_enthalpy_j_kg = to.specific_enthalpy_j_kg,
                });
            const double direction = std::tanh(
                value.mass_flow_kg_s /
                parameters.upwind_smoothing_mass_flow_kg_s);
            const double upwind_enthalpy =
                0.5 * (1.0 + direction) * from.specific_enthalpy_j_kg +
                0.5 * (1.0 - direction) * to.specific_enthalpy_j_kg;
            const double previous_flow = previous.device_values[
                parameters.mass_flow_device_value];
            const double inertia_pressure =
                parameters.flow_inertia_pa_s2_kg *
                (value.mass_flow_kg_s - previous_flow) / outer_step_s;
            frame_.devices[block] = {
                .kind = EngineeringDeviceKind::
                    single_phase_compressible_flow_connection,
                .opening = parameters.regulating_valve
                    ? (equation_block_inputs.empty() ? parameters.regulating_valve->default_opening : equation_block_inputs[device_input]) : 1.0,
                .compressible_mass_flow_kg_s = value.mass_flow_kg_s,
                .compressible_upwind_specific_enthalpy_j_kg =
                    upwind_enthalpy,
                .compressible_enthalpy_flow_w = value.enthalpy_flow_w,
                .compressible_from_pressure_pa = from.pressure_pa,
                .compressible_to_pressure_pa = to.pressure_pa,
                .compressible_from_temperature_k =
                    from_properties.temperature_k,
                .compressible_to_temperature_k = to_properties.temperature_k,
                .compressible_endpoint_pressure_difference_pa =
                    from.pressure_pa - to.pressure_pa,
                .compressible_linear_resistance_pressure_loss_pa =
                    parameters.linear_resistance_pa_s_kg *
                    value.mass_flow_kg_s,
                .compressible_valve_pressure_loss_pa = value.valve_pressure_loss_pa,
                .compressible_outer_cycle_inertia_pressure_pa =
                    inertia_pressure,
                .compressible_momentum_balance_residual_pa =
                    value.momentum_residual_pa,
            };
        } else if (const auto* compressor = dynamic_cast<const devices::
                       CompressibleGasCompressorEquationBlockDefinition*>(
                           model_->equation_blocks[block].get())) {
            const devices::CompressibleGasCompressorEvaluation value =
                devices::evaluate_compressible_gas_compressor(
                    compressor->parameters(), current);
            constexpr double radians_per_second_to_rpm =
                60.0 / (2.0 * 3.14159265358979323846);
            frame_.devices[block] = {
                .kind = EngineeringDeviceKind::compressible_gas_compressor,
                .transmitted_torque_nm = value.transmitted_torque_nm,
                .total_mass_flow_kg_s = value.mass_flow_kg_s,
                .inlet_pressure_pa = value.inlet_pressure_pa,
                .outlet_pressure_pa = value.outlet_pressure_pa,
                .shaft_speed_rad_s = value.shaft_speed_rad_s,
                .shaft_speed_rpm =
                    value.shaft_speed_rad_s * radians_per_second_to_rpm,
                .isentropic_efficiency = value.isentropic_efficiency,
                .mechanical_efficiency =
                    compressor->parameters().mechanical_efficiency,
                .fluid_power_w = value.fluid_power_w,
                .shaft_power_w = value.shaft_power_w,
                .mechanical_loss_w = value.mechanical_loss_w,
                .power_residual_w = value.shaft_power_residual_w,
                .compressor_pressure_ratio = value.modeled_pressure_ratio,
                .compressor_corrected_speed_ratio =
                    value.corrected_speed_ratio,
                .compressor_corrected_mass_flow_ratio =
                    value.corrected_mass_flow_ratio,
                .compressor_isentropic_specific_work_j_kg =
                    value.isentropic_specific_work_j_kg,
                .compressor_actual_specific_work_j_kg =
                    value.actual_specific_work_j_kg,
                .compressor_outlet_enthalpy_j_kg =
                    value.modeled_outlet_specific_enthalpy_j_kg,
                .compressor_required_shaft_power_w =
                    value.required_shaft_power_w,
                .compressor_pressure_ratio_residual_pa =
                    value.pressure_ratio_residual_pa,
            };
        } else if (const auto* gas_turbine = dynamic_cast<const devices::
                       CompressibleGasTurbineEquationBlockDefinition*>(
                           model_->equation_blocks[block].get())) {
            const devices::CompressibleGasTurbineEvaluation value =
                devices::evaluate_compressible_gas_turbine(
                    gas_turbine->parameters(), current);
            constexpr double radians_per_second_to_rpm =
                60.0 / (2.0 * 3.14159265358979323846);
            frame_.devices[block] = {
                .kind = EngineeringDeviceKind::compressible_gas_turbine,
                .transmitted_torque_nm = value.transmitted_torque_nm,
                .total_mass_flow_kg_s = value.mass_flow_kg_s,
                .inlet_pressure_pa = value.inlet_pressure_pa,
                .outlet_pressure_pa = value.outlet_pressure_pa,
                .expansion_pressure_ratio = value.modeled_pressure_ratio,
                .shaft_speed_rad_s = value.shaft_speed_rad_s,
                .shaft_speed_rpm =
                    value.shaft_speed_rad_s * radians_per_second_to_rpm,
                .isentropic_enthalpy_drop_j_kg =
                    value.isentropic_specific_work_j_kg,
                .actual_enthalpy_drop_j_kg =
                    value.actual_specific_work_j_kg,
                .exhaust_enthalpy_j_kg =
                    value.modeled_outlet_specific_enthalpy_j_kg,
                .isentropic_efficiency = value.isentropic_efficiency,
                .mechanical_efficiency =
                    gas_turbine->parameters().mechanical_efficiency,
                .fluid_power_w = value.fluid_power_w,
                .shaft_power_w = value.shaft_power_w,
                .mechanical_loss_w = value.mechanical_loss_w,
                .power_residual_w = value.shaft_power_residual_w,
                .gas_turbine_corrected_speed_ratio =
                    value.corrected_speed_ratio,
                .gas_turbine_corrected_mass_flow_ratio =
                    value.corrected_mass_flow_ratio,
                .gas_turbine_delivered_shaft_power_w =
                    value.delivered_shaft_power_w,
                .gas_turbine_pressure_ratio_residual_pa =
                    value.pressure_ratio_residual_pa,
            };
        } else if (const auto* reboiler = dynamic_cast<const devices::ImmersedReboilerEquationBlockDefinition*>(
                       model_->equation_blocks[block].get())) {
            frame_.devices[block] = {.kind=EngineeringDeviceKind::immersed_reboiler,
                .reboiler_output=devices::evaluate_immersed_reboiler_output(reboiler->parameters(),current,device_value)};
        } else if (const auto* volume = dynamic_cast<
                       const devices::TwoPhaseControlVolumeEquationBlockDefinition*>(
                           model_->equation_blocks[block].get())) {
            const core::NodeState state{
                .pressure_pa = current.device_values[device_value],
                .void_fraction = current.device_values[device_value + 1U],
                .vapor_enthalpy_j_kg = current.device_values[device_value + 2U],
                .liquid_enthalpy_j_kg = current.device_values[device_value + 3U],
            };
            const auto& properties =
                thermo::phase_property_backend_or_default(
                    volume->parameters().phase_property_backend);
            const thermo::PhaseState vapor = properties.evaluate({
                thermo::Phase::vapor, state.pressure_pa,
                state.vapor_enthalpy_j_kg});
            const thermo::PhaseState liquid = properties.evaluate({
                thermo::Phase::liquid, state.pressure_pa,
                state.liquid_enthalpy_j_kg});
            const physics::InventoryEvaluation inventory =
                physics::evaluate_inventory(
                    volume->parameters().volume_m3, state,
                    {.density_kg_m3 = vapor.density_kg_m3,
                     .d_density_d_pressure = vapor.d_density_d_pressure,
                     .d_density_d_enthalpy = vapor.d_density_d_enthalpy},
                    {.density_kg_m3 = liquid.density_kg_m3,
                     .d_density_d_pressure = liquid.d_density_d_pressure,
                     .d_density_d_enthalpy = liquid.d_density_d_enthalpy});
            const double total_mass = inventory.values[0] + inventory.values[1];
            const devices::TwoPhaseControlVolumePhaseMode mode =
                devices::two_phase_control_volume_phase_mode(state);
            const int phase_mode =
                mode == devices::TwoPhaseControlVolumePhaseMode::two_phase
                ? 0
                : (mode ==
                       devices::TwoPhaseControlVolumePhaseMode::liquid_only
                       ? 1
                       : 2);
            const double vapor_wall_heat = equation_block_inputs.empty()
                ? 0.0
                : equation_block_inputs[device_input];
            const double liquid_wall_heat = equation_block_inputs.empty()
                ? 0.0
                : equation_block_inputs[device_input + 1U];
            frame_.devices[block] = {
                .kind = EngineeringDeviceKind::two_phase_control_volume,
                .pressure_pa = state.pressure_pa,
                .vapor_volume_fraction = state.void_fraction,
                .vapor_mass_fraction = total_mass > 0.0
                    ? inventory.values[0] / total_mass
                    : 0.0,
                .phase_mode = phase_mode,
                .vapor_present = mode !=
                        devices::TwoPhaseControlVolumePhaseMode::liquid_only
                    ? 1
                    : 0,
                .liquid_present = mode !=
                        devices::TwoPhaseControlVolumePhaseMode::vapor_only
                    ? 1
                    : 0,
                .vapor_wall_heat_w = vapor_wall_heat,
                .liquid_wall_heat_w = liquid_wall_heat,
                .wall_heat_w = vapor_wall_heat + liquid_wall_heat,
                .vapor_enthalpy_j_kg = state.vapor_enthalpy_j_kg,
                .liquid_enthalpy_j_kg = state.liquid_enthalpy_j_kg,
                .vapor_temperature_k = vapor.temperature_k,
                .liquid_temperature_k = liquid.temperature_k,
                .vapor_density_kg_m3 = vapor.density_kg_m3,
                .liquid_density_kg_m3 = liquid.density_kg_m3,
                .vapor_mass_kg = inventory.values[0],
                .liquid_mass_kg = inventory.values[1],
                .total_mass_kg = total_mass,
                .vapor_internal_energy_j = inventory.values[2],
                .liquid_internal_energy_j = inventory.values[3],
                .total_internal_energy_j =
                    inventory.values[2] + inventory.values[3],
            };
        } else if (const auto* tank = dynamic_cast<
                       const devices::SurgeTankEquationBlockDefinition*>(
                           model_->equation_blocks[block].get())) {
            const devices::SurgeTankEvaluation value =
                devices::evaluate_surge_tank(
                    tank->parameters(), previous, current, outer_step_s);
            frame_.devices[block] = {
                .kind = EngineeringDeviceKind::surge_tank,
                .surge_tank_cover_gas_pressure_pa =
                    value.cover_gas_pressure_pa,
                .surge_tank_liquid_level_m = value.liquid_level_m,
                .surge_tank_liquid_volume_m3 = value.liquid_volume_m3,
                .surge_tank_cover_gas_volume_m3 =
                    value.cover_gas_volume_m3,
                .surge_tank_liquid_mass_kg = value.liquid_mass_kg,
                .surge_tank_liquid_temperature_k =
                    value.liquid_temperature_k,
                .surge_tank_liquid_enthalpy_j_kg =
                    value.liquid_enthalpy_j_kg,
                .surge_tank_liquid_density_kg_m3 =
                    value.liquid_density_kg_m3,
                .surge_tank_liquid_internal_energy_j =
                    value.liquid_internal_energy_j,
                .surge_tank_liquid_mass_storage_rate_kg_s =
                    value.liquid_mass_storage_rate_kg_s,
                .surge_tank_liquid_energy_storage_rate_w =
                    value.liquid_energy_storage_rate_w,
                .surge_tank_cover_gas_compression_power_w =
                    value.cover_gas_compression_power_w,
                .surge_tank_cover_gas_law_residual_pa =
                    value.cover_gas_law_residual_pa,
                .surge_tank_minimum_port_pressure_pa =
                    value.minimum_port_pressure_pa,
                .surge_tank_maximum_port_pressure_pa =
                    value.maximum_port_pressure_pa,
            };
        } else if (const auto* deaerator = dynamic_cast<
                       const devices::DeaeratorEquationBlockDefinition*>(
                           model_->equation_blocks[block].get())) {
            const devices::DeaeratorEvaluation value =
                devices::evaluate_deaerator(
                    deaerator->parameters(), previous, current, outer_step_s);
            frame_.devices[block] = {
                .kind = EngineeringDeviceKind::deaerator,
                .deaerator_pressure_pa = value.pressure_pa,
                .deaerator_saturation_temperature_k =
                    value.saturation_temperature_k,
                .deaerator_liquid_temperature_k = value.liquid_temperature_k,
                .deaerator_liquid_level_m = value.liquid_level_m,
                .deaerator_liquid_level_fraction =
                    value.liquid_level_fraction,
                .deaerator_liquid_volume_m3 = value.liquid_volume_m3,
                .deaerator_steam_volume_m3 = value.steam_volume_m3,
                .deaerator_liquid_mass_kg = value.liquid_mass_kg,
                .deaerator_steam_mass_kg = value.steam_mass_kg,
                .deaerator_total_fluid_mass_kg = value.total_fluid_mass_kg,
                .deaerator_total_internal_energy_j =
                    value.total_internal_energy_j,
                .deaerator_total_mass_storage_rate_kg_s =
                    value.total_mass_storage_rate_kg_s,
                .deaerator_total_energy_storage_rate_w =
                    value.total_energy_storage_rate_w,
                .deaerator_liquid_mass_storage_rate_kg_s =
                    value.liquid_mass_storage_rate_kg_s,
                .deaerator_steam_mass_storage_rate_kg_s =
                    value.steam_mass_storage_rate_kg_s,
                .deaerator_liquid_energy_storage_rate_w =
                    value.liquid_energy_storage_rate_w,
                .deaerator_steam_energy_storage_rate_w =
                    value.steam_energy_storage_rate_w,
                .deaerator_phase_change_mass_flow_kg_s =
                    value.phase_change_mass_flow_kg_s,
                .deaerator_direct_contact_heat_transfer_w =
                    value.direct_contact_heat_transfer_w,
                .deaerator_liquid_enthalpy_j_kg =
                    value.liquid_enthalpy_j_kg,
                .deaerator_vapor_enthalpy_j_kg =
                    value.vapor_enthalpy_j_kg,
                .deaerator_equilibrium_liquid_enthalpy_residual_j_kg =
                    value.equilibrium_liquid_enthalpy_residual_j_kg,
                .deaerator_equilibrium_vapor_enthalpy_residual_j_kg =
                    value.equilibrium_vapor_enthalpy_residual_j_kg,
                .deaerator_outlet_hydrostatic_enabled =
                    deaerator->parameters().liquid_outlet_elevation_m.has_value(),
                .deaerator_liquid_outlet_pressure_pa = value.liquid_outlet_pressure_pa,
                .deaerator_hydrostatic_pressure_pa = value.hydrostatic_pressure_pa,
            };
        } else if (const auto* fluid_connection = dynamic_cast<
                       const devices::TwoPhaseFlowConnectionEquationBlockDefinition*>(
                           model_->equation_blocks[block].get())) {
            const devices::TwoPhaseFlowConnectionParameters& parameters =
                fluid_connection->parameters();
            const double regulating_valve_opening =
                parameters.regulating_valve.has_value()
                ? (equation_block_inputs.empty()
                       ? parameters.regulating_valve->default_opening
                       : equation_block_inputs[device_input])
                : 1.0;
            const physics::HomogeneousFlowEvaluation value =
                devices::evaluate_two_phase_flow_connection(
                    parameters, previous, current, outer_step_s,
                    regulating_valve_opening);
            physics::RegulatingValveEvaluation valve{};
            if (parameters.regulating_valve.has_value()) {
                valve = devices::evaluate_two_phase_connection_regulating_valve(
                    *parameters.regulating_valve,
                    regulating_valve_opening);
            } else {
                valve.opening = 1.0;
                valve.inherent_relative_flow_coefficient = 1.0;
                valve.effective_relative_flow_coefficient = 1.0;
            }
            const core::NodeState from = devices::two_phase_fluid_endpoint_state(
                parameters.from, current, parameters.from_vessel_port);
            const core::NodeState to = devices::two_phase_fluid_endpoint_state(
                parameters.to, current, parameters.to_vessel_port);
            const double modeled_pressure_difference = value.pressure_loss_pa +
                value.gravity_pressure_pa + value.inertia_pressure_pa;
            frame_.devices[block] = {
                .kind = EngineeringDeviceKind::two_phase_flow_connection,
                .opening = valve.opening,
                .inherent_relative_flow_coefficient =
                    valve.inherent_relative_flow_coefficient,
                .effective_relative_flow_coefficient =
                    valve.effective_relative_flow_coefficient,
                .local_loss_coefficient =
                    parameters.geometry.local_loss_coefficient +
                    valve.local_loss_coefficient,
                .leakage_limited = valve.leakage_limited ? 1 : 0,
                .total_mass_flow_kg_s =
                    current.device_values[parameters.mass_flow_device_value],
                .vapor_mass_flow_kg_s = value.vapor_mass_flow_kg_s,
                .liquid_mass_flow_kg_s = value.liquid_mass_flow_kg_s,
                .mass_flux_kg_m2_s = value.mass_flux_kg_m2_s,
                .mixture_volumetric_flux_m_s =
                    value.mixture_volumetric_flux_m_s,
                .vapor_velocity_m_s = value.vapor_velocity_m_s,
                .liquid_velocity_m_s = value.liquid_velocity_m_s,
                .mixture_density_kg_m3 = value.mixture_density_kg_m3,
                .mixture_dynamic_viscosity_pa_s =
                    value.mixture_dynamic_viscosity_pa_s,
                .reynolds_number = value.reynolds_number,
                .darcy_friction_factor = value.darcy_friction_factor,
                .endpoint_pressure_difference_pa =
                    from.pressure_pa - to.pressure_pa,
                .friction_local_pressure_loss_pa = value.pressure_loss_pa,
                .gravity_pressure_pa = value.gravity_pressure_pa,
                .outer_cycle_inertia_pressure_pa = value.inertia_pressure_pa,
                .modeled_pressure_difference_pa = modeled_pressure_difference,
                .outer_momentum_balance_residual_pa = value.momentum_residual_pa,
                .distribution_parameter = value.distribution_parameter,
                .drift_velocity_m_s = value.drift_velocity_m_s,
                .vapor_enthalpy_flow_w = value.vapor_enthalpy_flow_w,
                .liquid_enthalpy_flow_w = value.liquid_enthalpy_flow_w,
            };
        } else if (const auto* capacitance = dynamic_cast<
                       const devices::ThermalCapacitanceEquationBlockDefinition*>(
                           model_->equation_blocks[block].get())) {
            const double temperature = current.device_values[device_value];
            frame_.devices[block] = {
                .kind = EngineeringDeviceKind::thermal_capacitance,
                .temperature_k = temperature,
                .stored_thermal_energy_j =
                    capacitance->parameters().heat_capacity_j_k * temperature,
            };
        } else if (const auto* thermal_connection = dynamic_cast<
                       const devices::FiniteThermalConnectionEquationBlockDefinition*>(
                           model_->equation_blocks[block].get())) {
            const devices::FiniteThermalConnectionParameters& parameters =
                thermal_connection->parameters();
            const devices::FiniteThermalConnectionEvaluation value =
                devices::evaluate_finite_thermal_connection(parameters, current);
            frame_.devices[block] = {
                .kind = EngineeringDeviceKind::finite_thermal_connection,
                .from_temperature_k = value.from.temperature_k,
                .to_temperature_k = value.to.temperature_k,
                .temperature_difference_k =
                    value.from.temperature_k - value.to.temperature_k,
                .heat_flow_w = value.heat_flow_w,
                .constitutive_residual_w = value.constitutive_residual_w,
                .conductance_w_k = value.effective_conductance_w_k,
            };
        } else if (const auto* turbine = dynamic_cast<
                       const devices::SteamTurbineStageGroupEquationBlockDefinition*>(
                           model_->equation_blocks[block].get())) {
            const devices::SteamTurbineStageGroupParameters& parameters =
                turbine->parameters();
            double admission = 1.0;
            if (!equation_block_inputs.empty()) {
                admission = equation_block_inputs[device_input];
            } else {
                const devices::SteamTurbineStageGroupEvaluation full_admission =
                    devices::evaluate_steam_turbine_stage_group(
                        parameters, current, 1.0);
                admission = full_admission.capacity_mass_flow_kg_s > 0.0
                    ? std::clamp(
                          current.device_values[
                              parameters.mass_flow_device_value] /
                              full_admission.capacity_mass_flow_kg_s,
                          0.0,
                          1.0)
                    : 0.0;
            }
            const devices::SteamTurbineStageGroupEvaluation value =
                devices::evaluate_steam_turbine_stage_group(
                    parameters, current, admission);
            const core::NodeState inlet =
                devices::two_phase_fluid_endpoint_state(
                    parameters.inlet, current);
            const core::NodeState outlet =
                devices::two_phase_fluid_endpoint_state(
                    parameters.outlet, current);
            constexpr double radians_per_minute_to_rpm =
                60.0 / (2.0 * 3.14159265358979323846);
            const double shaft_speed =
                current.device_values[parameters.shaft.speed_device_value];
            frame_.devices[block] = {
                .kind = EngineeringDeviceKind::steam_turbine_stage_group,
                .transmitted_torque_nm = value.transmitted_torque_nm,
                .total_mass_flow_kg_s = value.mass_flow_kg_s,
                .admission_fraction = value.admission_fraction,
                .capacity_mass_flow_kg_s = value.capacity_mass_flow_kg_s,
                .inlet_pressure_pa = inlet.pressure_pa,
                .outlet_pressure_pa = outlet.pressure_pa,
                .expansion_pressure_ratio =
                    inlet.pressure_pa / outlet.pressure_pa,
                .shaft_speed_rad_s = shaft_speed,
                .shaft_speed_rpm = shaft_speed * radians_per_minute_to_rpm,
                .isentropic_enthalpy_drop_j_kg =
                    value.isentropic_enthalpy_drop_j_kg,
                .actual_enthalpy_drop_j_kg =
                    value.actual_enthalpy_drop_j_kg,
                .exhaust_enthalpy_j_kg = value.exhaust_enthalpy_j_kg,
                .isentropic_efficiency = value.base_isentropic_efficiency,
                .effective_isentropic_efficiency =
                    value.effective_isentropic_efficiency,
                .wetness_efficiency_factor =
                    value.wetness_efficiency_factor,
                .mechanical_efficiency = parameters.mechanical_efficiency,
                .fluid_power_w = value.fluid_power_w,
                .shaft_power_w = value.shaft_power_w,
                .mechanical_loss_w = value.mechanical_loss_w,
                .mass_flow_residual_kg_s = value.mass_flow_residual_kg_s,
                .power_residual_w = value.power_residual_w,
                .inlet_vapor_mass_fraction =
                    value.inlet_vapor_mass_fraction,
                .outlet_vapor_mass_fraction =
                    value.outlet_vapor_mass_fraction,
                .inlet_wet_steam_alarm_active =
                    value.inlet_wet_steam_alarm_active ? 1 : 0,
            };
        } else if (const auto* msr = dynamic_cast<const devices::
                       MoistureSeparatorReheaterEquationBlockDefinition*>(
                           model_->equation_blocks[block].get())) {
            const auto& parameters = msr->parameters();
            const devices::MoistureSeparatorReheaterEvaluation value =
                devices::evaluate_moisture_separator_reheater(
                    parameters, current);
            const core::NodeState wet_steam =
                devices::two_phase_fluid_endpoint_state(
                    parameters.wet_steam_in, current);
            const core::NodeState reheated_steam =
                devices::two_phase_fluid_endpoint_state(
                    parameters.reheated_steam_out, current);
            const core::NodeState heating_steam =
                devices::two_phase_fluid_endpoint_state(
                    parameters.heating_steam_in, current);
            const core::NodeState heating_drain =
                devices::two_phase_fluid_endpoint_state(
                    parameters.heating_drain_out, current);
            frame_.devices[block] = {
                .kind = EngineeringDeviceKind::moisture_separator_reheater,
                .msr_wet_steam_inlet_pressure_pa = wet_steam.pressure_pa,
                .msr_wet_steam_inlet_mass_flow_kg_s =
                    value.wet_steam_inlet_mass_flow_kg_s,
                .msr_wet_steam_inlet_vapor_mass_fraction =
                    value.wet_steam_inlet_vapor_mass_fraction,
                .msr_separated_drain_mass_flow_kg_s =
                    value.separated_drain_mass_flow_kg_s,
                .msr_reheated_steam_outlet_pressure_pa =
                    reheated_steam.pressure_pa,
                .msr_reheated_steam_mass_flow_kg_s =
                    value.reheated_steam_mass_flow_kg_s,
                .msr_reheated_steam_enthalpy_j_kg =
                    value.reheated_steam_enthalpy_j_kg,
                .msr_reheated_steam_temperature_k =
                    value.reheated_steam_temperature_k,
                .msr_reheated_steam_vapor_mass_fraction =
                    value.reheated_steam_vapor_mass_fraction,
                .msr_heating_steam_inlet_pressure_pa = heating_steam.pressure_pa,
                .msr_heating_steam_mass_flow_kg_s =
                    value.heating_steam_mass_flow_kg_s,
                .msr_heating_steam_inlet_vapor_mass_fraction =
                    value.heating_steam_inlet_vapor_mass_fraction,
                .msr_heating_drain_outlet_pressure_pa =
                    heating_drain.pressure_pa,
                .msr_heating_drain_mass_flow_kg_s =
                    value.heating_drain_mass_flow_kg_s,
                .msr_heating_drain_enthalpy_j_kg =
                    value.heating_drain_enthalpy_j_kg,
                .msr_heating_drain_vapor_mass_fraction =
                    value.heating_drain_vapor_mass_fraction,
                .msr_reheat_heat_transfer_w = value.reheat_heat_transfer_w,
                .msr_main_steam_capacity_mass_flow_kg_s =
                    value.main_steam_capacity_mass_flow_kg_s,
                .msr_heating_steam_capacity_mass_flow_kg_s =
                    value.heating_steam_capacity_mass_flow_kg_s,
                .msr_main_steam_capacity_residual_kg_s =
                    value.main_steam_capacity_residual_kg_s,
                .msr_separator_residual_kg_s = value.separator_residual_kg_s,
                .msr_main_steam_mass_balance_residual_kg_s =
                    value.main_steam_mass_balance_residual_kg_s,
                .msr_heating_steam_capacity_residual_kg_s =
                    value.heating_steam_capacity_residual_kg_s,
                .msr_heating_steam_mass_balance_residual_kg_s =
                    value.heating_steam_mass_balance_residual_kg_s,
                .msr_total_mass_balance_residual_kg_s =
                    value.total_mass_balance_residual_kg_s,
                .msr_total_energy_balance_residual_w =
                    value.total_energy_balance_residual_w,
            };
        } else if (const auto* heater = dynamic_cast<const devices::
                       ClosedFeedwaterHeaterEquationBlockDefinition*>(
                           model_->equation_blocks[block].get())) {
            const auto& parameters = heater->parameters();
            const double drain_valve_opening =
                parameters.model ==
                        devices::ClosedFeedwaterHeaterModel::dynamic_shell
                    ? (equation_block_inputs.empty()
                           ? parameters.default_drain_valve_opening
                           : equation_block_inputs[device_input])
                    : parameters.default_drain_valve_opening;
            const devices::ClosedFeedwaterHeaterEvaluation value =
                devices::evaluate_closed_feedwater_heater(
                    parameters, previous, current, outer_step_s,
                    drain_valve_opening);
            const core::NodeState steam =
                devices::two_phase_fluid_endpoint_state(
                    parameters.extraction_steam_in, current);
            const core::NodeState drain =
                devices::two_phase_fluid_endpoint_state(
                    parameters.drain_out, current);
            frame_.devices[block] = {
                .kind = EngineeringDeviceKind::closed_feedwater_heater,
                .fwh_extraction_steam_inlet_pressure_pa = steam.pressure_pa,
                .fwh_extraction_steam_mass_flow_kg_s =
                    value.extraction_steam_mass_flow_kg_s,
                .fwh_extraction_steam_vapor_mass_fraction =
                    value.extraction_steam_vapor_mass_fraction,
                .fwh_extraction_steam_temperature_k =
                    value.extraction_steam_temperature_k,
                .fwh_drain_outlet_pressure_pa = drain.pressure_pa,
                .fwh_drain_mass_flow_kg_s = value.drain_mass_flow_kg_s,
                .fwh_drain_enthalpy_j_kg = value.drain_enthalpy_j_kg,
                .fwh_drain_temperature_k = value.drain_temperature_k,
                .fwh_drain_vapor_mass_fraction =
                    value.drain_vapor_mass_fraction,
                .fwh_feedwater_inlet_mass_flow_kg_s =
                    value.feedwater_inlet_mass_flow_kg_s,
                .fwh_feedwater_outlet_mass_flow_kg_s =
                    value.feedwater_outlet_mass_flow_kg_s,
                .fwh_feedwater_inlet_enthalpy_j_kg =
                    value.feedwater_inlet_enthalpy_j_kg,
                .fwh_feedwater_outlet_enthalpy_j_kg =
                    value.feedwater_outlet_enthalpy_j_kg,
                .fwh_feedwater_inlet_temperature_k =
                    value.feedwater_inlet_temperature_k,
                .fwh_feedwater_outlet_temperature_k =
                    value.feedwater_outlet_temperature_k,
                .fwh_feedwater_outlet_liquid_mass_fraction =
                    value.feedwater_outlet_liquid_mass_fraction,
                .fwh_heat_transfer_w = value.heat_transfer_w,
                .fwh_terminal_temperature_difference_k =
                    value.terminal_temperature_difference_k,
                .fwh_steam_capacity_mass_flow_kg_s =
                    value.steam_capacity_mass_flow_kg_s,
                .fwh_feedwater_capacity_mass_flow_kg_s =
                    value.feedwater_capacity_mass_flow_kg_s,
                .fwh_steam_capacity_residual_kg_s =
                    value.steam_capacity_residual_kg_s,
                .fwh_steam_mass_balance_residual_kg_s =
                    value.steam_mass_balance_residual_kg_s,
                .fwh_feedwater_capacity_residual_kg_s =
                    value.feedwater_capacity_residual_kg_s,
                .fwh_feedwater_mass_balance_residual_kg_s =
                    value.feedwater_mass_balance_residual_kg_s,
                .fwh_total_mass_balance_residual_kg_s =
                    value.total_mass_balance_residual_kg_s,
                .fwh_total_energy_balance_residual_w =
                    value.total_energy_balance_residual_w,
                .fwh_dynamic_shell_enabled =
                    value.dynamic_shell_enabled ? 1 : 0,
                .fwh_shell_pressure_pa = value.shell_pressure_pa,
                .fwh_shell_saturation_temperature_k =
                    value.shell_saturation_temperature_k,
                .fwh_drain_liquid_level_m = value.drain_liquid_level_m,
                .fwh_drain_liquid_level_fraction =
                    value.drain_liquid_level_fraction,
                .fwh_shell_liquid_mass_kg = value.shell_liquid_mass_kg,
                .fwh_shell_vapor_mass_kg = value.shell_vapor_mass_kg,
                .fwh_shell_total_fluid_mass_kg =
                    value.shell_total_fluid_mass_kg,
                .fwh_shell_total_internal_energy_j =
                    value.shell_total_internal_energy_j,
                .fwh_shell_total_mass_storage_rate_kg_s =
                    value.shell_total_mass_storage_rate_kg_s,
                .fwh_shell_total_energy_storage_rate_w =
                    value.shell_total_energy_storage_rate_w,
                .fwh_shell_liquid_enthalpy_j_kg =
                    value.shell_liquid_enthalpy_j_kg,
                .fwh_shell_vapor_enthalpy_j_kg =
                    value.shell_vapor_enthalpy_j_kg,
                .fwh_condensation_mass_flow_kg_s =
                    value.condensation_mass_flow_kg_s,
                .fwh_drain_valve_opening = value.drain_valve_opening,
                .fwh_drain_capacity_mass_flow_kg_s =
                    value.drain_capacity_mass_flow_kg_s,
            };
        } else if (const auto* pump = dynamic_cast<
                       const devices::CentrifugalPumpEquationBlockDefinition*>(
                           model_->equation_blocks[block].get())) {
            const devices::CentrifugalPumpParameters& parameters =
                pump->parameters();
            const devices::CentrifugalPumpEvaluation value =
                devices::evaluate_centrifugal_pump(parameters, current);
            const core::NodeState inlet =
                devices::two_phase_fluid_endpoint_state(
                    parameters.inlet, current);
            const core::NodeState outlet =
                devices::two_phase_fluid_endpoint_state(
                    parameters.outlet, current);
            constexpr double radians_per_minute_to_rpm =
                60.0 / (2.0 * 3.14159265358979323846);
            frame_.devices[block] = {
                .kind = EngineeringDeviceKind::centrifugal_pump,
                .transmitted_torque_nm = value.transmitted_torque_nm,
                .total_mass_flow_kg_s = value.mass_flow_kg_s,
                .inlet_pressure_pa = inlet.pressure_pa,
                .outlet_pressure_pa = outlet.pressure_pa,
                .shaft_speed_rad_s = value.shaft_speed_rad_s,
                .shaft_speed_rpm =
                    value.shaft_speed_rad_s * radians_per_minute_to_rpm,
                .shaft_power_w = value.shaft_power_w,
                .power_residual_w = value.power_residual_w,
                .volume_flow_m3_s = value.volume_flow_m3_s,
                .pump_operating_quadrant = value.operating_quadrant,
                .uncavitated_head_m = value.uncavitated_head_m,
                .developed_head_m = value.developed_head_m,
                .pump_pressure_rise_pa = value.modeled_pressure_rise_pa,
                .head_residual_pa = value.head_residual_pa,
                .hydraulic_efficiency = value.hydraulic_efficiency,
                .outlet_liquid_enthalpy_j_kg =
                    value.outlet_liquid_enthalpy_j_kg,
                .hydraulic_power_w = value.hydraulic_power_w,
                .fluid_energy_power_w = value.fluid_energy_power_w,
                .efficiency_loss_w = value.efficiency_loss_w,
                .pump_shaft_fluid_power_residual_w = value.shaft_fluid_power_residual_w,
                .pump_inlet_liquid_enthalpy_flow_w = value.inlet_liquid_enthalpy_flow_w,
                .pump_outlet_liquid_enthalpy_flow_w = value.outlet_liquid_enthalpy_flow_w,
                .pump_energy_conversion_valid = value.energy_conversion_valid ? 1 : 0,
                .inlet_liquid_mass_fraction =
                    value.inlet_liquid_mass_fraction,
                .outlet_liquid_mass_fraction =
                    value.outlet_liquid_mass_fraction,
                .inlet_vapor_pressure_pa = value.inlet_vapor_pressure_pa,
                .available_npsh_m = value.available_npsh_m,
                .required_npsh_m = value.required_npsh_m,
                .cavitation_head_factor = value.cavitation_head_factor,
                .cavitation_active = value.cavitation_active ? 1 : 0,
            };
        } else if (const auto* once_through = dynamic_cast<const devices::
                       OnceThroughSteamGeneratorEquationBlockDefinition*>(
                           model_->equation_blocks[block].get())) {
            const auto& parameters = once_through->parameters();
            const auto value = devices::evaluate_once_through_steam_generator(
                parameters, previous, current, outer_step_s);
            frame_.devices[block] = {
                .kind = EngineeringDeviceKind::once_through_steam_generator,
                .minimum_wall_temperature_k =
                    value.minimum_wall_temperature_k,
                .maximum_wall_temperature_k =
                    value.maximum_wall_temperature_k,
                .wall_heat_capacity_j_k =
                    parameters.tube_wall_heat_capacity_j_k,
                .once_through_segment_count =
                    static_cast<double>(value.segment_count),
                .once_through_counter_current =
                    parameters.flow_arrangement == devices::
                        OnceThroughSteamGeneratorFlowArrangement::counter_current,
                .once_through_primary_mass_flow_kg_s =
                    value.primary_mass_flow_kg_s,
                .once_through_feedwater_mass_flow_kg_s =
                    value.feedwater_mass_flow_kg_s,
                .once_through_steam_mass_flow_kg_s =
                    value.steam_mass_flow_kg_s,
                .once_through_primary_pressure_drop_pa =
                    value.primary_pressure_drop_pa,
                .once_through_secondary_pressure_drop_pa =
                    value.secondary_pressure_drop_pa,
                .once_through_primary_inlet_enthalpy_j_kg =
                    value.primary_inlet_enthalpy_j_kg,
                .once_through_primary_outlet_enthalpy_j_kg =
                    value.primary_outlet_enthalpy_j_kg,
                .once_through_feedwater_enthalpy_j_kg =
                    value.feedwater_enthalpy_j_kg,
                .once_through_steam_enthalpy_j_kg =
                    value.steam_enthalpy_j_kg,
                .once_through_primary_inlet_temperature_k =
                    value.primary_inlet_temperature_k,
                .once_through_primary_outlet_temperature_k =
                    value.primary_outlet_temperature_k,
                .once_through_feedwater_temperature_k =
                    value.feedwater_temperature_k,
                .once_through_steam_temperature_k = value.steam_temperature_k,
                .once_through_steam_vapor_mass_fraction =
                    value.steam_vapor_mass_fraction,
                .once_through_steam_void_fraction = value.steam_void_fraction,
                .once_through_primary_to_wall_heat_w =
                    value.primary_to_wall_heat_w,
                .once_through_wall_to_secondary_heat_w =
                    value.wall_to_secondary_heat_w,
                .once_through_wall_energy_storage_rate_w =
                    value.wall_energy_storage_rate_w,
                .once_through_feedwater_preheat_heat_w =
                    value.feedwater_preheat_heat_w,
                .once_through_evaporation_heat_w = value.evaporation_heat_w,
                .once_through_superheater_heat_w = value.superheater_heat_w,
                .once_through_secondary_effective_conductance_w_k =
                    value.secondary_effective_conductance_w_k,
                .once_through_primary_effective_conductance_w_k =
                    value.primary_effective_conductance_w_k,
                .once_through_overall_effective_conductance_w_k =
                    value.overall_effective_conductance_w_k,
                .once_through_primary_average_heat_transfer_coefficient_w_m2_k =
                    value.primary_average_heat_transfer_coefficient_w_m2_k,
                .once_through_secondary_average_heat_transfer_coefficient_w_m2_k =
                    value.secondary_average_heat_transfer_coefficient_w_m2_k,
                .once_through_minimum_secondary_heat_transfer_multiplier =
                    value.minimum_secondary_heat_transfer_multiplier,
                .once_through_maximum_secondary_heat_transfer_multiplier =
                    value.maximum_secondary_heat_transfer_multiplier,
                .once_through_secondary_mass_balance_residual_kg_s =
                    value.secondary_mass_balance_residual_kg_s,
                .once_through_secondary_energy_balance_residual_w =
                    value.secondary_energy_balance_residual_w,
                .once_through_heat_balance_residual_w =
                    value.heat_balance_residual_w,
                .once_through_segment_pressure_pa =
                    value.secondary_segment_pressure_pa,
                .once_through_segment_enthalpy_j_kg =
                    value.secondary_segment_enthalpy_j_kg,
                .once_through_segment_temperature_k =
                    value.secondary_segment_temperature_k,
                .once_through_segment_vapor_mass_fraction =
                    value.secondary_segment_vapor_mass_fraction,
                .once_through_segment_void_fraction =
                    value.secondary_segment_void_fraction,
                .once_through_segment_working_fluid_mass_kg =
                    value.secondary_segment_working_fluid_mass_kg,
                .once_through_primary_segment_outlet_enthalpy_j_kg =
                    value.primary_segment_outlet_enthalpy_j_kg,
                .once_through_primary_segment_heat_w =
                    value.primary_segment_heat_w,
                .once_through_segment_heat_w = value.secondary_segment_heat_w,
                .once_through_segment_heat_transfer_multiplier =
                    value.secondary_segment_heat_transfer_multiplier,
                .once_through_wall_temperature_k = value.wall_temperature_k,
            };
        } else if (const auto* recuperator = dynamic_cast<
                       const devices::
                           MultiMediumRecuperatorEquationBlockDefinition*>(
                           model_->equation_blocks[block].get())) {
            const auto& parameters = recuperator->parameters();
            const devices::MultiMediumRecuperatorEvaluation value =
                devices::evaluate_multi_medium_recuperator(
                    parameters, previous, current, outer_step_s);
            frame_.devices[block] = {
                .kind = EngineeringDeviceKind::multi_medium_heat_exchanger,
                .heat_exchanger_segment_count =
                    static_cast<double>(value.segment_count),
                .heat_exchanger_counter_current =
                    parameters.model.flow_arrangement ==
                        devices::RecuperatorFlowArrangement::counter_current,
                .hot_mass_flow_kg_s = value.hot_mass_flow_kg_s,
                .cold_mass_flow_kg_s = value.cold_mass_flow_kg_s,
                .hot_pressure_drop_pa = value.hot_pressure_drop_pa,
                .cold_pressure_drop_pa = value.cold_pressure_drop_pa,
                .hot_inlet_enthalpy_j_kg = value.hot_inlet_enthalpy_j_kg,
                .hot_outlet_enthalpy_j_kg = value.hot_outlet_enthalpy_j_kg,
                .cold_inlet_enthalpy_j_kg = value.cold_inlet_enthalpy_j_kg,
                .cold_outlet_enthalpy_j_kg = value.cold_outlet_enthalpy_j_kg,
                .hot_inlet_temperature_k = value.hot_inlet_temperature_k,
                .hot_outlet_temperature_k = value.hot_outlet_temperature_k,
                .cold_inlet_temperature_k = value.cold_inlet_temperature_k,
                .cold_outlet_temperature_k = value.cold_outlet_temperature_k,
                .hot_side_heat_transfer_w = value.hot_side_heat_transfer_w,
                .cold_side_heat_transfer_w = value.cold_side_heat_transfer_w,
                .wall_energy_storage_rate_w =
                    value.wall_energy_storage_rate_w,
                .heat_balance_residual_w = value.heat_balance_residual_w,
                .minimum_wall_temperature_k =
                    value.minimum_wall_temperature_k,
                .maximum_wall_temperature_k =
                    value.maximum_wall_temperature_k,
                .hot_side_conductance_w_k =
                    value.hot_effective_conductance_w_k,
                .cold_side_conductance_w_k =
                    value.cold_effective_conductance_w_k,
                .overall_effective_conductance_w_k =
                    value.overall_effective_conductance_w_k,
                .hot_average_heat_transfer_coefficient_w_m2_k =
                    value.hot_average_heat_transfer_coefficient_w_m2_k,
                .cold_average_heat_transfer_coefficient_w_m2_k =
                    value.cold_average_heat_transfer_coefficient_w_m2_k,
                .hot_average_reynolds_number =
                    value.hot_average_reynolds_number,
                .cold_average_reynolds_number =
                    value.cold_average_reynolds_number,
                .hot_average_prandtl_number =
                    value.hot_average_prandtl_number,
                .cold_average_prandtl_number =
                    value.cold_average_prandtl_number,
                .hot_average_nusselt_number =
                    value.hot_average_nusselt_number,
                .cold_average_nusselt_number =
                    value.cold_average_nusselt_number,
                .wall_heat_capacity_j_k =
                    parameters.model.wall_heat_capacity_j_k,
            };
        } else if (const auto* heat_exchanger = dynamic_cast<
                       const devices::TwoStreamHeatExchangerEquationBlockDefinition*>(
                           model_->equation_blocks[block].get())) {
            const devices::TwoStreamHeatExchangerParameters& parameters =
                heat_exchanger->parameters();
            const devices::TwoStreamHeatExchangerEvaluation value =
                devices::evaluate_two_stream_heat_exchanger(
                    parameters, previous, current, outer_step_s);
            frame_.devices[block] = {
                .kind = parameters.application == devices::
                            TwoStreamHeatExchangerApplication::drain_cooling
                    ? EngineeringDeviceKind::drain_cooler
                    : EngineeringDeviceKind::two_stream_heat_exchanger,
                .heat_exchanger_segment_count =
                    static_cast<double>(value.segment_count),
                .heat_exchanger_counter_current =
                    parameters.flow_arrangement ==
                        devices::HeatExchangerFlowArrangement::counter_current,
                .hot_mass_flow_kg_s = value.hot_mass_flow_kg_s,
                .cold_mass_flow_kg_s = value.cold_mass_flow_kg_s,
                .hot_pressure_drop_pa = value.hot_pressure_drop_pa,
                .cold_pressure_drop_pa = value.cold_pressure_drop_pa,
                .hot_inlet_enthalpy_j_kg = value.hot_inlet_enthalpy_j_kg,
                .hot_outlet_enthalpy_j_kg = value.hot_outlet_enthalpy_j_kg,
                .cold_inlet_enthalpy_j_kg = value.cold_inlet_enthalpy_j_kg,
                .cold_outlet_enthalpy_j_kg = value.cold_outlet_enthalpy_j_kg,
                .hot_inlet_temperature_k = value.hot_inlet_temperature_k,
                .hot_outlet_temperature_k = value.hot_outlet_temperature_k,
                .cold_inlet_temperature_k = value.cold_inlet_temperature_k,
                .cold_outlet_temperature_k = value.cold_outlet_temperature_k,
                .hot_side_heat_transfer_w = value.hot_side_heat_transfer_w,
                .cold_side_heat_transfer_w = value.cold_side_heat_transfer_w,
                .wall_energy_storage_rate_w =
                    value.wall_energy_storage_rate_w,
                .heat_balance_residual_w = value.heat_balance_residual_w,
                .minimum_wall_temperature_k =
                    value.minimum_wall_temperature_k,
                .maximum_wall_temperature_k =
                    value.maximum_wall_temperature_k,
                .hot_side_conductance_w_k =
                    value.hot_effective_conductance_w_k,
                .cold_side_conductance_w_k =
                    value.cold_effective_conductance_w_k,
                .overall_effective_conductance_w_k =
                    value.overall_effective_conductance_w_k,
                .hot_average_heat_transfer_coefficient_w_m2_k =
                    value.hot_average_heat_transfer_coefficient_w_m2_k,
                .cold_average_heat_transfer_coefficient_w_m2_k =
                    value.cold_average_heat_transfer_coefficient_w_m2_k,
                .hot_average_reynolds_number =
                    value.hot_average_reynolds_number,
                .cold_average_reynolds_number =
                    value.cold_average_reynolds_number,
                .hot_average_prandtl_number =
                    value.hot_average_prandtl_number,
                .cold_average_prandtl_number =
                    value.cold_average_prandtl_number,
                .hot_average_nusselt_number =
                    value.hot_average_nusselt_number,
                .cold_average_nusselt_number =
                    value.cold_average_nusselt_number,
                .wall_heat_capacity_j_k = parameters.wall_heat_capacity_j_k,
            };
        } else if (const auto* condenser = dynamic_cast<const devices::
                       ShellAndTubeSurfaceCondenserEquationBlockDefinition*>(
                           model_->equation_blocks[block].get())) {
            const auto& parameters = condenser->parameters();
            const bool gas_enabled = parameters.noncondensable_gas.has_value();
            const double noncondensable_ingress_mass_flow_kg_s =
                gas_enabled
                ? (equation_block_inputs.empty()
                       ? parameters.noncondensable_gas
                             ->default_ingress_mass_flow_kg_s
                       : equation_block_inputs[device_input])
                : 0.0;
            const double air_removal_input = gas_enabled &&
                    !parameters.external_air_removal_connected &&
                    parameters.noncondensable_gas->air_removal_device.model !=
                        devices::CondenserAirRemovalModel::none
                ? (equation_block_inputs.empty()
                       ? (parameters.noncondensable_gas->air_removal_device
                                      .model == devices::
                                  CondenserAirRemovalModel::
                                      pressure_capacity_curve
                              ? parameters.noncondensable_gas
                                    ->air_removal_device.default_command
                              : parameters.noncondensable_gas
                                    ->default_extraction_mass_flow_kg_s)
                       : equation_block_inputs[device_input + 1U])
                : 0.0;
            const auto value =
                devices::evaluate_shell_and_tube_surface_condenser(
                    parameters, previous, current, outer_step_s,
                    nullptr, nullptr,
                    noncondensable_ingress_mass_flow_kg_s,
                    air_removal_input);
            frame_.devices[block] = {
                .kind = EngineeringDeviceKind::
                    shell_and_tube_surface_condenser,
                .minimum_wall_temperature_k =
                    value.minimum_wall_temperature_k,
                .maximum_wall_temperature_k =
                    value.maximum_wall_temperature_k,
                .wall_heat_capacity_j_k =
                    parameters.tube_wall_heat_capacity_j_k,
                .condenser_tube_pass_count =
                    static_cast<double>(value.tube_pass_count),
                .condenser_segments_per_pass =
                    static_cast<double>(value.segments_per_pass),
                .condenser_shell_pressure_pa = value.shell_pressure_pa,
                .condenser_steam_partial_pressure_pa =
                    value.steam_partial_pressure_pa,
                .condenser_noncondensable_partial_pressure_pa =
                    value.noncondensable_partial_pressure_pa,
                .condenser_noncondensable_gas_mass_kg =
                    value.noncondensable_gas_mass_kg,
                .condenser_noncondensable_pressure_fraction =
                    value.noncondensable_pressure_fraction,
                .condenser_noncondensable_heat_transfer_multiplier =
                    value.noncondensable_heat_transfer_multiplier,
                .condenser_noncondensable_ingress_mass_flow_kg_s =
                    value.noncondensable_ingress_mass_flow_kg_s,
                .condenser_noncondensable_extraction_mass_flow_kg_s =
                    value.noncondensable_extraction_mass_flow_kg_s,
                .condenser_saturation_temperature_k =
                    value.saturation_temperature_k,
                .condenser_hotwell_liquid_mass_kg =
                    value.hotwell_liquid_mass_kg,
                .condenser_hotwell_level_m = value.hotwell_level_m,
                .condenser_shell_vapor_mass_kg = value.shell_vapor_mass_kg,
                .condenser_steam_mass_flow_kg_s = value.steam_mass_flow_kg_s,
                .condenser_condensate_mass_flow_kg_s =
                    value.condensate_mass_flow_kg_s,
                .condenser_cooling_water_mass_flow_kg_s =
                    value.cooling_water_mass_flow_kg_s,
                .condenser_steam_pressure_drop_pa =
                    value.steam_pressure_drop_pa,
                .condenser_condensate_pressure_drop_pa =
                    value.condensate_pressure_drop_pa,
                .condenser_cooling_water_pressure_drop_pa =
                    value.cooling_water_pressure_drop_pa,
                .condenser_inlet_steam_enthalpy_j_kg =
                    value.inlet_steam_enthalpy_j_kg,
                .condenser_condensate_enthalpy_j_kg =
                    value.condensate_enthalpy_j_kg,
                .condenser_cooling_water_inlet_enthalpy_j_kg =
                    value.cooling_water_inlet_enthalpy_j_kg,
                .condenser_cooling_water_outlet_enthalpy_j_kg =
                    value.cooling_water_outlet_enthalpy_j_kg,
                .condenser_cooling_water_inlet_temperature_k =
                    value.cooling_water_inlet_temperature_k,
                .condenser_cooling_water_outlet_temperature_k =
                    value.cooling_water_outlet_temperature_k,
                .condenser_shell_to_wall_heat_w =
                    value.shell_to_wall_heat_w,
                .condenser_wall_to_cooling_water_heat_w =
                    value.wall_to_cooling_water_heat_w,
                .condenser_wall_energy_storage_rate_w =
                    value.wall_energy_storage_rate_w,
                .condenser_steam_side_effective_conductance_w_k =
                    value.steam_side_effective_conductance_w_k,
                .condenser_cooling_water_side_effective_conductance_w_k =
                    value.cooling_water_side_effective_conductance_w_k,
                .condenser_overall_effective_conductance_w_k =
                    value.overall_effective_conductance_w_k,
                .condenser_steam_side_average_heat_transfer_coefficient_w_m2_k =
                    value.steam_side_average_heat_transfer_coefficient_w_m2_k,
                .condenser_cooling_water_side_average_heat_transfer_coefficient_w_m2_k =
                    value.cooling_water_side_average_heat_transfer_coefficient_w_m2_k,
                .condenser_minimum_steam_side_heat_transfer_multiplier =
                    value.minimum_steam_side_heat_transfer_multiplier,
                .condenser_maximum_steam_side_heat_transfer_multiplier =
                    value.maximum_steam_side_heat_transfer_multiplier,
                .condenser_minimum_cooling_water_side_heat_transfer_multiplier =
                    value.minimum_cooling_water_side_heat_transfer_multiplier,
                .condenser_maximum_cooling_water_side_heat_transfer_multiplier =
                    value.maximum_cooling_water_side_heat_transfer_multiplier,
                .condenser_cooling_water_side_average_reynolds_number =
                    value.cooling_water_side_average_reynolds_number,
                .condenser_cooling_water_side_average_prandtl_number =
                    value.cooling_water_side_average_prandtl_number,
                .condenser_cooling_water_side_average_nusselt_number =
                    value.cooling_water_side_average_nusselt_number,
                .condenser_condensation_rate_kg_s =
                    value.condensation_rate_kg_s,
                .condenser_shell_mass_balance_residual_kg_s =
                    value.shell_mass_balance_residual_kg_s,
                .condenser_shell_energy_balance_residual_w =
                    value.shell_energy_balance_residual_w,
                .condenser_noncondensable_mass_balance_residual_kg_s =
                    value.noncondensable_mass_balance_residual_kg_s,
            };
        } else if (const auto* air_removal = dynamic_cast<const devices::
                       CondenserAirRemovalDeviceEquationBlockDefinition*>(
                           model_->equation_blocks[block].get())) {
            const auto& parameters = air_removal->parameters();
            const double command = equation_block_inputs.empty()
                ? parameters.default_command
                : equation_block_inputs[device_input];
            const auto value = devices::evaluate_condenser_air_removal_device(
                parameters,
                current,
                current.device_values[device_value],
                command);
            frame_.devices[block] = {
                .kind = parameters.technology == devices::
                        CondenserAirRemovalTechnology::
                            liquid_ring_vacuum_pump
                    ? EngineeringDeviceKind::liquid_ring_vacuum_pump
                    : EngineeringDeviceKind::steam_jet_air_ejector,
                .air_removal_running_command = value.command,
                .air_removal_suction_noncondensable_partial_pressure_pa =
                    value.suction_noncondensable_partial_pressure_pa,
                .air_removal_available_extraction_capacity_kg_s =
                    value.available_extraction_capacity_kg_s,
                .air_removal_extraction_mass_flow_kg_s =
                    value.extraction_mass_flow_kg_s,
                .air_removal_capacity_residual_kg_s =
                    value.capacity_residual_kg_s,
                .air_removal_motive_steam_pressure_pa =
                    value.motive_steam_pressure_pa,
                .air_removal_motive_steam_capacity_multiplier =
                    value.motive_steam_capacity_multiplier,
                .air_removal_motive_steam_mass_flow_kg_s =
                    value.motive_steam_mass_flow_kg_s,
                .air_removal_motive_steam_specific_enthalpy_j_kg =
                    value.motive_steam_specific_enthalpy_j_kg,
                .air_removal_condensate_return_mass_flow_kg_s =
                    value.condensate_return_mass_flow_kg_s,
                .air_removal_condensate_return_specific_enthalpy_j_kg =
                    value.condensate_return_specific_enthalpy_j_kg,
                .air_removal_ejector_heat_rejection_w =
                    value.ejector_heat_rejection_w,
                .air_removal_electrical_power_w = value.electrical_power_w,
                .air_removal_seal_water_mass_flow_kg_s =
                    value.seal_water_mass_flow_kg_s,
            };
            for (std::size_t referenced = 0U;
                 referenced < block; ++referenced) {
                const auto* referenced_condenser = dynamic_cast<const devices::
                    ShellAndTubeSurfaceCondenserEquationBlockDefinition*>(
                        model_->equation_blocks[referenced].get());
                if (referenced_condenser == nullptr ||
                    referenced_condenser->parameters().first_device_value !=
                        parameters.condenser_parameters.first_device_value) {
                    continue;
                }
                auto& condenser_result = frame_.devices[referenced];
                condenser_result
                    .condenser_noncondensable_extraction_mass_flow_kg_s =
                        value.extraction_mass_flow_kg_s;
                condenser_result
                    .condenser_noncondensable_mass_balance_residual_kg_s +=
                        value.extraction_mass_flow_kg_s;
                const auto suction =
                    devices::evaluate_condenser_air_removal_suction_state(
                        parameters.condenser_parameters, current);
                condenser_result.condenser_shell_energy_balance_residual_w +=
                    value.extraction_mass_flow_kg_s * 1005.0 *
                        suction.saturation_temperature_k -
                    value.condensate_return_mass_flow_kg_s *
                        value.condensate_return_specific_enthalpy_j_kg;
                condenser_result.condenser_shell_mass_balance_residual_kg_s -=
                    value.condensate_return_mass_flow_kg_s;
                break;
            }
        } else if (const auto* steam_generator = dynamic_cast<const devices::
                       PwrUTubeSteamGeneratorEquationBlockDefinition*>(
                           model_->equation_blocks[block].get())) {
            const auto& parameters = steam_generator->parameters();
            const auto value = devices::evaluate_pwr_u_tube_steam_generator(
                parameters,
                previous,
                current,
                outer_step_s,
                equation_block_inputs.empty()
                    ? std::optional<double>{}
                    : std::optional<double>{
                          equation_block_inputs[device_input]});
            frame_.devices[block] = {
                .kind = EngineeringDeviceKind::pwr_u_tube_steam_generator,
                .minimum_wall_temperature_k =
                    value.minimum_wall_temperature_k,
                .maximum_wall_temperature_k =
                    value.maximum_wall_temperature_k,
                .wall_heat_capacity_j_k =
                    parameters.tube_wall_heat_capacity_j_k,
                .steam_generator_primary_segment_count =
                    static_cast<double>(value.primary_segment_count),
                .steam_generator_secondary_riser_segment_count =
                    static_cast<double>(
                        value.secondary_riser_segment_count),
                .steam_generator_secondary_pressure_pa =
                    value.secondary_pressure_pa,
                .steam_generator_saturation_temperature_k =
                    value.secondary_saturation_temperature_k,
                .steam_generator_secondary_liquid_mass_kg =
                    value.secondary_liquid_mass_kg,
                .steam_generator_secondary_vapor_mass_kg =
                    value.secondary_vapor_mass_kg,
                .steam_generator_secondary_total_working_fluid_mass_kg =
                    value.secondary_total_working_fluid_mass_kg,
                .steam_generator_preheater_liquid_mass_kg =
                    value.preheater_liquid_mass_kg,
                .steam_generator_preheater_liquid_enthalpy_j_kg =
                    value.preheater_liquid_enthalpy_j_kg,
                .steam_generator_preheater_liquid_temperature_k =
                    value.preheater_liquid_temperature_k,
                .steam_generator_preheater_to_downcomer_mass_flow_kg_s =
                    value.preheater_to_downcomer_mass_flow_kg_s,
                .steam_generator_separator_liquid_mass_kg =
                    value.separator_liquid_mass_kg,
                .steam_generator_separator_liquid_enthalpy_j_kg =
                    value.separator_liquid_enthalpy_j_kg,
                .steam_generator_separator_liquid_temperature_k =
                    value.separator_liquid_temperature_k,
                .steam_generator_riser_to_separator_liquid_mass_flow_kg_s =
                    value.riser_to_separator_liquid_mass_flow_kg_s,
                .steam_generator_separator_to_downcomer_liquid_mass_flow_kg_s =
                    value.separator_to_downcomer_liquid_mass_flow_kg_s,
                .steam_generator_downcomer_liquid_mass_kg =
                    value.downcomer_liquid_mass_kg,
                .steam_generator_downcomer_liquid_enthalpy_j_kg =
                    value.downcomer_liquid_enthalpy_j_kg,
                .steam_generator_downcomer_liquid_temperature_k =
                    value.downcomer_liquid_temperature_k,
                .steam_generator_downcomer_liquid_density_kg_m3 =
                    value.downcomer_liquid_density_kg_m3,
                .steam_generator_downcomer_to_boiling_mass_flow_kg_s =
                    value.downcomer_to_boiling_mass_flow_kg_s,
                .steam_generator_separator_vapor_pressure_pa =
                    value.separator_vapor_pressure_pa,
                .steam_generator_separator_vapor_mass_kg =
                    value.separator_vapor_mass_kg,
                .steam_generator_separator_vapor_enthalpy_j_kg =
                    value.separator_vapor_enthalpy_j_kg,
                .steam_generator_separator_vapor_temperature_k =
                    value.separator_vapor_temperature_k,
                .steam_generator_riser_to_separator_vapor_mass_flow_kg_s =
                    value.riser_to_separator_vapor_mass_flow_kg_s,
                .steam_generator_true_level_m = value.true_level_m,
                .steam_generator_indicated_level_m = value.indicated_level_m,
                .steam_generator_primary_mass_flow_kg_s =
                    value.primary_mass_flow_kg_s,
                .steam_generator_feedwater_mass_flow_kg_s =
                    value.feedwater_mass_flow_kg_s,
                .steam_generator_steam_mass_flow_kg_s =
                    value.steam_mass_flow_kg_s,
                .steam_generator_blowdown_mass_flow_kg_s =
                    value.blowdown_mass_flow_kg_s,
                .steam_generator_circulation_mass_flow_kg_s =
                    value.circulation_mass_flow_kg_s,
                .steam_generator_riser_void_fraction =
                    value.riser_void_fraction,
                .steam_generator_minimum_riser_segment_void_fraction =
                    value.minimum_riser_segment_void_fraction,
                .steam_generator_maximum_riser_segment_void_fraction =
                    value.maximum_riser_segment_void_fraction,
                .steam_generator_riser_slip_ratio =
                    parameters.riser_slip_ratio,
                .steam_generator_riser_equilibrium_void_fraction =
                    value.riser_equilibrium_void_fraction,
                .steam_generator_riser_outlet_quality =
                    value.riser_outlet_quality,
                .steam_generator_separator_liquid_removal_efficiency =
                    value.separator_liquid_removal_efficiency,
                .steam_generator_separator_equilibrium_vapor_mass_fraction =
                    value.separator_equilibrium_vapor_mass_fraction,
                .steam_generator_steam_vapor_mass_fraction =
                    value.steam_vapor_mass_fraction,
                .steam_generator_steam_liquid_carryover_mass_flow_kg_s =
                    value.steam_liquid_carryover_mass_flow_kg_s,
                .steam_generator_circulation_driving_head_pa =
                    value.circulation_driving_head_pa,
                .steam_generator_downcomer_static_head_pa =
                    value.downcomer_static_head_pa,
                .steam_generator_riser_static_head_pa =
                    value.riser_static_head_pa,
                .steam_generator_downcomer_pressure_drop_pa =
                    value.downcomer_pressure_drop_pa,
                .steam_generator_lower_plenum_pressure_drop_pa =
                    value.lower_plenum_pressure_drop_pa,
                .steam_generator_riser_pressure_drop_pa =
                    value.riser_pressure_drop_pa,
                .steam_generator_circulation_friction_pressure_drop_pa =
                    value.circulation_friction_pressure_drop_pa,
                .steam_generator_circulation_inertia_pressure_pa =
                    value.circulation_inertia_pressure_pa,
                .steam_generator_circulation_pressure_balance_residual_pa =
                    value.circulation_pressure_balance_residual_pa,
                .steam_generator_downcomer_reynolds_number =
                    value.downcomer_reynolds_number,
                .steam_generator_downcomer_darcy_friction_factor =
                    value.downcomer_darcy_friction_factor,
                .steam_generator_riser_reynolds_number =
                    value.riser_reynolds_number,
                .steam_generator_riser_darcy_friction_factor =
                    value.riser_darcy_friction_factor,
                .steam_generator_primary_pressure_drop_pa =
                    value.primary_pressure_drop_pa,
                .steam_generator_feedwater_pressure_drop_pa =
                    value.feedwater_pressure_drop_pa,
                .steam_generator_steam_pressure_drop_pa =
                    value.steam_pressure_drop_pa,
                .steam_generator_blowdown_pressure_drop_pa =
                    value.blowdown_pressure_drop_pa,
                .steam_generator_primary_inlet_enthalpy_j_kg =
                    value.primary_inlet_enthalpy_j_kg,
                .steam_generator_primary_outlet_enthalpy_j_kg =
                    value.primary_outlet_enthalpy_j_kg,
                .steam_generator_feedwater_enthalpy_j_kg =
                    value.feedwater_enthalpy_j_kg,
                .steam_generator_steam_enthalpy_j_kg =
                    value.steam_enthalpy_j_kg,
                .steam_generator_blowdown_enthalpy_j_kg =
                    value.blowdown_enthalpy_j_kg,
                .steam_generator_primary_inlet_temperature_k =
                    value.primary_inlet_temperature_k,
                .steam_generator_primary_outlet_temperature_k =
                    value.primary_outlet_temperature_k,
                .steam_generator_primary_to_wall_heat_w =
                    value.primary_to_wall_heat_w,
                .steam_generator_wall_to_secondary_heat_w =
                    value.wall_to_secondary_heat_w,
                .steam_generator_preheater_heat_w =
                    value.preheater_heat_w,
                .steam_generator_boiling_region_heat_w =
                    value.boiling_region_heat_w,
                .steam_generator_boiling_side_effective_conductance_w_k =
                    value.boiling_side_effective_conductance_w_k,
                .steam_generator_secondary_side_effective_conductance_w_k =
                    value.secondary_side_effective_conductance_w_k,
                .steam_generator_primary_side_effective_conductance_w_k =
                    value.primary_side_effective_conductance_w_k,
                .steam_generator_overall_effective_conductance_w_k =
                    value.overall_effective_conductance_w_k,
                .steam_generator_primary_average_heat_transfer_coefficient_w_m2_k =
                    value.primary_average_heat_transfer_coefficient_w_m2_k,
                .steam_generator_secondary_average_heat_transfer_coefficient_w_m2_k =
                    value.secondary_average_heat_transfer_coefficient_w_m2_k,
                .steam_generator_minimum_boiling_heat_transfer_multiplier =
                    value.minimum_boiling_heat_transfer_multiplier,
                .steam_generator_maximum_boiling_heat_transfer_multiplier =
                    value.maximum_boiling_heat_transfer_multiplier,
                .steam_generator_wall_energy_storage_rate_w =
                    value.wall_energy_storage_rate_w,
                .steam_generator_evaporation_heat_w =
                    value.evaporation_heat_w,
                .steam_generator_evaporation_rate_kg_s =
                    value.evaporation_rate_kg_s,
                .steam_generator_secondary_mass_balance_residual_kg_s =
                    value.secondary_mass_balance_residual_kg_s,
                .steam_generator_secondary_energy_balance_residual_w =
                    value.secondary_energy_balance_residual_w,
                .steam_generator_preheater_mass_balance_residual_kg_s =
                    value.preheater_mass_balance_residual_kg_s,
                .steam_generator_preheater_energy_balance_residual_w =
                    value.preheater_energy_balance_residual_w,
                .steam_generator_separator_mass_balance_residual_kg_s =
                    value.separator_mass_balance_residual_kg_s,
                .steam_generator_separator_energy_balance_residual_w =
                    value.separator_energy_balance_residual_w,
                .steam_generator_downcomer_mass_balance_residual_kg_s =
                    value.downcomer_mass_balance_residual_kg_s,
                .steam_generator_downcomer_energy_balance_residual_w =
                    value.downcomer_energy_balance_residual_w,
                .steam_generator_separator_vapor_mass_balance_residual_kg_s =
                    value.separator_vapor_mass_balance_residual_kg_s,
                .steam_generator_separator_vapor_energy_balance_residual_w =
                    value.separator_vapor_energy_balance_residual_w,
                .steam_generator_separator_carryover_response_residual =
                    value.separator_carryover_response_residual,
                .steam_generator_heat_balance_residual_w =
                    value.heat_balance_residual_w,
            };
        } else {
            throw std::invalid_argument(
                "engineering results do not support this equation-block type");
        }
        device_value +=
            model_->equation_blocks[block]->descriptor().variables.size();
        device_input +=
            model_->equation_blocks[block]->descriptor().inputs.size();
    }
    return frame_;
}

}  // namespace pts::model
