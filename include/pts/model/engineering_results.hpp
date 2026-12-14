#pragma once

#include "pts/core/state.hpp"
#include "pts/solver/five_equation_network.hpp"
#include "pts/thermo/phase_state.hpp"

#include <array>
#include <optional>
#include <span>
#include <string_view>
#include <vector>

namespace pts::model {

struct EngineeringNodeResult {
    double pressure_pa{};
    double vapor_volume_fraction{};
    double vapor_mass_fraction{};
    int vapor_present{};
    int liquid_present{};
    double saturation_temperature_k{};
    double vapor_temperature_k{};
    double liquid_temperature_k{};
    double vapor_superheat_k{};
    double liquid_subcooling_k{};
    double phase_temperature_difference_k{};
    double vapor_density_kg_m3{};
    double liquid_density_kg_m3{};
    double mixture_density_kg_m3{};
    double vapor_mass_kg{};
    double liquid_mass_kg{};
    double total_mass_kg{};
    double mixture_specific_enthalpy_j_kg{};
};

// Stable node measurement identifiers intentionally match the engineering
// result CSV field names. Runtime controllers and result output therefore use
// one physical signal vocabulary instead of maintaining separate lists.
enum class EngineeringNodeMeasurement {
    pressure_pa,
    vapor_volume_fraction,
    vapor_mass_fraction,
    vapor_present,
    liquid_present,
    saturation_temperature_k,
    vapor_temperature_k,
    liquid_temperature_k,
    vapor_superheat_k,
    liquid_subcooling_k,
    phase_temperature_difference_k,
    vapor_density_kg_m3,
    liquid_density_kg_m3,
    mixture_density_kg_m3,
    vapor_mass_kg,
    liquid_mass_kg,
    total_mass_kg,
    mixture_specific_enthalpy_j_kg,
};

[[nodiscard]] std::optional<EngineeringNodeMeasurement>
engineering_node_measurement_from_id(std::string_view id) noexcept;

[[nodiscard]] std::string_view engineering_node_measurement_unit(
    EngineeringNodeMeasurement measurement) noexcept;

[[nodiscard]] EngineeringNodeResult make_engineering_node_result(
    const core::NodeState& state,
    double volume_m3,
    const thermo::PhaseState& vapor,
    const thermo::PhaseState& liquid,
    const thermo::SaturationState& saturation);

[[nodiscard]] double engineering_node_measurement_value(
    const EngineeringNodeResult& result,
    EngineeringNodeMeasurement measurement) noexcept;

struct EngineeringFlowResult {
    double total_mass_flow_kg_s{};
    double vapor_mass_flow_kg_s{};
    double liquid_mass_flow_kg_s{};
    double mass_flux_kg_m2_s{};
    double mixture_volumetric_flux_m_s{};
    double vapor_velocity_m_s{};
    double liquid_velocity_m_s{};
    double mixture_density_kg_m3{};
    double mixture_dynamic_viscosity_pa_s{};
    double reynolds_number{};
    double darcy_friction_factor{};
    double endpoint_pressure_difference_pa{};
    double friction_local_pressure_loss_pa{};
    double gravity_pressure_pa{};
    double outer_cycle_inertia_pressure_pa{};
    double modeled_pressure_difference_pa{};
    double outer_momentum_balance_residual_pa{};
    double distribution_parameter{};
    double drift_velocity_m_s{};
    double vapor_enthalpy_flow_w{};
    double liquid_enthalpy_flow_w{};
};

// Stable flow-path control identifiers.  The identifiers intentionally match
// the engineering-result CSV columns.  Homogeneous two-phase paths support the
// unprefixed fields; single-phase compressible connections support the
// compressible_* fields.  Endpoint temperatures remain result-only because
// obtaining them can require an additional property lookup.
enum class EngineeringFlowMeasurement {
    total_mass_flow_kg_s,
    vapor_mass_flow_kg_s,
    liquid_mass_flow_kg_s,
    mass_flux_kg_m2_s,
    mixture_volumetric_flux_m_s,
    vapor_velocity_m_s,
    liquid_velocity_m_s,
    mixture_density_kg_m3,
    mixture_dynamic_viscosity_pa_s,
    reynolds_number,
    darcy_friction_factor,
    endpoint_pressure_difference_pa,
    friction_local_pressure_loss_pa,
    gravity_pressure_pa,
    outer_cycle_inertia_pressure_pa,
    modeled_pressure_difference_pa,
    outer_momentum_balance_residual_pa,
    distribution_parameter,
    drift_velocity_m_s,
    vapor_enthalpy_flow_w,
    liquid_enthalpy_flow_w,
    compressible_mass_flow_kg_s,
    compressible_upwind_specific_enthalpy_j_kg,
    compressible_enthalpy_flow_w,
    compressible_from_pressure_pa,
    compressible_to_pressure_pa,
    compressible_endpoint_pressure_difference_pa,
    compressible_linear_resistance_pressure_loss_pa,
    compressible_valve_pressure_loss_pa,
    compressible_outer_cycle_inertia_pressure_pa,
    compressible_momentum_balance_residual_pa,
};

[[nodiscard]] std::optional<EngineeringFlowMeasurement>
engineering_flow_measurement_from_id(std::string_view id) noexcept;
[[nodiscard]] std::string_view engineering_flow_measurement_unit(
    EngineeringFlowMeasurement measurement) noexcept;
[[nodiscard]] bool engineering_flow_measurement_supported(
    solver::CommittedFlowObservationKind kind,
    EngineeringFlowMeasurement measurement) noexcept;
[[nodiscard]] double engineering_flow_measurement_value(
    const solver::CommittedFlowObservation& observation,
    EngineeringFlowMeasurement measurement) noexcept;
[[nodiscard]] double engineering_flow_measurement_value(
    const EngineeringFlowResult& result,
    EngineeringFlowMeasurement measurement) noexcept;

struct EngineeringWallResult {
    double temperature_k{};
    double wall_to_vapor_heat_w{};
    double wall_to_liquid_heat_w{};
    double wall_to_fluid_heat_w{};
    double stored_thermal_energy_j{};
};

enum class EngineeringDeviceKind {
    actuated_regulating_valve,
    check_valve,
    double_inertia_torsional_shaft,
    electrical_machine,
    ideal_shaft_connection,
    single_phase_compressible_control_volume,
    electric_heater,
    single_phase_heat_receiver,
    lumped_thermal,
    single_phase_compressible_flow_connection,
    compressible_gas_compressor,
    compressible_gas_turbine,
    two_phase_control_volume,
    surge_tank,
    deaerator,
    two_phase_flow_connection,
    thermal_capacitance,
    finite_thermal_connection,
    steam_turbine_stage_group,
    moisture_separator_reheater,
    closed_feedwater_heater,
    centrifugal_pump,
    two_stream_heat_exchanger,
    drain_cooler,
    multi_medium_heat_exchanger,
    once_through_steam_generator,
    shell_and_tube_surface_condenser,
    steam_jet_air_ejector,
    liquid_ring_vacuum_pump,
    pwr_u_tube_steam_generator,
    immersed_reboiler,
};

struct EngineeringDeviceResult {
    EngineeringDeviceKind kind{EngineeringDeviceKind::actuated_regulating_valve};
    std::vector<double> lumped_state;
    std::array<double,30> reboiler_output{};
    double opening{};
    double inherent_relative_flow_coefficient{};
    double effective_relative_flow_coefficient{};
    double local_loss_coefficient{};
    int leakage_limited{};
    int check_valve_open{};
    double switch_count{};
    double active_relative_flow_coefficient{};
    double opening_differential_pressure_pa{};
    double closing_differential_pressure_pa{};
    double water_hammer_pressure_pa{};
    double estimated_upstream_peak_pressure_pa{};
    double estimated_downstream_minimum_pressure_pa{};
    double closure_reverse_velocity_m_s{};
    double driver_speed_rad_s{};
    double load_speed_rad_s{};
    double driver_speed_rpm{};
    double load_speed_rpm{};
    double relative_angle_rad{};
    double speed_difference_rad_s{};
    double transmitted_torque_nm{};
    double elastic_energy_j{};
    double damping_loss_w{};
    double driver_side_transmitted_power_w{};
    double load_side_transmitted_power_w{};
    int brake_commanded{};
    int brake_locked{};
    double brake_engagement_speed_rpm{};
    double maximum_brake_torque_nm{};
    double driver_brake_reaction_torque_nm{};
    double load_brake_reaction_torque_nm{};
    double brake_reaction_power_w{};
    double from_speed_rad_s{};
    double to_speed_rad_s{};
    double speed_mismatch_rad_s{};
    double from_equation_torque_nm{};
    double to_equation_torque_nm{};
    double from_side_power_w{};
    double to_side_power_w{};
    double connection_power_balance_w{};
    double compressible_pressure_pa{};
    double compressible_specific_enthalpy_j_kg{};
    double compressible_temperature_k{};
    double compressible_density_kg_m3{};
    double compressible_specific_internal_energy_j_kg{};
    double compressible_stored_mass_kg{};
    double compressible_stored_internal_energy_j{};
    double compressible_external_heat_w{};
    double compressible_mass_storage_rate_kg_s{};
    double compressible_internal_energy_storage_rate_w{};
    double electric_heater_useful_electrical_power_w{};
    double electric_heater_structure_temperature_k{};
    double electric_heater_structure_heat_capacity_j_k{};
    double electric_heater_structure_to_fluid_conductance_w_k{};
    double electric_heater_characteristic_mass_flow_kg_s{};
    double electric_heater_heat_transfer_conductance_multiplier{1.0};
    double electric_heater_actual_structure_to_fluid_conductance_w_k{};
    double electric_heater_reynolds_number{};
    double electric_heater_prandtl_number{};
    double electric_heater_nusselt_number{};
    double electric_heater_structure_to_fluid_heat_w{};
    double electric_heater_structure_stored_thermal_energy_j{};
    double electric_heater_structure_energy_storage_rate_w{};
    double electric_heater_thermal_balance_residual_w{};
    double heat_receiver_structure_heat_input_w{};
    double compressible_mass_flow_kg_s{};
    double compressible_upwind_specific_enthalpy_j_kg{};
    double compressible_enthalpy_flow_w{};
    double compressible_from_pressure_pa{};
    double compressible_to_pressure_pa{};
    double compressible_from_temperature_k{};
    double compressible_to_temperature_k{};
    double compressible_endpoint_pressure_difference_pa{};
    double compressible_linear_resistance_pressure_loss_pa{};
    double compressible_valve_pressure_loss_pa{};
    double compressible_outer_cycle_inertia_pressure_pa{};
    double compressible_momentum_balance_residual_pa{};
    double pressure_pa{};
    double vapor_volume_fraction{};
    double vapor_mass_fraction{};
    // Phase mode uses the same stable code as the public pipe-segment mode:
    // 0 = two phase, 1 = liquid only, 2 = vapor only.
    int phase_mode{};
    int vapor_present{};
    int liquid_present{};
    double vapor_wall_heat_w{};
    double liquid_wall_heat_w{};
    double wall_heat_w{};
    double vapor_enthalpy_j_kg{};
    double liquid_enthalpy_j_kg{};
    double vapor_temperature_k{};
    double liquid_temperature_k{};
    double vapor_density_kg_m3{};
    double liquid_density_kg_m3{};
    double vapor_mass_kg{};
    double liquid_mass_kg{};
    double total_mass_kg{};
    double vapor_internal_energy_j{};
    double liquid_internal_energy_j{};
    double total_internal_energy_j{};
    double surge_tank_cover_gas_pressure_pa{};
    double surge_tank_liquid_level_m{};
    double surge_tank_liquid_volume_m3{};
    double surge_tank_cover_gas_volume_m3{};
    double surge_tank_liquid_mass_kg{};
    double surge_tank_liquid_temperature_k{};
    double surge_tank_liquid_enthalpy_j_kg{};
    double surge_tank_liquid_density_kg_m3{};
    double surge_tank_liquid_internal_energy_j{};
    double surge_tank_liquid_mass_storage_rate_kg_s{};
    double surge_tank_liquid_energy_storage_rate_w{};
    double surge_tank_cover_gas_compression_power_w{};
    double surge_tank_cover_gas_law_residual_pa{};
    double surge_tank_minimum_port_pressure_pa{};
    double surge_tank_maximum_port_pressure_pa{};
    double deaerator_pressure_pa{};
    double deaerator_saturation_temperature_k{};
    double deaerator_liquid_temperature_k{};
    double deaerator_liquid_level_m{};
    double deaerator_liquid_level_fraction{};
    double deaerator_liquid_volume_m3{};
    double deaerator_steam_volume_m3{};
    double deaerator_liquid_mass_kg{};
    double deaerator_steam_mass_kg{};
    double deaerator_total_fluid_mass_kg{};
    double deaerator_total_internal_energy_j{};
    double deaerator_total_mass_storage_rate_kg_s{};
    double deaerator_total_energy_storage_rate_w{};
    double deaerator_liquid_mass_storage_rate_kg_s{};
    double deaerator_steam_mass_storage_rate_kg_s{};
    double deaerator_liquid_energy_storage_rate_w{};
    double deaerator_steam_energy_storage_rate_w{};
    double deaerator_phase_change_mass_flow_kg_s{};
    double deaerator_direct_contact_heat_transfer_w{};
    double deaerator_liquid_enthalpy_j_kg{};
    double deaerator_vapor_enthalpy_j_kg{};
    double deaerator_equilibrium_liquid_enthalpy_residual_j_kg{};
    double deaerator_equilibrium_vapor_enthalpy_residual_j_kg{};
    bool deaerator_outlet_hydrostatic_enabled{};
    double deaerator_liquid_outlet_pressure_pa{};
    double deaerator_hydrostatic_pressure_pa{};
    double total_mass_flow_kg_s{};
    double vapor_mass_flow_kg_s{};
    double liquid_mass_flow_kg_s{};
    double mass_flux_kg_m2_s{};
    double mixture_volumetric_flux_m_s{};
    double vapor_velocity_m_s{};
    double liquid_velocity_m_s{};
    double mixture_density_kg_m3{};
    double mixture_dynamic_viscosity_pa_s{};
    double reynolds_number{};
    double darcy_friction_factor{};
    double endpoint_pressure_difference_pa{};
    double friction_local_pressure_loss_pa{};
    double gravity_pressure_pa{};
    double outer_cycle_inertia_pressure_pa{};
    double modeled_pressure_difference_pa{};
    double outer_momentum_balance_residual_pa{};
    double distribution_parameter{};
    double drift_velocity_m_s{};
    double vapor_enthalpy_flow_w{};
    double liquid_enthalpy_flow_w{};
    double temperature_k{};
    double stored_thermal_energy_j{};
    double from_temperature_k{};
    double to_temperature_k{};
    double temperature_difference_k{};
    double heat_flow_w{};
    double constitutive_residual_w{};
    double conductance_w_k{};
    double admission_fraction{};
    double capacity_mass_flow_kg_s{};
    double inlet_pressure_pa{};
    double outlet_pressure_pa{};
    double expansion_pressure_ratio{};
    double shaft_speed_rad_s{};
    double shaft_speed_rpm{};
    double isentropic_enthalpy_drop_j_kg{};
    double actual_enthalpy_drop_j_kg{};
    double exhaust_enthalpy_j_kg{};
    double isentropic_efficiency{};
    double effective_isentropic_efficiency{};
    double wetness_efficiency_factor{};
    double mechanical_efficiency{};
    double fluid_power_w{};
    double shaft_power_w{};
    double mechanical_loss_w{};
    double mass_flow_residual_kg_s{};
    double power_residual_w{};
    double compressor_pressure_ratio{};
    double compressor_corrected_speed_ratio{};
    double compressor_corrected_mass_flow_ratio{};
    double compressor_isentropic_specific_work_j_kg{};
    double compressor_actual_specific_work_j_kg{};
    double compressor_outlet_enthalpy_j_kg{};
    double compressor_required_shaft_power_w{};
    double compressor_pressure_ratio_residual_pa{};
    double gas_turbine_corrected_speed_ratio{};
    double gas_turbine_corrected_mass_flow_ratio{};
    double gas_turbine_delivered_shaft_power_w{};
    double gas_turbine_pressure_ratio_residual_pa{};
    double inlet_vapor_mass_fraction{};
    double outlet_vapor_mass_fraction{};
    int inlet_wet_steam_alarm_active{};
    double msr_wet_steam_inlet_pressure_pa{};
    double msr_wet_steam_inlet_mass_flow_kg_s{};
    double msr_wet_steam_inlet_vapor_mass_fraction{};
    double msr_separated_drain_mass_flow_kg_s{};
    double msr_reheated_steam_outlet_pressure_pa{};
    double msr_reheated_steam_mass_flow_kg_s{};
    double msr_reheated_steam_enthalpy_j_kg{};
    double msr_reheated_steam_temperature_k{};
    double msr_reheated_steam_vapor_mass_fraction{};
    double msr_heating_steam_inlet_pressure_pa{};
    double msr_heating_steam_mass_flow_kg_s{};
    double msr_heating_steam_inlet_vapor_mass_fraction{};
    double msr_heating_drain_outlet_pressure_pa{};
    double msr_heating_drain_mass_flow_kg_s{};
    double msr_heating_drain_enthalpy_j_kg{};
    double msr_heating_drain_vapor_mass_fraction{};
    double msr_reheat_heat_transfer_w{};
    double msr_main_steam_capacity_mass_flow_kg_s{};
    double msr_heating_steam_capacity_mass_flow_kg_s{};
    double msr_main_steam_capacity_residual_kg_s{};
    double msr_separator_residual_kg_s{};
    double msr_main_steam_mass_balance_residual_kg_s{};
    double msr_heating_steam_capacity_residual_kg_s{};
    double msr_heating_steam_mass_balance_residual_kg_s{};
    double msr_total_mass_balance_residual_kg_s{};
    double msr_total_energy_balance_residual_w{};
    double fwh_extraction_steam_inlet_pressure_pa{};
    double fwh_extraction_steam_mass_flow_kg_s{};
    double fwh_extraction_steam_vapor_mass_fraction{};
    double fwh_extraction_steam_temperature_k{};
    double fwh_drain_outlet_pressure_pa{};
    double fwh_drain_mass_flow_kg_s{};
    double fwh_drain_enthalpy_j_kg{};
    double fwh_drain_temperature_k{};
    double fwh_drain_vapor_mass_fraction{};
    double fwh_feedwater_inlet_mass_flow_kg_s{};
    double fwh_feedwater_outlet_mass_flow_kg_s{};
    double fwh_feedwater_inlet_enthalpy_j_kg{};
    double fwh_feedwater_outlet_enthalpy_j_kg{};
    double fwh_feedwater_inlet_temperature_k{};
    double fwh_feedwater_outlet_temperature_k{};
    double fwh_feedwater_outlet_liquid_mass_fraction{};
    double fwh_heat_transfer_w{};
    double fwh_terminal_temperature_difference_k{};
    double fwh_steam_capacity_mass_flow_kg_s{};
    double fwh_feedwater_capacity_mass_flow_kg_s{};
    double fwh_steam_capacity_residual_kg_s{};
    double fwh_steam_mass_balance_residual_kg_s{};
    double fwh_feedwater_capacity_residual_kg_s{};
    double fwh_feedwater_mass_balance_residual_kg_s{};
    double fwh_total_mass_balance_residual_kg_s{};
    double fwh_total_energy_balance_residual_w{};
    int fwh_dynamic_shell_enabled{};
    double fwh_shell_pressure_pa{};
    double fwh_shell_saturation_temperature_k{};
    double fwh_drain_liquid_level_m{};
    double fwh_drain_liquid_level_fraction{};
    double fwh_shell_liquid_mass_kg{};
    double fwh_shell_vapor_mass_kg{};
    double fwh_shell_total_fluid_mass_kg{};
    double fwh_shell_total_internal_energy_j{};
    double fwh_shell_total_mass_storage_rate_kg_s{};
    double fwh_shell_total_energy_storage_rate_w{};
    double fwh_shell_liquid_enthalpy_j_kg{};
    double fwh_shell_vapor_enthalpy_j_kg{};
    double fwh_condensation_mass_flow_kg_s{};
    double fwh_drain_valve_opening{};
    double fwh_drain_capacity_mass_flow_kg_s{};
    double volume_flow_m3_s{};
    int pump_operating_quadrant{};
    double uncavitated_head_m{};
    double developed_head_m{};
    double pump_pressure_rise_pa{};
    double head_residual_pa{};
    double hydraulic_efficiency{};
    double outlet_liquid_enthalpy_j_kg{};
    double hydraulic_power_w{};
    double fluid_energy_power_w{};
    double efficiency_loss_w{};
    double pump_shaft_fluid_power_residual_w{};
    double pump_inlet_liquid_enthalpy_flow_w{};
    double pump_outlet_liquid_enthalpy_flow_w{};
    int pump_energy_conversion_valid{};
    double inlet_liquid_mass_fraction{};
    double outlet_liquid_mass_fraction{};
    double inlet_vapor_pressure_pa{};
    double available_npsh_m{};
    double required_npsh_m{};
    double cavitation_head_factor{};
    int cavitation_active{};
    double heat_exchanger_segment_count{};
    int heat_exchanger_counter_current{};
    double hot_mass_flow_kg_s{};
    double cold_mass_flow_kg_s{};
    double hot_pressure_drop_pa{};
    double cold_pressure_drop_pa{};
    double hot_inlet_enthalpy_j_kg{};
    double hot_outlet_enthalpy_j_kg{};
    double cold_inlet_enthalpy_j_kg{};
    double cold_outlet_enthalpy_j_kg{};
    double hot_inlet_temperature_k{};
    double hot_outlet_temperature_k{};
    double cold_inlet_temperature_k{};
    double cold_outlet_temperature_k{};
    double hot_side_heat_transfer_w{};
    double cold_side_heat_transfer_w{};
    double wall_energy_storage_rate_w{};
    double heat_balance_residual_w{};
    double minimum_wall_temperature_k{};
    double maximum_wall_temperature_k{};
    double hot_side_conductance_w_k{};
    double cold_side_conductance_w_k{};
    double overall_effective_conductance_w_k{};
    double hot_average_heat_transfer_coefficient_w_m2_k{};
    double cold_average_heat_transfer_coefficient_w_m2_k{};
    double hot_average_reynolds_number{};
    double cold_average_reynolds_number{};
    double hot_average_prandtl_number{};
    double cold_average_prandtl_number{};
    double hot_average_nusselt_number{};
    double cold_average_nusselt_number{};
    double wall_heat_capacity_j_k{};
    double once_through_segment_count{};
    int once_through_counter_current{};
    double once_through_primary_mass_flow_kg_s{};
    double once_through_feedwater_mass_flow_kg_s{};
    double once_through_steam_mass_flow_kg_s{};
    double once_through_primary_pressure_drop_pa{};
    double once_through_secondary_pressure_drop_pa{};
    double once_through_primary_inlet_enthalpy_j_kg{};
    double once_through_primary_outlet_enthalpy_j_kg{};
    double once_through_feedwater_enthalpy_j_kg{};
    double once_through_steam_enthalpy_j_kg{};
    double once_through_primary_inlet_temperature_k{};
    double once_through_primary_outlet_temperature_k{};
    double once_through_feedwater_temperature_k{};
    double once_through_steam_temperature_k{};
    double once_through_steam_vapor_mass_fraction{};
    double once_through_steam_void_fraction{};
    double once_through_primary_to_wall_heat_w{};
    double once_through_wall_to_secondary_heat_w{};
    double once_through_wall_energy_storage_rate_w{};
    double once_through_feedwater_preheat_heat_w{};
    double once_through_evaporation_heat_w{};
    double once_through_superheater_heat_w{};
    double once_through_secondary_effective_conductance_w_k{};
    double once_through_primary_effective_conductance_w_k{};
    double once_through_overall_effective_conductance_w_k{};
    double once_through_primary_average_heat_transfer_coefficient_w_m2_k{};
    double once_through_secondary_average_heat_transfer_coefficient_w_m2_k{};
    double once_through_minimum_secondary_heat_transfer_multiplier{};
    double once_through_maximum_secondary_heat_transfer_multiplier{};
    double once_through_secondary_mass_balance_residual_kg_s{};
    double once_through_secondary_energy_balance_residual_w{};
    double once_through_heat_balance_residual_w{};
    std::array<double, 8U> once_through_segment_pressure_pa{};
    std::array<double, 8U> once_through_segment_enthalpy_j_kg{};
    std::array<double, 8U> once_through_segment_temperature_k{};
    std::array<double, 8U> once_through_segment_vapor_mass_fraction{};
    std::array<double, 8U> once_through_segment_void_fraction{};
    std::array<double, 8U> once_through_segment_working_fluid_mass_kg{};
    std::array<double, 8U> once_through_primary_segment_outlet_enthalpy_j_kg{};
    std::array<double, 8U> once_through_primary_segment_heat_w{};
    std::array<double, 8U> once_through_segment_heat_w{};
    std::array<double, 8U>
        once_through_segment_heat_transfer_multiplier{};
    std::array<double, 8U> once_through_wall_temperature_k{};
    double condenser_tube_pass_count{};
    double condenser_segments_per_pass{};
    double condenser_shell_pressure_pa{};
    double condenser_steam_partial_pressure_pa{};
    double condenser_noncondensable_partial_pressure_pa{};
    double condenser_noncondensable_gas_mass_kg{};
    double condenser_noncondensable_pressure_fraction{};
    double condenser_noncondensable_heat_transfer_multiplier{1.0};
    double condenser_noncondensable_ingress_mass_flow_kg_s{};
    double condenser_noncondensable_extraction_mass_flow_kg_s{};
    double condenser_saturation_temperature_k{};
    double condenser_hotwell_liquid_mass_kg{};
    double condenser_hotwell_level_m{};
    double condenser_shell_vapor_mass_kg{};
    double condenser_steam_mass_flow_kg_s{};
    double condenser_condensate_mass_flow_kg_s{};
    double condenser_cooling_water_mass_flow_kg_s{};
    double condenser_steam_pressure_drop_pa{};
    double condenser_condensate_pressure_drop_pa{};
    double condenser_cooling_water_pressure_drop_pa{};
    double condenser_inlet_steam_enthalpy_j_kg{};
    double condenser_condensate_enthalpy_j_kg{};
    double condenser_cooling_water_inlet_enthalpy_j_kg{};
    double condenser_cooling_water_outlet_enthalpy_j_kg{};
    double condenser_cooling_water_inlet_temperature_k{};
    double condenser_cooling_water_outlet_temperature_k{};
    double condenser_shell_to_wall_heat_w{};
    double condenser_wall_to_cooling_water_heat_w{};
    double condenser_wall_energy_storage_rate_w{};
    double condenser_steam_side_effective_conductance_w_k{};
    double condenser_cooling_water_side_effective_conductance_w_k{};
    double condenser_overall_effective_conductance_w_k{};
    double condenser_steam_side_average_heat_transfer_coefficient_w_m2_k{};
    double condenser_cooling_water_side_average_heat_transfer_coefficient_w_m2_k{};
    double condenser_minimum_steam_side_heat_transfer_multiplier{};
    double condenser_maximum_steam_side_heat_transfer_multiplier{};
    double condenser_minimum_cooling_water_side_heat_transfer_multiplier{};
    double condenser_maximum_cooling_water_side_heat_transfer_multiplier{};
    double condenser_cooling_water_side_average_reynolds_number{};
    double condenser_cooling_water_side_average_prandtl_number{};
    double condenser_cooling_water_side_average_nusselt_number{};
    double condenser_condensation_rate_kg_s{};
    double condenser_shell_mass_balance_residual_kg_s{};
    double condenser_shell_energy_balance_residual_w{};
    double condenser_noncondensable_mass_balance_residual_kg_s{};
    double air_removal_running_command{};
    double air_removal_suction_noncondensable_partial_pressure_pa{};
    double air_removal_available_extraction_capacity_kg_s{};
    double air_removal_extraction_mass_flow_kg_s{};
    double air_removal_capacity_residual_kg_s{};
    double air_removal_motive_steam_pressure_pa{};
    double air_removal_motive_steam_capacity_multiplier{};
    double air_removal_motive_steam_mass_flow_kg_s{};
    double air_removal_motive_steam_specific_enthalpy_j_kg{};
    double air_removal_condensate_return_mass_flow_kg_s{};
    double air_removal_condensate_return_specific_enthalpy_j_kg{};
    double air_removal_ejector_heat_rejection_w{};
    double air_removal_electrical_power_w{};
    double air_removal_seal_water_mass_flow_kg_s{};
    double steam_generator_primary_segment_count{};
    double steam_generator_secondary_riser_segment_count{};
    double steam_generator_secondary_pressure_pa{};
    double steam_generator_saturation_temperature_k{};
    double steam_generator_secondary_liquid_mass_kg{};
    double steam_generator_secondary_vapor_mass_kg{};
    double steam_generator_secondary_total_working_fluid_mass_kg{};
    double steam_generator_preheater_liquid_mass_kg{};
    double steam_generator_preheater_liquid_enthalpy_j_kg{};
    double steam_generator_preheater_liquid_temperature_k{};
    double steam_generator_preheater_to_downcomer_mass_flow_kg_s{};
    double steam_generator_separator_liquid_mass_kg{};
    double steam_generator_separator_liquid_enthalpy_j_kg{};
    double steam_generator_separator_liquid_temperature_k{};
    double steam_generator_riser_to_separator_liquid_mass_flow_kg_s{};
    double steam_generator_separator_to_downcomer_liquid_mass_flow_kg_s{};
    double steam_generator_downcomer_liquid_mass_kg{};
    double steam_generator_downcomer_liquid_enthalpy_j_kg{};
    double steam_generator_downcomer_liquid_temperature_k{};
    double steam_generator_downcomer_liquid_density_kg_m3{};
    double steam_generator_downcomer_to_boiling_mass_flow_kg_s{};
    double steam_generator_separator_vapor_pressure_pa{};
    double steam_generator_separator_vapor_mass_kg{};
    double steam_generator_separator_vapor_enthalpy_j_kg{};
    double steam_generator_separator_vapor_temperature_k{};
    double steam_generator_riser_to_separator_vapor_mass_flow_kg_s{};
    double steam_generator_true_level_m{};
    double steam_generator_indicated_level_m{};
    double steam_generator_primary_mass_flow_kg_s{};
    double steam_generator_feedwater_mass_flow_kg_s{};
    double steam_generator_steam_mass_flow_kg_s{};
    double steam_generator_blowdown_mass_flow_kg_s{};
    double steam_generator_circulation_mass_flow_kg_s{};
    double steam_generator_riser_void_fraction{};
    double steam_generator_minimum_riser_segment_void_fraction{};
    double steam_generator_maximum_riser_segment_void_fraction{};
    double steam_generator_riser_slip_ratio{};
    double steam_generator_riser_equilibrium_void_fraction{};
    double steam_generator_riser_outlet_quality{};
    double steam_generator_separator_liquid_removal_efficiency{};
    double steam_generator_separator_equilibrium_vapor_mass_fraction{};
    double steam_generator_steam_vapor_mass_fraction{};
    double steam_generator_steam_liquid_carryover_mass_flow_kg_s{};
    double steam_generator_circulation_driving_head_pa{};
    double steam_generator_downcomer_static_head_pa{};
    double steam_generator_riser_static_head_pa{};
    double steam_generator_downcomer_pressure_drop_pa{};
    double steam_generator_lower_plenum_pressure_drop_pa{};
    double steam_generator_riser_pressure_drop_pa{};
    double steam_generator_circulation_friction_pressure_drop_pa{};
    double steam_generator_circulation_inertia_pressure_pa{};
    double steam_generator_circulation_pressure_balance_residual_pa{};
    double steam_generator_downcomer_reynolds_number{};
    double steam_generator_downcomer_darcy_friction_factor{};
    double steam_generator_riser_reynolds_number{};
    double steam_generator_riser_darcy_friction_factor{};
    double steam_generator_primary_pressure_drop_pa{};
    double steam_generator_feedwater_pressure_drop_pa{};
    double steam_generator_steam_pressure_drop_pa{};
    double steam_generator_blowdown_pressure_drop_pa{};
    double steam_generator_primary_inlet_enthalpy_j_kg{};
    double steam_generator_primary_outlet_enthalpy_j_kg{};
    double steam_generator_feedwater_enthalpy_j_kg{};
    double steam_generator_steam_enthalpy_j_kg{};
    double steam_generator_blowdown_enthalpy_j_kg{};
    double steam_generator_primary_inlet_temperature_k{};
    double steam_generator_primary_outlet_temperature_k{};
    double steam_generator_primary_to_wall_heat_w{};
    double steam_generator_wall_to_secondary_heat_w{};
    double steam_generator_preheater_heat_w{};
    double steam_generator_boiling_region_heat_w{};
    double steam_generator_boiling_side_effective_conductance_w_k{};
    double steam_generator_secondary_side_effective_conductance_w_k{};
    double steam_generator_primary_side_effective_conductance_w_k{};
    double steam_generator_overall_effective_conductance_w_k{};
    double steam_generator_primary_average_heat_transfer_coefficient_w_m2_k{};
    double steam_generator_secondary_average_heat_transfer_coefficient_w_m2_k{};
    double steam_generator_minimum_boiling_heat_transfer_multiplier{};
    double steam_generator_maximum_boiling_heat_transfer_multiplier{};
    double steam_generator_wall_energy_storage_rate_w{};
    double steam_generator_evaporation_heat_w{};
    double steam_generator_evaporation_rate_kg_s{};
    double steam_generator_secondary_mass_balance_residual_kg_s{};
    double steam_generator_secondary_energy_balance_residual_w{};
    double steam_generator_preheater_mass_balance_residual_kg_s{};
    double steam_generator_preheater_energy_balance_residual_w{};
    double steam_generator_separator_mass_balance_residual_kg_s{};
    double steam_generator_separator_energy_balance_residual_w{};
    double steam_generator_downcomer_mass_balance_residual_kg_s{};
    double steam_generator_downcomer_energy_balance_residual_w{};
    double steam_generator_separator_vapor_mass_balance_residual_kg_s{};
    double steam_generator_separator_vapor_energy_balance_residual_w{};
    double steam_generator_separator_carryover_response_residual{};
    double steam_generator_heat_balance_residual_w{};
    bool has_resistive_generator{};
    std::array<double,9> generator_electrical{};
    std::array<double,10> electrical_machine{};
};

struct EngineeringResultFrame {
    std::vector<EngineeringNodeResult> nodes;
    std::vector<EngineeringFlowResult> flows;
    std::vector<EngineeringWallResult> walls;
    std::vector<EngineeringDeviceResult> devices;
};

[[nodiscard]] double engineering_flow_measurement_value(
    const EngineeringDeviceResult& result,
    EngineeringFlowMeasurement measurement) noexcept;

class EngineeringResultEvaluator {
public:
    explicit EngineeringResultEvaluator(const solver::BasicNetworkModel& model);

    // Flow inertia and momentum-balance diagnostics use the difference between
    // current and previous outer-cycle committed states. When the nonlinear
    // solver used internal substeps, these columns remain outer-cycle engineering
    // diagnostics rather than the final internal-substep residual.
    // Supply committed thermal observations during transient output: heater
    // heat/storage/residual rates then use accepted-substep time averages,
    // while transport descriptors use the final accepted substep. The empty
    // default is for initial-state/static evaluation without a committed step.
    [[nodiscard]] const EngineeringResultFrame& evaluate(
        const core::ModelState& current,
        const core::ModelState& previous,
        double outer_step_s,
        std::span<const double> equation_block_inputs = {},
        std::span<const solver::ThermalObservation> thermal_observations = {});

private:
    const solver::BasicNetworkModel* model_{};
    std::vector<std::shared_ptr<const thermo::PhasePropertyBackend>>
        node_phase_property_backends_;
    std::vector<thermo::PhaseState> vapor_properties_;
    std::vector<thermo::PhaseState> liquid_properties_;
    std::vector<thermo::SaturationState> saturation_properties_;
    EngineeringResultFrame frame_;
};

}  // namespace pts::model
