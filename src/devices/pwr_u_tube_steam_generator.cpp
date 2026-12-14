#include "pts/devices/pwr_u_tube_steam_generator.hpp"

#include "pts/physics/flow_domain.hpp"
#include "pts/physics/homogeneous_flow.hpp"
#include "pts/thermo/phase_property_access.hpp"

#include <algorithm>
#include <array>
#include <cmath>
#include <exception>
#include <limits>
#include <numeric>
#include <optional>
#include <sstream>
#include <stdexcept>
#include <string>
#include <utility>

namespace pts::devices {
namespace {

constexpr double gravity_m_s2 = 9.80665;
// Convert the algebraic flooded-volume defect (kg) to this row's kg/s units
// without weakening it as a steady-state pseudo-time step grows. Keep the
// established 20 ms row and all smaller dynamic-substep scalings unchanged.
constexpr double maximum_volume_constraint_normalization_s = 0.02;
// Match the finite non-equilibrium phase extension supported by the SEUIF97
// adapter.  This admits short-lived superheated separator liquid and
// subcooled carried vapor during condensation while retaining an explicit
// rejection boundary.
constexpr double phase_branch_trial_band_j_kg =
    thermo::seuif97_metastable_band_j_kg;
constexpr double phase_branch_trial_temperature_band_k = 20.0;
constexpr double minimum_pressure_capacitance_kg_pa = 1.0e-12;
constexpr std::size_t blowdown_input_index = 0U;
constexpr std::size_t feed_isolation_input_index = 1U;
constexpr std::size_t steam_generator_input_count = 2U;

constexpr std::size_t primary_inlet_pressure = 0U;
constexpr std::size_t primary_inlet_enthalpy = 1U;
constexpr std::size_t primary_outlet_pressure = 2U;
constexpr std::size_t feedwater_inlet_pressure = 3U;
constexpr std::size_t feedwater_inlet_enthalpy = 4U;
constexpr std::size_t steam_outlet_pressure = 5U;
constexpr std::size_t blowdown_outlet_pressure = 6U;

constexpr std::size_t secondary_pressure_coordinate() { return 7U; }
constexpr std::size_t secondary_liquid_mass_coordinate() { return 8U; }
constexpr std::size_t preheater_liquid_mass_coordinate() { return 9U; }
constexpr std::size_t preheater_liquid_enthalpy_coordinate() { return 10U; }
constexpr std::size_t separator_liquid_mass_coordinate() { return 11U; }
constexpr std::size_t separator_liquid_enthalpy_coordinate() { return 12U; }
constexpr std::size_t downcomer_liquid_mass_coordinate() { return 13U; }
constexpr std::size_t downcomer_liquid_enthalpy_coordinate() { return 14U; }
constexpr std::size_t separator_vapor_pressure_coordinate() { return 15U; }
constexpr std::size_t separator_vapor_enthalpy_coordinate() { return 16U; }
constexpr std::size_t separator_outlet_quality_coordinate() { return 17U; }
constexpr std::size_t primary_flow_coordinate() { return 18U; }
constexpr std::size_t feedwater_flow_coordinate() { return 19U; }
constexpr std::size_t steam_flow_coordinate() { return 20U; }
constexpr std::size_t blowdown_flow_coordinate() { return 21U; }
constexpr std::size_t circulation_flow_coordinate() { return 22U; }
constexpr std::size_t riser_void_fraction_coordinate(
    const std::size_t segment) { return 23U + segment; }
constexpr std::size_t primary_enthalpy_coordinate(
    const std::size_t secondary_segments, const std::size_t segment) {
    return 23U + secondary_segments + segment;
}
constexpr std::size_t wall_temperature_coordinate(
    const std::size_t secondary_segments,
    const std::size_t primary_segments,
    const std::size_t segment) {
    return 23U + secondary_segments + primary_segments + segment;
}

constexpr std::size_t secondary_pressure_value(
    const PwrUTubeSteamGeneratorParameters& p) {
    return p.first_device_value;
}
constexpr std::size_t secondary_liquid_mass_value(
    const PwrUTubeSteamGeneratorParameters& p) {
    return p.first_device_value + 1U;
}
constexpr std::size_t preheater_liquid_mass_value(
    const PwrUTubeSteamGeneratorParameters& p) {
    return p.first_device_value + 2U;
}
constexpr std::size_t preheater_liquid_enthalpy_value(
    const PwrUTubeSteamGeneratorParameters& p) {
    return p.first_device_value + 3U;
}
constexpr std::size_t separator_liquid_mass_value(
    const PwrUTubeSteamGeneratorParameters& p) {
    return p.first_device_value + 4U;
}
constexpr std::size_t separator_liquid_enthalpy_value(
    const PwrUTubeSteamGeneratorParameters& p) {
    return p.first_device_value + 5U;
}
constexpr std::size_t separator_vapor_pressure_value(
    const PwrUTubeSteamGeneratorParameters& p) {
    return p.first_device_value + 8U;
}
constexpr std::size_t separator_vapor_enthalpy_value(
    const PwrUTubeSteamGeneratorParameters& p) {
    return p.first_device_value + 9U;
}
constexpr std::size_t separator_outlet_quality_value(
    const PwrUTubeSteamGeneratorParameters& p) {
    return p.first_device_value + 10U;
}
constexpr std::size_t downcomer_liquid_mass_value(
    const PwrUTubeSteamGeneratorParameters& p) {
    return p.first_device_value + 6U;
}
constexpr std::size_t downcomer_liquid_enthalpy_value(
    const PwrUTubeSteamGeneratorParameters& p) {
    return p.first_device_value + 7U;
}
constexpr std::size_t primary_flow_value(
    const PwrUTubeSteamGeneratorParameters& p) {
    return p.first_device_value + 11U;
}
constexpr std::size_t feedwater_flow_value(
    const PwrUTubeSteamGeneratorParameters& p) {
    return p.first_device_value + 12U;
}
constexpr std::size_t steam_flow_value(
    const PwrUTubeSteamGeneratorParameters& p) {
    return p.first_device_value + 13U;
}
constexpr std::size_t circulation_flow_value(
    const PwrUTubeSteamGeneratorParameters& p) {
    return p.first_device_value + 15U;
}
constexpr std::size_t riser_void_fraction_value(
    const PwrUTubeSteamGeneratorParameters& p,
    const std::size_t segment) {
    return p.first_device_value + 16U + segment;
}
constexpr std::size_t blowdown_flow_value(
    const PwrUTubeSteamGeneratorParameters& p) {
    return p.first_device_value + 14U;
}
constexpr std::size_t primary_enthalpy_value(
    const PwrUTubeSteamGeneratorParameters& p,
    const std::size_t segment) {
    return p.first_device_value + 16U + p.secondary_riser_segment_count +
        segment;
}
constexpr std::size_t wall_temperature_value(
    const PwrUTubeSteamGeneratorParameters& p,
    const std::size_t segments,
    const std::size_t segment) {
    return p.first_device_value + 16U + p.secondary_riser_segment_count +
        segments + segment;
}

bool same_endpoint(
    const TwoPhaseFluidEndpoint& left,
    const TwoPhaseFluidEndpoint& right) {
    return left.component_id == right.component_id &&
        left.port_id == right.port_id;
}

void validate_endpoint(
    const TwoPhaseFluidEndpoint& endpoint,
    const solver::FluidPhaseCapability required_phase,
    const char* role) {
    if (endpoint.component_id.empty() ||
        endpoint.fluid_medium != solver::FluidMedium::water_steam ||
        !solver::fluid_phase_is_supported(
            endpoint.fluid_phase_capability, required_phase)) {
        throw std::invalid_argument(std::string("PWR U-tube steam-generator ") +
            role + " endpoint is not phase-compatible water/steam");
    }
}

// An observation, not another liquid inventory or the vessel's free surface.
double indicated_level(const PwrUTubeSteamGeneratorParameters& p,
                       const double collapsed_level_m, const double mean_void) {
    return collapsed_level_m + p.indicated_level_swell_coefficient * mean_void *
        p.riser_volume_m3 / p.level_reference_area_m2;
}

void validate_parameters(
    const PwrUTubeSteamGeneratorParameters& p,
    const bool prepare_phase_reference = true) {
    validate_endpoint(
        p.primary_in, solver::FluidPhaseCapability::liquid, "primary inlet");
    validate_endpoint(
        p.primary_out, solver::FluidPhaseCapability::liquid, "primary outlet");
    validate_endpoint(
        p.feedwater_in, solver::FluidPhaseCapability::liquid,
        "feedwater inlet");
    validate_endpoint(
        p.steam_out, solver::FluidPhaseCapability::liquid_vapor,
        "steam outlet");
    validate_endpoint(
        p.blowdown_out, solver::FluidPhaseCapability::liquid,
        "blowdown outlet");
    const std::array<const TwoPhaseFluidEndpoint*, 5U> endpoints{
        &p.primary_in, &p.primary_out, &p.feedwater_in, &p.steam_out,
        &p.blowdown_out};
    for (std::size_t left = 0U; left < endpoints.size(); ++left) {
        for (std::size_t right = left + 1U; right < endpoints.size(); ++right) {
            if (same_endpoint(*endpoints[left], *endpoints[right])) {
                throw std::invalid_argument(
                    "PWR U-tube steam-generator endpoints must be distinct");
            }
        }
    }
    const auto positive_finite = [](const double value) {
        return std::isfinite(value) && value > 0.0;
    };
    if (p.primary_segment_count == 0U ||
        p.primary_segment_count > maximum_steam_generator_primary_segments ||
        p.secondary_riser_segment_count == 0U ||
        p.secondary_riser_segment_count >
            maximum_steam_generator_secondary_segments ||
        !positive_finite(p.primary_side_conductance_w_k) ||
        !positive_finite(p.secondary_side_conductance_w_k) ||
        !positive_finite(p.tube_wall_heat_capacity_j_k) ||
        !positive_finite(p.steam_space_volume_m3) ||
        !positive_finite(p.riser_volume_m3) ||
        !positive_finite(p.level_reference_area_m2) ||
        !std::isfinite(p.minimum_true_level_m) ||
        p.minimum_true_level_m < 0.0 ||
        !positive_finite(p.maximum_true_level_m) ||
        !std::isfinite(p.nominal_true_level_m) ||
        p.minimum_true_level_m >= p.maximum_true_level_m ||
        p.nominal_true_level_m < p.minimum_true_level_m ||
        p.nominal_true_level_m > p.maximum_true_level_m ||
        !std::isfinite(p.indicated_level_swell_coefficient) ||
        p.indicated_level_swell_coefficient < 0.0 ||
        !positive_finite(p.circulation_height_m) ||
        !std::isfinite(p.circulation_absolute_roughness_m) ||
        p.circulation_absolute_roughness_m < 0.0 ||
        !positive_finite(p.downcomer_flow_length_m) ||
        !positive_finite(p.downcomer_hydraulic_diameter_m) ||
        !positive_finite(p.downcomer_flow_area_m2) ||
        !positive_finite(p.downcomer_volume_m3) ||
        !std::isfinite(p.downcomer_local_loss_coefficient) ||
        p.downcomer_local_loss_coefficient < 0.0 ||
        !positive_finite(p.lower_plenum_flow_area_m2) ||
        !std::isfinite(p.lower_plenum_local_loss_coefficient) ||
        p.lower_plenum_local_loss_coefficient < 0.0 ||
        !positive_finite(p.riser_flow_length_m) ||
        !positive_finite(p.riser_hydraulic_diameter_m) ||
        !positive_finite(p.riser_flow_area_m2) ||
        !std::isfinite(p.riser_local_loss_coefficient) ||
        p.riser_local_loss_coefficient < 0.0 ||
        p.circulation_absolute_roughness_m /
                p.downcomer_hydraulic_diameter_m >
            0.05 ||
        p.circulation_absolute_roughness_m /
                p.riser_hydraulic_diameter_m >
            0.05 ||
        p.maximum_circulation_mass_flow_kg_s /
                p.downcomer_flow_area_m2 >
            physics::maximum_allowed_mass_flux_kg_m2_s ||
        p.maximum_circulation_mass_flow_kg_s /
                p.lower_plenum_flow_area_m2 >
            physics::maximum_allowed_mass_flux_kg_m2_s ||
        p.maximum_circulation_mass_flow_kg_s /
                p.riser_flow_area_m2 >
            physics::maximum_allowed_mass_flux_kg_m2_s ||
        !positive_finite(p.circulation_inertia_pa_s2_kg) ||
        !positive_finite(p.void_fraction_relaxation_s) ||
        !std::isfinite(p.riser_slip_ratio) ||
        p.riser_slip_ratio < 1.0 || p.riser_slip_ratio > 10.0 ||
        !std::isfinite(p.secondary_preheater_conductance_fraction) ||
        p.secondary_preheater_conductance_fraction < 0.0 ||
        p.secondary_preheater_conductance_fraction >= 1.0 ||
        !positive_finite(p.preheater_residence_time_s) ||
        !std::isfinite(p.separator_liquid_removal_efficiency) ||
        p.separator_liquid_removal_efficiency < 0.9 ||
        p.separator_liquid_removal_efficiency > 1.0 ||
        !positive_finite(p.separator_liquid_residence_time_s) ||
        !positive_finite(p.separator_carryover_response_time_s) ||
        !positive_finite(p.separator_pressure_equalization_time_s) ||
        !positive_finite(p.design_primary_mass_flow_kg_s) ||
        !positive_finite(p.design_feedwater_mass_flow_kg_s) ||
        !positive_finite(p.design_steam_mass_flow_kg_s) ||
        !positive_finite(p.design_blowdown_mass_flow_kg_s) ||
        !positive_finite(p.design_circulation_mass_flow_kg_s) ||
        !positive_finite(p.design_primary_pressure_drop_pa) ||
        !positive_finite(p.design_feedwater_pressure_drop_pa) ||
        !positive_finite(p.design_steam_pressure_drop_pa) ||
        !positive_finite(p.design_circulation_pressure_drop_pa) ||
        !positive_finite(p.maximum_primary_mass_flow_kg_s) ||
        !positive_finite(p.maximum_feedwater_mass_flow_kg_s) ||
        !positive_finite(p.maximum_steam_mass_flow_kg_s) ||
        !positive_finite(p.maximum_blowdown_mass_flow_kg_s) ||
        !positive_finite(p.maximum_circulation_mass_flow_kg_s) ||
        p.maximum_primary_mass_flow_kg_s < p.design_primary_mass_flow_kg_s ||
        p.maximum_feedwater_mass_flow_kg_s <
            p.design_feedwater_mass_flow_kg_s ||
        p.maximum_steam_mass_flow_kg_s < p.design_steam_mass_flow_kg_s ||
        p.maximum_blowdown_mass_flow_kg_s <
            p.design_blowdown_mass_flow_kg_s ||
        p.maximum_circulation_mass_flow_kg_s <
            p.design_circulation_mass_flow_kg_s ||
        !std::isfinite(p.minimum_external_liquid_mass_fraction) ||
        p.minimum_external_liquid_mass_fraction < 0.9 ||
        p.minimum_external_liquid_mass_fraction > 1.0 ||
        !std::isfinite(p.minimum_steam_vapor_mass_fraction) ||
        p.minimum_steam_vapor_mass_fraction < 0.7 ||
        p.minimum_steam_vapor_mass_fraction > 1.0 ||
        !positive_finite(p.minimum_secondary_pressure_pa) ||
        !positive_finite(p.maximum_secondary_pressure_pa) ||
        p.minimum_secondary_pressure_pa <
            thermo::first_release_minimum_pressure_pa ||
        p.maximum_secondary_pressure_pa >
            thermo::first_release_maximum_pressure_pa ||
        p.minimum_secondary_pressure_pa >= p.maximum_secondary_pressure_pa ||
        !std::isfinite(p.minimum_riser_void_fraction) ||
        !std::isfinite(p.maximum_riser_void_fraction) ||
        p.minimum_riser_void_fraction < 0.0 ||
        p.minimum_riser_void_fraction >= p.maximum_riser_void_fraction ||
        p.maximum_riser_void_fraction >= 1.0 ||
        !std::isfinite(p.minimum_wall_temperature_k) ||
        !std::isfinite(p.maximum_wall_temperature_k) ||
        !std::isfinite(p.nominal_wall_temperature_k) ||
        p.minimum_wall_temperature_k >= p.maximum_wall_temperature_k ||
        p.nominal_wall_temperature_k < p.minimum_wall_temperature_k ||
        p.nominal_wall_temperature_k > p.maximum_wall_temperature_k) {
        throw std::invalid_argument(
            "PWR U-tube steam-generator parameters are outside their domain");
    }
    if (p.boiling_side_correlation.has_value()) {
        const auto properties = p.primary_in.phase_property_backend != nullptr
            ? p.primary_in.phase_property_backend
            : thermo::default_water_steam_phase_property_backend();
        if (prepare_phase_reference) {
            physics::validate_phase_change_heat_transfer_parameters(
                *p.boiling_side_correlation, *properties);
        }
        if (p.boiling_side_correlation->model != physics::
                PhaseChangeHeatTransferModel::rohsenow_nucleate_boiling) {
            throw std::invalid_argument(
                "PWR U-tube steam-generator boiling region requires a "
                "nucleate-boiling correlation");
        }
    }
    if (p.heat_transfer_geometry.has_value()) {
        validate_two_side_heat_transfer_geometry(
            *p.heat_transfer_geometry,
            p.primary_side_conductance_w_k,
            p.secondary_side_conductance_w_k);
    }
}

std::array<std::size_t, 4U> endpoint_rows(
    const TwoPhaseFluidEndpoint& endpoint,
    const solver::DofLayout& layout) {
    std::array<std::size_t, 4U> rows{};
    for (std::size_t index = 0U; index < rows.size(); ++index) {
        rows[index] = endpoint.kind == TwoPhaseFluidEndpointKind::network_node
            ? layout.node_row(
                  endpoint.node_index, static_cast<solver::NodeEquation>(index))
            : layout.device_row(endpoint.device_equation_indices[index]);
    }
    return rows;
}

std::size_t endpoint_pressure_column(
    const TwoPhaseFluidEndpoint& endpoint,
    const solver::DofLayout& layout) {
    return endpoint.kind == TwoPhaseFluidEndpointKind::network_node
        ? layout.node_dof(endpoint.node_index, solver::NodeVariable::pressure)
        : layout.device_dof(endpoint.device_value_indices[0]);
}

std::size_t endpoint_enthalpy_column(
    const TwoPhaseFluidEndpoint& endpoint,
    const solver::DofLayout& layout,
    const thermo::Phase phase) {
    const std::size_t local = phase == thermo::Phase::vapor ? 2U : 3U;
    return endpoint.kind == TwoPhaseFluidEndpointKind::network_node
        ? layout.node_dof(
              endpoint.node_index,
              phase == thermo::Phase::vapor
                  ? solver::NodeVariable::vapor_enthalpy
                  : solver::NodeVariable::liquid_enthalpy)
        : layout.device_dof(endpoint.device_value_indices[local]);
}

double phase_mass_fraction(
    const core::NodeState& state,
    const thermo::PhasePropertyBackend& properties,
    const thermo::Phase phase) {
    const auto vapor = properties.evaluate({
        thermo::Phase::vapor, state.pressure_pa,
        state.vapor_enthalpy_j_kg});
    const auto liquid = properties.evaluate({
        thermo::Phase::liquid, state.pressure_pa,
        state.liquid_enthalpy_j_kg});
    const double vapor_mass = state.void_fraction * vapor.density_kg_m3;
    const double liquid_mass =
        (1.0 - state.void_fraction) * liquid.density_kg_m3;
    const double total = vapor_mass + liquid_mass;
    if (!(total > 0.0)) {
        return 0.0;
    }
    return phase == thermo::Phase::vapor
        ? vapor_mass / total
        : liquid_mass / total;
}

void add_jacobian(
    PwrUTubeSteamGeneratorEvaluation& value,
    const std::size_t row,
    const std::size_t column,
    const double derivative) {
    value.jacobian[
        row * maximum_steam_generator_coordinates + column] += derivative;
}

struct SaturatedRegionState {
    double liquid_density_kg_m3{};
    double vapor_density_kg_m3{};
    double liquid_dynamic_viscosity_pa_s{};
    double vapor_dynamic_viscosity_pa_s{};
    double liquid_internal_energy_j_kg{};
    double vapor_internal_energy_j_kg{};
    double liquid_enthalpy_j_kg{};
    double vapor_enthalpy_j_kg{};
    double saturation_temperature_k{};
    double d_liquid_density_d_pressure{};
    double d_vapor_density_d_pressure{};
    double d_liquid_viscosity_d_pressure{};
    double d_vapor_viscosity_d_pressure{};
    double d_liquid_internal_energy_d_pressure{};
    double d_vapor_internal_energy_d_pressure{};
    double d_liquid_enthalpy_d_pressure{};
    double d_vapor_enthalpy_d_pressure{};
    double d_saturation_temperature_d_pressure{};
    double vapor_mass_kg{};
    double total_mass_kg{};
    double total_internal_energy_j{};
    double d_total_mass_d_pressure{};
    double d_total_mass_d_liquid_mass{};
    double d_total_mass_d_void_fraction{};
    double d_total_energy_d_pressure{};
    double d_total_energy_d_liquid_mass{};
    double d_total_energy_d_void_fraction{};
};

SaturatedRegionState evaluate_saturated_region_state(
    const PwrUTubeSteamGeneratorParameters& p,
    const thermo::PhasePropertyBackend& properties,
    const double pressure_pa,
    const double liquid_mass_kg,
    const double riser_void_fraction) {
    const auto saturation = properties.evaluate_saturation(pressure_pa);
    const auto liquid = properties.evaluate({
        thermo::Phase::liquid, pressure_pa,
        saturation.liquid_enthalpy_j_kg});
    const auto vapor = properties.evaluate({
        thermo::Phase::vapor, pressure_pa,
        saturation.vapor_enthalpy_j_kg});
    const double drho_l = liquid.d_density_d_pressure +
        liquid.d_density_d_enthalpy *
            saturation.d_liquid_enthalpy_d_pressure;
    const double drho_v = vapor.d_density_d_pressure +
        vapor.d_density_d_enthalpy *
            saturation.d_vapor_enthalpy_d_pressure;
    const double dmu_l = liquid.d_viscosity_d_pressure +
        liquid.d_viscosity_d_enthalpy *
            saturation.d_liquid_enthalpy_d_pressure;
    const double dmu_v = vapor.d_viscosity_d_pressure +
        vapor.d_viscosity_d_enthalpy *
            saturation.d_vapor_enthalpy_d_pressure;
    const double du_l = liquid.d_internal_energy_d_pressure +
        liquid.d_internal_energy_d_enthalpy *
            saturation.d_liquid_enthalpy_d_pressure;
    const double du_v = vapor.d_internal_energy_d_pressure +
        vapor.d_internal_energy_d_enthalpy *
            saturation.d_vapor_enthalpy_d_pressure;
    const double d_tsat = vapor.d_temperature_d_pressure +
        vapor.d_temperature_d_enthalpy *
            saturation.d_vapor_enthalpy_d_pressure;
    const double vapor_volume = riser_void_fraction * p.riser_volume_m3;
    const double vapor_mass = vapor.density_kg_m3 * vapor_volume;
    return {
        .liquid_density_kg_m3 = liquid.density_kg_m3,
        .vapor_density_kg_m3 = vapor.density_kg_m3,
        .liquid_dynamic_viscosity_pa_s = liquid.dynamic_viscosity_pa_s,
        .vapor_dynamic_viscosity_pa_s = vapor.dynamic_viscosity_pa_s,
        .liquid_internal_energy_j_kg =
            liquid.specific_internal_energy_j_kg,
        .vapor_internal_energy_j_kg = vapor.specific_internal_energy_j_kg,
        .liquid_enthalpy_j_kg = saturation.liquid_enthalpy_j_kg,
        .vapor_enthalpy_j_kg = saturation.vapor_enthalpy_j_kg,
        .saturation_temperature_k = saturation.temperature_k,
        .d_liquid_density_d_pressure = drho_l,
        .d_vapor_density_d_pressure = drho_v,
        .d_liquid_viscosity_d_pressure = dmu_l,
        .d_vapor_viscosity_d_pressure = dmu_v,
        .d_liquid_internal_energy_d_pressure = du_l,
        .d_vapor_internal_energy_d_pressure = du_v,
        .d_liquid_enthalpy_d_pressure =
            saturation.d_liquid_enthalpy_d_pressure,
        .d_vapor_enthalpy_d_pressure =
            saturation.d_vapor_enthalpy_d_pressure,
        .d_saturation_temperature_d_pressure = d_tsat,
        .vapor_mass_kg = vapor_mass,
        .total_mass_kg = liquid_mass_kg + vapor_mass,
        .total_internal_energy_j =
            liquid_mass_kg * liquid.specific_internal_energy_j_kg +
            vapor_mass * vapor.specific_internal_energy_j_kg,
        .d_total_mass_d_pressure = drho_v * vapor_volume,
        .d_total_mass_d_liquid_mass = 1.0,
        .d_total_mass_d_void_fraction =
            vapor.density_kg_m3 * p.riser_volume_m3,
        .d_total_energy_d_pressure =
            liquid_mass_kg * du_l +
            drho_v * vapor_volume * vapor.specific_internal_energy_j_kg +
            vapor_mass * du_v,
        .d_total_energy_d_liquid_mass =
            liquid.specific_internal_energy_j_kg,
        .d_total_energy_d_void_fraction =
            vapor.density_kg_m3 * p.riser_volume_m3 *
                vapor.specific_internal_energy_j_kg,
    };
}

struct LiquidControlVolumeState {
    double density_kg_m3{};
    double d_density_d_pressure{};
    double d_density_d_enthalpy{};
    double dynamic_viscosity_pa_s{};
    double d_viscosity_d_pressure{};
    double d_viscosity_d_enthalpy{};
    double specific_internal_energy_j_kg{};
    double temperature_k{};
    double d_temperature_d_pressure{};
    double d_temperature_d_enthalpy{};
    double total_internal_energy_j{};
    double d_total_energy_d_pressure{};
    double d_total_energy_d_mass{};
    double d_total_energy_d_enthalpy{};
};

struct VaporControlVolumeState {
    double mass_kg{};
    double specific_internal_energy_j_kg{};
    double temperature_k{};
    double total_internal_energy_j{};
    double d_mass_d_pressure{};
    double d_mass_d_enthalpy{};
    double d_total_energy_d_pressure{};
    double d_total_energy_d_enthalpy{};
};

VaporControlVolumeState evaluate_vapor_control_volume_state(
    const thermo::PhasePropertyBackend& properties,
    const double pressure_pa,
    const double vapor_enthalpy_j_kg,
    const double volume_m3) {
    // The separator steam space is an equilibrium volume.  Its density follows
    // the saturated-vapor density at the drum pressure, while its energy still
    // uses the solved vapor enthalpy.  This avoids making the steam-space mass
    // equation switch SEUIF97 p-h branches whenever a dynamic state crosses
    // the saturation line by a small amount.
    const thermo::SaturationState saturation =
        properties.evaluate_saturation(pressure_pa);
    const thermo::PhaseState saturated_vapor = properties.evaluate({
        thermo::Phase::vapor,
        pressure_pa,
        saturation.vapor_enthalpy_j_kg,
    });
    const thermo::PhaseState caloric_vapor = properties.evaluate({
        thermo::Phase::vapor,
        pressure_pa,
        vapor_enthalpy_j_kg,
    });
    const double density = saturated_vapor.density_kg_m3;
    const double d_density_d_pressure =
        saturated_vapor.d_density_d_pressure +
        saturated_vapor.d_density_d_enthalpy *
            saturation.d_vapor_enthalpy_d_pressure;
    const double mass = density * volume_m3;
    const double specific_internal_energy =
        vapor_enthalpy_j_kg - pressure_pa / density;
    const double d_internal_energy_d_pressure =
        -1.0 / density +
        pressure_pa * d_density_d_pressure / (density * density);
    return {
        .mass_kg = mass,
        .specific_internal_energy_j_kg =
            specific_internal_energy,
        .temperature_k = caloric_vapor.temperature_k,
        .total_internal_energy_j =
            mass * specific_internal_energy,
        .d_mass_d_pressure = volume_m3 * d_density_d_pressure,
        .d_mass_d_enthalpy = 0.0,
        .d_total_energy_d_pressure = volume_m3 *
            (d_density_d_pressure * specific_internal_energy +
             density * d_internal_energy_d_pressure),
        .d_total_energy_d_enthalpy = mass,
    };
}

LiquidControlVolumeState evaluate_liquid_control_volume_state(
    const thermo::PhasePropertyBackend& properties,
    const double pressure_pa,
    const double liquid_mass_kg,
    const double liquid_enthalpy_j_kg) {
    const auto liquid = properties.evaluate({
        thermo::Phase::liquid, pressure_pa, liquid_enthalpy_j_kg});
    return {
        .density_kg_m3 = liquid.density_kg_m3,
        .d_density_d_pressure = liquid.d_density_d_pressure,
        .d_density_d_enthalpy = liquid.d_density_d_enthalpy,
        .dynamic_viscosity_pa_s = liquid.dynamic_viscosity_pa_s,
        .d_viscosity_d_pressure = liquid.d_viscosity_d_pressure,
        .d_viscosity_d_enthalpy = liquid.d_viscosity_d_enthalpy,
        .specific_internal_energy_j_kg =
            liquid.specific_internal_energy_j_kg,
        .temperature_k = liquid.temperature_k,
        .d_temperature_d_pressure = liquid.d_temperature_d_pressure,
        .d_temperature_d_enthalpy = liquid.d_temperature_d_enthalpy,
        .total_internal_energy_j =
            liquid_mass_kg * liquid.specific_internal_energy_j_kg,
        .d_total_energy_d_pressure =
            liquid_mass_kg * liquid.d_internal_energy_d_pressure,
        .d_total_energy_d_mass = liquid.specific_internal_energy_j_kg,
        .d_total_energy_d_enthalpy =
            liquid_mass_kg * liquid.d_internal_energy_d_enthalpy,
    };
}

struct VoidFractionClosure {
    double outlet_quality{};
    double equilibrium_void_fraction{};
    double d_quality_d_pressure_at_fixed_heat{};
    double d_quality_d_heat{};
    double d_quality_d_circulation_flow{};
    double d_void_fraction_d_pressure_at_fixed_heat{};
    double d_void_fraction_d_heat{};
    double d_void_fraction_d_circulation_flow{};
};

VoidFractionClosure evaluate_void_fraction_closure(
    const SaturatedRegionState& secondary,
    const double evaporation_heat_w,
    const double circulation_flow_kg_s,
    const double slip_ratio) {
    const double latent_heat = secondary.vapor_enthalpy_j_kg -
        secondary.liquid_enthalpy_j_kg;
    if (!(latent_heat > 0.0) || !(circulation_flow_kg_s > 0.0)) {
        std::ostringstream detail;
        detail.precision(17);
        detail << "steam-generator circulation closure requires latent_heat > 0"
               << " and circulation_flow_kg_s > 0: latent_heat=" << latent_heat
               << " circulation_flow_kg_s=" << circulation_flow_kg_s;
        throw std::out_of_range(detail.str());
    }
    const double quality = evaporation_heat_w /
        (circulation_flow_kg_s * latent_heat);
    const double rho_l = secondary.liquid_density_kg_m3;
    const double rho_v = secondary.vapor_density_kg_m3;
    const double numerator = quality * rho_l;
    const double denominator = numerator +
        slip_ratio * (1.0 - quality) * rho_v;
    if (!(denominator > 0.0)) {
        std::ostringstream detail;
        detail.precision(17);
        detail << "steam-generator riser void-fraction denominator > 0 failed:"
               << " denominator=" << denominator << " outlet_quality=" << quality
               << " evaporation_heat_w=" << evaporation_heat_w;
        throw std::out_of_range(detail.str());
    }
    const auto derivative = [&] (
        const double d_quality,
        const double d_rho_l,
        const double d_rho_v) {
        const double d_numerator = d_quality * rho_l +
            quality * d_rho_l;
        const double d_denominator =
            d_quality * (rho_l - slip_ratio * rho_v) +
            quality * d_rho_l +
            slip_ratio * (1.0 - quality) * d_rho_v;
        return (d_numerator * denominator -
            numerator * d_denominator) /
            (denominator * denominator);
    };
    const double d_latent_heat_d_pressure =
        secondary.d_vapor_enthalpy_d_pressure -
        secondary.d_liquid_enthalpy_d_pressure;
    const double d_quality_d_pressure =
        -quality * d_latent_heat_d_pressure / latent_heat;
    const double d_quality_d_heat =
        1.0 / (circulation_flow_kg_s * latent_heat);
    const double d_quality_d_flow = -quality / circulation_flow_kg_s;
    return {
        .outlet_quality = quality,
        .equilibrium_void_fraction = numerator / denominator,
        .d_quality_d_pressure_at_fixed_heat = d_quality_d_pressure,
        .d_quality_d_heat = d_quality_d_heat,
        .d_quality_d_circulation_flow = d_quality_d_flow,
        .d_void_fraction_d_pressure_at_fixed_heat = derivative(
            d_quality_d_pressure,
            secondary.d_liquid_density_d_pressure,
            secondary.d_vapor_density_d_pressure),
        .d_void_fraction_d_heat = derivative(d_quality_d_heat, 0.0, 0.0),
        .d_void_fraction_d_circulation_flow =
            derivative(d_quality_d_flow, 0.0, 0.0),
    };
}

enum class StateConstraintRelation { at_least, at_most, above, below };

struct StateConstraintFailure {
    const char* predicate{};
    double actual{};
    double limit{};
    std::size_t segment{std::numeric_limits<std::size_t>::max()};
};

class CompiledPwrUTubeSteamGeneratorBlock final
    : public solver::CompiledEquationBlock {
public:
    CompiledPwrUTubeSteamGeneratorBlock(
        PwrUTubeSteamGeneratorParameters parameters,
        solver::EquationBlockDescriptor descriptor,
        const solver::EquationBlockLocation location,
        const solver::CscPattern& pattern)
        : parameters_(std::move(parameters)),
          descriptor_(std::move(descriptor)),
          location_(location),
          primary_in_rows_(endpoint_rows(parameters_.primary_in, pattern.layout())),
          primary_out_rows_(endpoint_rows(parameters_.primary_out, pattern.layout())),
          feedwater_rows_(endpoint_rows(parameters_.feedwater_in, pattern.layout())),
          steam_rows_(endpoint_rows(parameters_.steam_out, pattern.layout())),
          blowdown_rows_(endpoint_rows(
              parameters_.blowdown_out, pattern.layout())),
          properties_(parameters_.primary_in.phase_property_backend != nullptr
                  ? parameters_.primary_in.phase_property_backend
                  : thermo::default_water_steam_phase_property_backend()) {
        if (parameters_.boiling_side_correlation.has_value()) {
            boiling_side_reference_ =
                physics::prepare_phase_change_heat_transfer_reference(
                    *parameters_.boiling_side_correlation, *properties_);
        }
        if (parameters_.first_device_value != location_.device_value_begin) {
            throw std::logic_error(
                "PWR U-tube steam-generator coordinates are misaligned");
        }
        segment_count_ = parameters_.primary_segment_count;
        secondary_segment_count_ =
            parameters_.secondary_riser_segment_count;
        equation_count_ = descriptor_.equation_count;
        coordinate_count_ = steam_generator_external_coordinate_count +
            descriptor_.variables.size();
        columns_[primary_inlet_pressure] = endpoint_pressure_column(
            parameters_.primary_in, pattern.layout());
        columns_[primary_inlet_enthalpy] = endpoint_enthalpy_column(
            parameters_.primary_in, pattern.layout(), thermo::Phase::liquid);
        columns_[primary_outlet_pressure] = endpoint_pressure_column(
            parameters_.primary_out, pattern.layout());
        columns_[feedwater_inlet_pressure] = endpoint_pressure_column(
            parameters_.feedwater_in, pattern.layout());
        columns_[feedwater_inlet_enthalpy] = endpoint_enthalpy_column(
            parameters_.feedwater_in, pattern.layout(), thermo::Phase::liquid);
        columns_[steam_outlet_pressure] = endpoint_pressure_column(
            parameters_.steam_out, pattern.layout());
        columns_[blowdown_outlet_pressure] = endpoint_pressure_column(
            parameters_.blowdown_out, pattern.layout());
        for (std::size_t index = steam_generator_external_coordinate_count;
             index < coordinate_count_; ++index) {
            columns_[index] = location_.global_variable_begin + index -
                steam_generator_external_coordinate_count;
        }
        for (std::size_t row = 0U; row < equation_count_; ++row) {
            for (std::size_t column = 0U; column < coordinate_count_; ++column) {
                local_slots_[row * maximum_steam_generator_coordinates + column] =
                    required_slot(
                        pattern, location_.global_equation_begin + row,
                        columns_[column]);
            }
        }
        primary_in_mass_slot_ = required_slot(
            pattern, primary_in_rows_[1], columns_[primary_flow_coordinate()]);
        primary_in_energy_slots_[0] = required_slot(
            pattern, primary_in_rows_[3], columns_[primary_inlet_enthalpy]);
        primary_in_energy_slots_[1] = required_slot(
            pattern, primary_in_rows_[3], columns_[primary_flow_coordinate()]);
        primary_out_mass_slot_ = required_slot(
            pattern, primary_out_rows_[1], columns_[primary_flow_coordinate()]);
        primary_out_energy_slots_[0] = required_slot(
            pattern, primary_out_rows_[3], columns_[primary_flow_coordinate()]);
        primary_out_energy_slots_[1] = required_slot(
            pattern, primary_out_rows_[3],
            columns_[primary_enthalpy_coordinate(
                secondary_segment_count_, segment_count_ - 1U)]);
        feedwater_mass_slot_ = required_slot(
            pattern, feedwater_rows_[1], columns_[feedwater_flow_coordinate()]);
        feedwater_energy_slots_[0] = required_slot(
            pattern, feedwater_rows_[3], columns_[feedwater_inlet_enthalpy]);
        feedwater_energy_slots_[1] = required_slot(
            pattern, feedwater_rows_[3], columns_[feedwater_flow_coordinate()]);
        for (std::size_t row = 0U; row < steam_rows_.size(); ++row) {
            for (std::size_t column = 0U; column < coordinate_count_; ++column) {
                steam_slots_[row * maximum_steam_generator_coordinates +
                    column] = required_slot(
                        pattern, steam_rows_[row], columns_[column]);
            }
        }
        blowdown_mass_slot_ = required_slot(
            pattern, blowdown_rows_[1], columns_[blowdown_flow_coordinate()]);
        blowdown_energy_slots_[0] = required_slot(
            pattern, blowdown_rows_[3],
            columns_[downcomer_liquid_enthalpy_coordinate()]);
        blowdown_energy_slots_[1] = required_slot(
            pattern, blowdown_rows_[3], columns_[blowdown_flow_coordinate()]);
    }

    [[nodiscard]] const solver::EquationBlockDescriptor& descriptor()
        const noexcept override { return descriptor_; }
    [[nodiscard]] solver::EquationBlockLocation location()
        const noexcept override { return location_; }

    void initialize_inputs(
        const core::ModelState& initial,
        const std::span<double> inputs) const override {
        if (inputs.size() != steam_generator_input_count ||
            initial.device_values.size() <= blowdown_flow_value(parameters_)) {
            throw std::invalid_argument(
                "PWR U-tube steam-generator input shape is invalid");
        }
        inputs[blowdown_input_index] =
            initial.device_values[blowdown_flow_value(parameters_)];
        inputs[feed_isolation_input_index] = 0.0;
        static_cast<void>(evaluate_pwr_u_tube_steam_generator(
            parameters_, initial, initial, 0.02, std::nullopt,
            boiling_side_reference_.has_value()
                ? &*boiling_side_reference_
                : nullptr));
    }

    [[nodiscard]] bool input_is_valid(
        const std::size_t input, const double value) const noexcept override {
        return (input == blowdown_input_index && std::isfinite(value) && value >= 0.0 &&
                value <= parameters_.maximum_blowdown_mass_flow_kg_s) ||
            (input == feed_isolation_input_index && (value == 0.0 || value == 1.0));
    }

    void update_scales(
        const core::ModelState&,
        const double step_s,
        const std::span<double> row_scales,
        const std::span<double> column_scales) const override {
        if (!std::isfinite(step_s) || step_s <= 0.0 ||
            row_scales.size() < location_.global_equation_begin +
                equation_count_ ||
            column_scales.size() < location_.global_variable_begin +
                descriptor_.variables.size()) {
            throw std::invalid_argument(
                "PWR U-tube steam-generator scale context is invalid");
        }
        const double mass_scale = std::max({
            1.0, parameters_.maximum_feedwater_mass_flow_kg_s,
            parameters_.maximum_steam_mass_flow_kg_s,
            parameters_.maximum_blowdown_mass_flow_kg_s});
        const double power_scale = std::max({
            1.0, parameters_.maximum_primary_mass_flow_kg_s * 2.0e6,
            parameters_.maximum_steam_mass_flow_kg_s * 3.0e6,
            parameters_.tube_wall_heat_capacity_j_k *
                parameters_.nominal_wall_temperature_k / step_s});
        row_scales[location_.global_equation_begin] =
            parameters_.design_primary_pressure_drop_pa;
        row_scales[location_.global_equation_begin + 1U] =
            parameters_.design_feedwater_pressure_drop_pa;
        row_scales[location_.global_equation_begin + 2U] =
            parameters_.design_steam_pressure_drop_pa;
        row_scales[location_.global_equation_begin + 3U] =
            parameters_.maximum_blowdown_mass_flow_kg_s;
        row_scales[location_.global_equation_begin + 4U] =
            parameters_.design_circulation_pressure_drop_pa;
        for (std::size_t segment = 0U;
             segment < secondary_segment_count_; ++segment) {
            row_scales[location_.global_equation_begin + 5U + segment] = 1.0;
        }
        row_scales[location_.global_equation_begin + 5U +
            secondary_segment_count_] = mass_scale;
        row_scales[location_.global_equation_begin + 6U +
            secondary_segment_count_] = power_scale;
        row_scales[location_.global_equation_begin + 7U +
            secondary_segment_count_] = mass_scale;
        row_scales[location_.global_equation_begin + 8U +
            secondary_segment_count_] = power_scale;
        row_scales[location_.global_equation_begin + 9U +
            secondary_segment_count_] = mass_scale;
        row_scales[location_.global_equation_begin + 10U +
            secondary_segment_count_] = power_scale;
        row_scales[location_.global_equation_begin + 11U +
            secondary_segment_count_] = mass_scale;
        row_scales[location_.global_equation_begin + 12U +
            secondary_segment_count_] = power_scale;
        row_scales[location_.global_equation_begin + 13U +
            secondary_segment_count_] = 1.0;
        row_scales[location_.global_equation_begin + 14U +
            secondary_segment_count_] = mass_scale;
        row_scales[location_.global_equation_begin + 15U +
            secondary_segment_count_] = power_scale;
        for (std::size_t row = 16U + secondary_segment_count_;
             row < equation_count_; ++row) {
            row_scales[location_.global_equation_begin + row] = power_scale;
        }
        for (std::size_t index = 0U; index < descriptor_.variables.size();
             ++index) {
            column_scales[location_.global_variable_begin + index] =
                descriptor_.variables[index].nominal_scale;
        }
    }

    void accumulate_flow_local_loss(
        const core::ModelState&, const std::span<double>) const override {}

    void assemble(
        const solver::EquationBlockAssemblyContext& context,
        solver::SparseSystem& system) const override {
        if (context.inputs.size() != steam_generator_input_count) {
            throw std::invalid_argument(
                "PWR U-tube steam generator input shape does not match compiled block");
        }
        auto value = [&]() {
            if (validated_step_evaluation_.has_value()) {
                auto retained = std::move(*validated_step_evaluation_);
                validated_step_evaluation_.reset();
                return retained;
            }
            return evaluate_pwr_u_tube_steam_generator(
                parameters_,
                context.previous,
                context.candidate,
                context.step_s,
                context.inputs[blowdown_input_index],
                boiling_side_reference_.has_value()
                    ? &*boiling_side_reference_
                    : nullptr);
        }();
        // State validation may have cached an evaluation using the design
        // setpoint. Apply the current runtime command before assembly.
        value.residuals[3U] =
            value.blowdown_mass_flow_kg_s - context.inputs[blowdown_input_index];
        for (std::size_t coordinate = 0U;
             coordinate < value.coordinate_count; ++coordinate) {
            value.jacobian[
                3U * maximum_steam_generator_coordinates + coordinate] = 0.0;
        }
        value.jacobian[
            3U * maximum_steam_generator_coordinates +
            blowdown_flow_coordinate()] = 1.0;
        if (context.inputs[feed_isolation_input_index] == 1.0) {
            // Closed feed isolation valve: there is no throughflow and no
            // hydraulic constraint across the disconnected volumes.
            const double scale = parameters_.design_feedwater_pressure_drop_pa /
                parameters_.design_feedwater_mass_flow_kg_s;
            value.residuals[1U] = scale * value.feedwater_mass_flow_kg_s;
            for (std::size_t coordinate = 0U; coordinate < value.coordinate_count; ++coordinate) {
                value.jacobian[maximum_steam_generator_coordinates + coordinate] = 0.0;
            }
            value.jacobian[maximum_steam_generator_coordinates +
                feedwater_flow_coordinate()] = scale;
        }
        for (std::size_t row = 0U; row < equation_count_; ++row) {
            system.add_residual(
                location_.global_equation_begin + row, value.residuals[row]);
            for (std::size_t column = 0U; column < coordinate_count_; ++column) {
                system.add_jacobian(
                    local_slots_[
                        row * maximum_steam_generator_coordinates + column],
                    value.jacobian[
                        row * maximum_steam_generator_coordinates + column]);
            }
        }

        const double primary_flow = value.primary_mass_flow_kg_s;
        const double primary_in_h = value.primary_inlet_enthalpy_j_kg;
        const double primary_out_h = value.primary_outlet_enthalpy_j_kg;
        system.add_residual(primary_in_rows_[1], primary_flow);
        system.add_residual(primary_in_rows_[3], primary_flow * primary_in_h);
        system.add_residual(primary_out_rows_[1], -primary_flow);
        system.add_residual(
            primary_out_rows_[3], -primary_flow * primary_out_h);
        system.add_jacobian(primary_in_mass_slot_, 1.0);
        system.add_jacobian(primary_in_energy_slots_[0], primary_flow);
        system.add_jacobian(primary_in_energy_slots_[1], primary_in_h);
        system.add_jacobian(primary_out_mass_slot_, -1.0);
        system.add_jacobian(primary_out_energy_slots_[0], -primary_out_h);
        system.add_jacobian(primary_out_energy_slots_[1], -primary_flow);

        const double feedwater_flow = value.feedwater_mass_flow_kg_s;
        const double feedwater_h = value.feedwater_enthalpy_j_kg;
        system.add_residual(feedwater_rows_[1], feedwater_flow);
        system.add_residual(feedwater_rows_[3], feedwater_flow * feedwater_h);
        system.add_jacobian(feedwater_mass_slot_, 1.0);
        system.add_jacobian(feedwater_energy_slots_[0], feedwater_flow);
        system.add_jacobian(feedwater_energy_slots_[1], feedwater_h);

        const double steam_flow = value.steam_mass_flow_kg_s;
        const double steam_quality = value.steam_vapor_mass_fraction;
        const double separator_vapor_h =
            value.separator_vapor_enthalpy_j_kg;
        const double separator_liquid_h =
            value.separator_liquid_enthalpy_j_kg;
        const double vapor_flow = steam_flow * steam_quality;
        const double liquid_flow = steam_flow * (1.0 - steam_quality);
        system.add_residual(steam_rows_[0], -vapor_flow);
        system.add_residual(steam_rows_[1], -liquid_flow);
        system.add_residual(
            steam_rows_[2], -vapor_flow * separator_vapor_h);
        system.add_residual(
            steam_rows_[3], -liquid_flow * separator_liquid_h);
        for (std::size_t column = 0U; column < coordinate_count_; ++column) {
            const double dx =
                value.steam_vapor_mass_fraction_derivatives[column];
            const double dm = column == steam_flow_coordinate() ? 1.0 : 0.0;
            const double dh_v =
                column == separator_vapor_enthalpy_coordinate() ? 1.0 : 0.0;
            const double dh_l =
                column == separator_liquid_enthalpy_coordinate() ? 1.0 : 0.0;
            system.add_jacobian(
                steam_slots_[column], -(dm * steam_quality + steam_flow * dx));
            system.add_jacobian(
                steam_slots_[maximum_steam_generator_coordinates + column],
                -(dm * (1.0 - steam_quality) - steam_flow * dx));
            system.add_jacobian(
                steam_slots_[2U * maximum_steam_generator_coordinates +
                    column],
                -(dm * steam_quality * separator_vapor_h +
                  steam_flow * dx * separator_vapor_h +
                  vapor_flow * dh_v));
            system.add_jacobian(
                steam_slots_[3U * maximum_steam_generator_coordinates +
                    column],
                -(dm * (1.0 - steam_quality) * separator_liquid_h -
                  steam_flow * dx * separator_liquid_h +
                  liquid_flow * dh_l));
        }

        const double blowdown_flow = value.blowdown_mass_flow_kg_s;
        const double blowdown_h = value.blowdown_enthalpy_j_kg;
        system.add_residual(blowdown_rows_[1], -blowdown_flow);
        system.add_residual(
            blowdown_rows_[3], -blowdown_flow * blowdown_h);
        system.add_jacobian(blowdown_mass_slot_, -1.0);
        system.add_jacobian(
            blowdown_energy_slots_[0], -blowdown_flow);
        system.add_jacobian(blowdown_energy_slots_[1], -blowdown_h);
    }

    [[nodiscard]] bool state_is_valid(
        const core::ModelState& candidate) const noexcept override {
        state_constraint_failure_.reset();
        state_validation_exception_ = nullptr;
        try {
            const auto value = evaluate_pwr_u_tube_steam_generator(
                parameters_,
                validation_previous_ != nullptr
                    ? *validation_previous_
                    : candidate,
                candidate,
                validation_previous_ != nullptr ? validation_step_s_ : 0.02,
                std::nullopt,
                boiling_side_reference_.has_value()
                    ? &*boiling_side_reference_
                    : nullptr);
            const auto primary_in = two_phase_fluid_endpoint_state(
                parameters_.primary_in, candidate);
            const auto primary_out = two_phase_fluid_endpoint_state(
                parameters_.primary_out, candidate);
            const auto feedwater = two_phase_fluid_endpoint_state(
                parameters_.feedwater_in, candidate);
            const auto steam = two_phase_fluid_endpoint_state(
                parameters_.steam_out, candidate);
            const auto blowdown = two_phase_fluid_endpoint_state(
                parameters_.blowdown_out, candidate);
            const auto secondary_saturation = properties_->evaluate_saturation(
                value.secondary_pressure_pa);
            const auto separator_saturation = properties_->evaluate_saturation(
                value.separator_vapor_pressure_pa);
            bool riser_segments_are_valid = true;
            for (std::size_t segment = 0U;
                 segment < value.secondary_riser_segment_count; ++segment) {
                riser_segments_are_valid = riser_segments_are_valid &&
                    check_state_constraint(
                        value.riser_segment_void_fraction[segment], parameters_.minimum_riser_void_fraction,
                        "riser_segment_void_fraction[segment] >= minimum_riser_void_fraction",
                        StateConstraintRelation::at_least, segment) &&
                    check_state_constraint(
                        value.riser_segment_void_fraction[segment], parameters_.maximum_riser_void_fraction,
                        "riser_segment_void_fraction[segment] <= maximum_riser_void_fraction",
                        StateConstraintRelation::at_most, segment) &&
                    check_state_constraint(
                        value.riser_segment_equilibrium_void_fraction[segment], 0.0,
                        "riser_segment_equilibrium_void_fraction[segment] >= 0.0",
                        StateConstraintRelation::at_least, segment) &&
                    check_state_constraint(
                        value.riser_segment_equilibrium_void_fraction[segment], 1.0,
                        "riser_segment_equilibrium_void_fraction[segment] < 1.0",
                        StateConstraintRelation::below, segment) &&
                    check_state_constraint(
                        value.riser_segment_outlet_quality[segment], 0.0,
                        "riser_segment_outlet_quality[segment] > 0.0",
                        StateConstraintRelation::above, segment) &&
                    check_state_constraint(
                        value.riser_segment_outlet_quality[segment], 1.0,
                        "riser_segment_outlet_quality[segment] < 1.0",
                        StateConstraintRelation::below, segment);
            }
            const bool valid = check_state_constraint(
                    value.secondary_pressure_pa, parameters_.minimum_secondary_pressure_pa,
                    "secondary_pressure_pa >= minimum_secondary_pressure_pa",
                    StateConstraintRelation::at_least) &&
                check_state_constraint(
                    value.secondary_pressure_pa, parameters_.maximum_secondary_pressure_pa,
                    "secondary_pressure_pa <= maximum_secondary_pressure_pa",
                    StateConstraintRelation::at_most) &&
                check_state_constraint(
                    value.true_level_m, parameters_.minimum_true_level_m,
                    "true_level_m >= minimum_true_level_m",
                    StateConstraintRelation::at_least) &&
                check_state_constraint(
                    value.true_level_m, parameters_.maximum_true_level_m,
                    "true_level_m <= maximum_true_level_m",
                    StateConstraintRelation::at_most) &&
                check_state_constraint(
                    value.secondary_vapor_mass_kg, 0.0,
                    "secondary_vapor_mass_kg > 0.0",
                    StateConstraintRelation::above) &&
                check_state_constraint(
                    value.preheater_liquid_mass_kg, 0.0,
                    "preheater_liquid_mass_kg > 0.0",
                    StateConstraintRelation::above) &&
                check_state_constraint(
                    value.preheater_liquid_enthalpy_j_kg, 0.0,
                    "preheater_liquid_enthalpy_j_kg > 0.0",
                    StateConstraintRelation::above) &&
                check_state_constraint(
                    value.preheater_liquid_enthalpy_j_kg, secondary_saturation.liquid_enthalpy_j_kg + phase_branch_trial_band_j_kg,
                    "preheater_liquid_enthalpy_j_kg < secondary_saturation.liquid_enthalpy_j_kg + phase_branch_trial_band_j_kg",
                    StateConstraintRelation::below) &&
                check_state_constraint(
                    value.preheater_liquid_temperature_k, value.secondary_saturation_temperature_k + phase_branch_trial_temperature_band_k,
                    "preheater_liquid_temperature_k < secondary_saturation_temperature_k + phase_branch_trial_temperature_band_k",
                    StateConstraintRelation::below) &&
                check_state_constraint(
                    value.preheater_to_downcomer_mass_flow_kg_s, 0.0,
                    "preheater_to_downcomer_mass_flow_kg_s >= 0.0",
                    StateConstraintRelation::at_least) &&
                check_state_constraint(
                    value.preheater_to_downcomer_mass_flow_kg_s, parameters_.maximum_feedwater_mass_flow_kg_s * 4.0,
                    "preheater_to_downcomer_mass_flow_kg_s <= maximum_feedwater_mass_flow_kg_s * 4.0",
                    StateConstraintRelation::at_most) &&
                check_state_constraint(
                    value.separator_liquid_mass_kg, 0.0,
                    "separator_liquid_mass_kg > 0.0",
                    StateConstraintRelation::above) &&
                check_state_constraint(
                    value.separator_liquid_enthalpy_j_kg, 0.0,
                    "separator_liquid_enthalpy_j_kg > 0.0",
                    StateConstraintRelation::above) &&
                check_state_constraint(
                    value.separator_liquid_enthalpy_j_kg, secondary_saturation.liquid_enthalpy_j_kg + phase_branch_trial_band_j_kg,
                    "separator_liquid_enthalpy_j_kg <= secondary_saturation.liquid_enthalpy_j_kg + phase_branch_trial_band_j_kg",
                    StateConstraintRelation::at_most) &&
                check_state_constraint(
                    value.separator_liquid_temperature_k, value.secondary_saturation_temperature_k + phase_branch_trial_temperature_band_k,
                    "separator_liquid_temperature_k <= secondary_saturation_temperature_k + phase_branch_trial_temperature_band_k",
                    StateConstraintRelation::at_most) &&
                check_state_constraint(
                    value.riser_to_separator_liquid_mass_flow_kg_s, 0.0,
                    "riser_to_separator_liquid_mass_flow_kg_s > 0.0",
                    StateConstraintRelation::above) &&
                check_state_constraint(
                    value.riser_to_separator_liquid_mass_flow_kg_s, parameters_.maximum_circulation_mass_flow_kg_s,
                    "riser_to_separator_liquid_mass_flow_kg_s <= maximum_circulation_mass_flow_kg_s",
                    StateConstraintRelation::at_most) &&
                check_state_constraint(
                    value.separator_to_downcomer_liquid_mass_flow_kg_s, 0.0,
                    "separator_to_downcomer_liquid_mass_flow_kg_s > 0.0",
                    StateConstraintRelation::above) &&
                check_state_constraint(
                    value.separator_to_downcomer_liquid_mass_flow_kg_s, parameters_.maximum_circulation_mass_flow_kg_s * 2.0,
                    "separator_to_downcomer_liquid_mass_flow_kg_s <= maximum_circulation_mass_flow_kg_s * 2.0",
                    StateConstraintRelation::at_most) &&
                check_state_constraint(
                    value.downcomer_liquid_mass_kg, 0.0,
                    "downcomer_liquid_mass_kg > 0.0",
                    StateConstraintRelation::above) &&
                check_state_constraint(
                    value.downcomer_liquid_enthalpy_j_kg, 0.0,
                    "downcomer_liquid_enthalpy_j_kg > 0.0",
                    StateConstraintRelation::above) &&
                check_state_constraint(
                    value.downcomer_liquid_enthalpy_j_kg, secondary_saturation.liquid_enthalpy_j_kg + phase_branch_trial_band_j_kg,
                    "downcomer_liquid_enthalpy_j_kg <= secondary_saturation.liquid_enthalpy_j_kg + phase_branch_trial_band_j_kg",
                    StateConstraintRelation::at_most) &&
                check_state_constraint(
                    value.downcomer_liquid_temperature_k, value.secondary_saturation_temperature_k + phase_branch_trial_temperature_band_k,
                    "downcomer_liquid_temperature_k <= secondary_saturation_temperature_k + phase_branch_trial_temperature_band_k",
                    StateConstraintRelation::at_most) &&
                check_state_constraint(
                    value.downcomer_liquid_density_kg_m3, 0.0,
                    "downcomer_liquid_density_kg_m3 > 0.0",
                    StateConstraintRelation::above) &&
                check_state_constraint(
                    value.downcomer_to_boiling_mass_flow_kg_s, 0.0,
                    "downcomer_to_boiling_mass_flow_kg_s > 0.0",
                    StateConstraintRelation::above) &&
                check_state_constraint(
                    value.downcomer_to_boiling_mass_flow_kg_s, parameters_.maximum_circulation_mass_flow_kg_s,
                    "downcomer_to_boiling_mass_flow_kg_s <= maximum_circulation_mass_flow_kg_s",
                    StateConstraintRelation::at_most) &&
                check_state_constraint(
                    value.separator_vapor_pressure_pa, parameters_.minimum_secondary_pressure_pa,
                    "separator_vapor_pressure_pa >= minimum_secondary_pressure_pa",
                    StateConstraintRelation::at_least) &&
                check_state_constraint(
                    value.separator_vapor_pressure_pa, parameters_.maximum_secondary_pressure_pa,
                    "separator_vapor_pressure_pa <= maximum_secondary_pressure_pa",
                    StateConstraintRelation::at_most) &&
                check_state_constraint(
                    value.separator_vapor_mass_kg, 0.0,
                    "separator_vapor_mass_kg > 0.0",
                    StateConstraintRelation::above) &&
                check_state_constraint(
                    value.separator_vapor_enthalpy_j_kg, 0.0,
                    "separator_vapor_enthalpy_j_kg > 0.0",
                    StateConstraintRelation::above) &&
                check_state_constraint(
                    value.separator_vapor_enthalpy_j_kg, separator_saturation.vapor_enthalpy_j_kg - phase_branch_trial_band_j_kg,
                    "separator_vapor_enthalpy_j_kg >= separator_saturation.vapor_enthalpy_j_kg - phase_branch_trial_band_j_kg",
                    StateConstraintRelation::at_least) &&
                check_state_constraint(
                    value.riser_to_separator_vapor_mass_flow_kg_s, 0.0,
                    "riser_to_separator_vapor_mass_flow_kg_s > 0.0",
                    StateConstraintRelation::above) &&
                check_state_constraint(
                    value.riser_to_separator_vapor_mass_flow_kg_s, parameters_.maximum_circulation_mass_flow_kg_s,
                    "riser_to_separator_vapor_mass_flow_kg_s <= maximum_circulation_mass_flow_kg_s",
                    StateConstraintRelation::at_most) &&
                check_state_constraint(
                    value.primary_mass_flow_kg_s, 0.0,
                    "primary_mass_flow_kg_s >= 0.0",
                    StateConstraintRelation::at_least) &&
                check_state_constraint(
                    value.primary_mass_flow_kg_s, parameters_.maximum_primary_mass_flow_kg_s,
                    "primary_mass_flow_kg_s <= maximum_primary_mass_flow_kg_s",
                    StateConstraintRelation::at_most) &&
                check_state_constraint(
                    value.feedwater_mass_flow_kg_s, 0.0,
                    "feedwater_mass_flow_kg_s >= 0.0",
                    StateConstraintRelation::at_least) &&
                check_state_constraint(
                    value.feedwater_mass_flow_kg_s, parameters_.maximum_feedwater_mass_flow_kg_s,
                    "feedwater_mass_flow_kg_s <= maximum_feedwater_mass_flow_kg_s",
                    StateConstraintRelation::at_most) &&
                check_state_constraint(
                    value.steam_mass_flow_kg_s, 0.0,
                    "steam_mass_flow_kg_s >= 0.0",
                    StateConstraintRelation::at_least) &&
                check_state_constraint(
                    value.steam_mass_flow_kg_s, parameters_.maximum_steam_mass_flow_kg_s,
                    "steam_mass_flow_kg_s <= maximum_steam_mass_flow_kg_s",
                    StateConstraintRelation::at_most) &&
                check_state_constraint(
                    value.blowdown_mass_flow_kg_s, 0.0,
                    "blowdown_mass_flow_kg_s >= 0.0",
                    StateConstraintRelation::at_least) &&
                check_state_constraint(
                    value.blowdown_mass_flow_kg_s, parameters_.maximum_blowdown_mass_flow_kg_s,
                    "blowdown_mass_flow_kg_s <= maximum_blowdown_mass_flow_kg_s",
                    StateConstraintRelation::at_most) &&
                check_state_constraint(
                    value.circulation_mass_flow_kg_s, 0.0,
                    "circulation_mass_flow_kg_s > 0.0",
                    StateConstraintRelation::above) &&
                check_state_constraint(
                    value.circulation_mass_flow_kg_s, parameters_.maximum_circulation_mass_flow_kg_s,
                    "circulation_mass_flow_kg_s <= maximum_circulation_mass_flow_kg_s",
                    StateConstraintRelation::at_most) &&
                riser_segments_are_valid &&
                check_state_constraint(
                    value.riser_equilibrium_void_fraction, 0.0,
                    "riser_equilibrium_void_fraction >= 0.0",
                    StateConstraintRelation::at_least) &&
                check_state_constraint(
                    value.riser_equilibrium_void_fraction, 1.0,
                    "riser_equilibrium_void_fraction < 1.0",
                    StateConstraintRelation::below) &&
                check_state_constraint(
                    value.riser_outlet_quality, 0.0,
                    "riser_outlet_quality > 0.0",
                    StateConstraintRelation::above) &&
                check_state_constraint(
                    value.riser_outlet_quality, 1.0,
                    "riser_outlet_quality < 1.0",
                    StateConstraintRelation::below) &&
                check_state_constraint(
                    value.steam_vapor_mass_fraction, parameters_.minimum_steam_vapor_mass_fraction,
                    "steam_vapor_mass_fraction >= minimum_steam_vapor_mass_fraction",
                    StateConstraintRelation::at_least) &&
                check_state_constraint(
                    value.steam_vapor_mass_fraction, 1.0,
                    "steam_vapor_mass_fraction <= 1.0",
                    StateConstraintRelation::at_most) &&
                check_state_constraint(
                    value.separator_equilibrium_vapor_mass_fraction, parameters_.minimum_steam_vapor_mass_fraction,
                    "separator_equilibrium_vapor_mass_fraction >= minimum_steam_vapor_mass_fraction",
                    StateConstraintRelation::at_least) &&
                check_state_constraint(
                    value.separator_equilibrium_vapor_mass_fraction, 1.0,
                    "separator_equilibrium_vapor_mass_fraction <= 1.0",
                    StateConstraintRelation::at_most) &&
                check_state_constraint(
                    value.evaporation_heat_w, 0.0,
                    "evaporation_heat_w > 0.0",
                    StateConstraintRelation::above) &&
                check_state_constraint(
                    value.primary_to_wall_heat_w, 0.0,
                    "primary_to_wall_heat_w >= 0.0",
                    StateConstraintRelation::at_least) &&
                check_state_constraint(
                    value.wall_to_secondary_heat_w, 0.0,
                    "wall_to_secondary_heat_w >= 0.0",
                    StateConstraintRelation::at_least) &&
                check_state_constraint(
                    value.preheater_heat_w, 0.0,
                    "preheater_heat_w >= 0.0",
                    StateConstraintRelation::at_least) &&
                check_state_constraint(
                    value.boiling_region_heat_w, 0.0,
                    "boiling_region_heat_w >= 0.0",
                    StateConstraintRelation::at_least) &&
                check_state_constraint(
                    value.minimum_wall_temperature_k, parameters_.minimum_wall_temperature_k,
                    "minimum_wall_temperature_k >= minimum_wall_temperature_k",
                    StateConstraintRelation::at_least) &&
                check_state_constraint(
                    value.maximum_wall_temperature_k, parameters_.maximum_wall_temperature_k,
                    "maximum_wall_temperature_k <= maximum_wall_temperature_k",
                    StateConstraintRelation::at_most) &&
                check_state_constraint(
                    phase_mass_fraction( primary_in, *properties_, thermo::Phase::liquid), parameters_.minimum_external_liquid_mass_fraction,
                    "phase_mass_fraction( primary_in, *properties_, thermo::Phase::liquid) >= minimum_external_liquid_mass_fraction",
                    StateConstraintRelation::at_least) &&
                check_state_constraint(
                    phase_mass_fraction( primary_out, *properties_, thermo::Phase::liquid), parameters_.minimum_external_liquid_mass_fraction,
                    "phase_mass_fraction( primary_out, *properties_, thermo::Phase::liquid) >= minimum_external_liquid_mass_fraction",
                    StateConstraintRelation::at_least) &&
                check_state_constraint(
                    phase_mass_fraction( feedwater, *properties_, thermo::Phase::liquid), parameters_.minimum_external_liquid_mass_fraction,
                    "phase_mass_fraction( feedwater, *properties_, thermo::Phase::liquid) >= minimum_external_liquid_mass_fraction",
                    StateConstraintRelation::at_least) &&
                check_state_constraint(
                    phase_mass_fraction(steam, *properties_, thermo::Phase::vapor), parameters_.minimum_steam_vapor_mass_fraction,
                    "phase_mass_fraction(steam, *properties_, thermo::Phase::vapor) >= minimum_steam_vapor_mass_fraction",
                    StateConstraintRelation::at_least) &&
                check_state_constraint(
                    phase_mass_fraction( blowdown, *properties_, thermo::Phase::liquid), parameters_.minimum_external_liquid_mass_fraction,
                    "phase_mass_fraction( blowdown, *properties_, thermo::Phase::liquid) >= minimum_external_liquid_mass_fraction",
                    StateConstraintRelation::at_least);
            if (valid && retain_validated_step_evaluation_) {
                validated_step_evaluation_ = value;
            }
            return valid;
        } catch (...) {
            state_validation_exception_ = std::current_exception();
            return false;
        }
    }

    [[nodiscard]] std::string state_validation_detail(
        const core::ModelState& candidate) const override {
        static_cast<void>(candidate);
        if (state_constraint_failure_.has_value()) {
            const auto& failure = *state_constraint_failure_;
            std::ostringstream detail;
            detail.precision(17);
            detail << "constraint=" << failure.predicate;
            if (failure.segment != std::numeric_limits<std::size_t>::max()) {
                detail << " segment=" << failure.segment;
            }
            detail << " actual=" << failure.actual << " limit=" << failure.limit;
            return detail.str();
        }
        if (state_validation_exception_ != nullptr) {
            try {
                std::rethrow_exception(state_validation_exception_);
            } catch (const std::exception& error) {
                return std::string("derived-state evaluation exception: ") + error.what();
            } catch (...) {
                return "derived-state evaluation exception: unknown exception";
            }
        }
        return {};
    }

    [[nodiscard]] bool state_is_valid_for_step(
        const core::ModelState& previous,
        const core::ModelState& candidate,
        const double step_s) const noexcept override {
        discard_step_validation_cache();
        validation_previous_ = &previous;
        validation_step_s_ = step_s;
        retain_validated_step_evaluation_ = true;
        const bool valid = state_is_valid(candidate);
        validation_previous_ = nullptr;
        retain_validated_step_evaluation_ = false;
        if (!valid) {
            validated_step_evaluation_.reset();
        }
        return valid;
    }

    void discard_step_validation_cache() const noexcept override {
        validated_step_evaluation_.reset();
        validation_previous_ = nullptr;
        retain_validated_step_evaluation_ = false;
    }

private:
    [[nodiscard]] bool check_state_constraint(
        const double actual, const double limit, const char* predicate,
        const StateConstraintRelation relation,
        const std::size_t segment = std::numeric_limits<std::size_t>::max()) const noexcept {
        bool valid = false;
        switch (relation) {
        case StateConstraintRelation::at_least: valid = actual >= limit; break;
        case StateConstraintRelation::at_most: valid = actual <= limit; break;
        case StateConstraintRelation::above: valid = actual > limit; break;
        case StateConstraintRelation::below: valid = actual < limit; break;
        }
        if (!valid && !state_constraint_failure_.has_value()) {
            state_constraint_failure_ = StateConstraintFailure{
                predicate, actual, limit, segment};
        }
        return valid;
    }

    static std::size_t required_slot(
        const solver::CscPattern& pattern,
        const std::size_t row,
        const std::size_t column) {
        const std::optional<std::size_t> slot = pattern.find_slot(row, column);
        if (!slot.has_value()) {
            throw std::logic_error(
                "PWR U-tube steam-generator sparse entry was not declared");
        }
        return *slot;
    }

    PwrUTubeSteamGeneratorParameters parameters_;
    solver::EquationBlockDescriptor descriptor_;
    solver::EquationBlockLocation location_{};
    std::size_t segment_count_{};
    std::size_t secondary_segment_count_{};
    std::size_t equation_count_{};
    std::size_t coordinate_count_{};
    std::array<std::size_t, maximum_steam_generator_coordinates> columns_{};
    std::array<std::size_t,
        maximum_steam_generator_equations *
            maximum_steam_generator_coordinates>
        local_slots_{};
    std::array<std::size_t, 4U> primary_in_rows_{};
    std::array<std::size_t, 4U> primary_out_rows_{};
    std::array<std::size_t, 4U> feedwater_rows_{};
    std::array<std::size_t, 4U> steam_rows_{};
    std::array<std::size_t, 4U> blowdown_rows_{};
    mutable std::optional<PwrUTubeSteamGeneratorEvaluation>
        validated_step_evaluation_;
    mutable const core::ModelState* validation_previous_{};
    mutable double validation_step_s_{};
    mutable bool retain_validated_step_evaluation_{};
    mutable std::optional<StateConstraintFailure> state_constraint_failure_;
    mutable std::exception_ptr state_validation_exception_;
    std::size_t primary_in_mass_slot_{};
    std::array<std::size_t, 2U> primary_in_energy_slots_{};
    std::size_t primary_out_mass_slot_{};
    std::array<std::size_t, 2U> primary_out_energy_slots_{};
    std::size_t feedwater_mass_slot_{};
    std::array<std::size_t, 2U> feedwater_energy_slots_{};
    std::array<std::size_t,
        4U * maximum_steam_generator_coordinates> steam_slots_{};
    std::size_t blowdown_mass_slot_{};
    std::array<std::size_t, 2U> blowdown_energy_slots_{};
    std::shared_ptr<const thermo::PhasePropertyBackend> properties_;
    std::optional<physics::PhaseChangeHeatTransferReference>
        boiling_side_reference_;
};

}  // namespace

PwrUTubeSteamGeneratorEvaluation evaluate_pwr_u_tube_steam_generator(
    const PwrUTubeSteamGeneratorParameters& p,
    const core::ModelState& previous,
    const core::ModelState& candidate,
    const double step_s,
    const std::optional<double> blowdown_mass_flow_setpoint_kg_s,
    const physics::PhaseChangeHeatTransferReference*
        boiling_side_reference) {
    validate_parameters(p, boiling_side_reference == nullptr);
    const std::size_t segments = p.primary_segment_count;
    const std::size_t secondary_segments =
        p.secondary_riser_segment_count;
    const std::size_t required_values =
        p.first_device_value + 16U + secondary_segments + 2U * segments;
    if (!std::isfinite(step_s) || step_s <= 0.0 ||
        previous.device_values.size() < required_values ||
        candidate.device_values.size() < required_values) {
        throw std::invalid_argument(
            "PWR U-tube steam-generator evaluation context is invalid");
    }

    const auto properties = p.primary_in.phase_property_backend != nullptr
        ? p.primary_in.phase_property_backend
        : thermo::default_water_steam_phase_property_backend();
    std::optional<physics::PhaseChangeHeatTransferReference>
        local_boiling_side_reference;
    if (p.boiling_side_correlation.has_value() &&
        boiling_side_reference == nullptr) {
        local_boiling_side_reference =
            physics::prepare_phase_change_heat_transfer_reference(
                *p.boiling_side_correlation, *properties);
        boiling_side_reference = &*local_boiling_side_reference;
    }
    const auto primary_in = two_phase_fluid_endpoint_state(
        p.primary_in, candidate);
    const auto primary_out = two_phase_fluid_endpoint_state(
        p.primary_out, candidate);
    const auto feedwater_in = two_phase_fluid_endpoint_state(
        p.feedwater_in, candidate);
    const auto steam_out = two_phase_fluid_endpoint_state(
        p.steam_out, candidate);
    const auto blowdown_out = two_phase_fluid_endpoint_state(
        p.blowdown_out, candidate);
    const double secondary_pressure =
        candidate.device_values[secondary_pressure_value(p)];
    const double previous_secondary_pressure =
        previous.device_values[secondary_pressure_value(p)];
    const double liquid_mass =
        candidate.device_values[secondary_liquid_mass_value(p)];
    const double previous_liquid_mass =
        previous.device_values[secondary_liquid_mass_value(p)];
    const double preheater_liquid_mass =
        candidate.device_values[preheater_liquid_mass_value(p)];
    const double previous_preheater_liquid_mass =
        previous.device_values[preheater_liquid_mass_value(p)];
    const double preheater_liquid_enthalpy =
        candidate.device_values[preheater_liquid_enthalpy_value(p)];
    const double previous_preheater_liquid_enthalpy =
        previous.device_values[preheater_liquid_enthalpy_value(p)];
    const double separator_liquid_mass =
        candidate.device_values[separator_liquid_mass_value(p)];
    const double previous_separator_liquid_mass =
        previous.device_values[separator_liquid_mass_value(p)];
    const double separator_liquid_enthalpy =
        candidate.device_values[separator_liquid_enthalpy_value(p)];
    const double previous_separator_liquid_enthalpy =
        previous.device_values[separator_liquid_enthalpy_value(p)];
    const double downcomer_liquid_mass =
        candidate.device_values[downcomer_liquid_mass_value(p)];
    const double previous_downcomer_liquid_mass =
        previous.device_values[downcomer_liquid_mass_value(p)];
    const double downcomer_liquid_enthalpy =
        candidate.device_values[downcomer_liquid_enthalpy_value(p)];
    const double previous_downcomer_liquid_enthalpy =
        previous.device_values[downcomer_liquid_enthalpy_value(p)];
    const double separator_vapor_pressure =
        candidate.device_values[separator_vapor_pressure_value(p)];
    const double previous_separator_vapor_pressure =
        previous.device_values[separator_vapor_pressure_value(p)];
    const double separator_vapor_enthalpy =
        candidate.device_values[separator_vapor_enthalpy_value(p)];
    const double previous_separator_vapor_enthalpy =
        previous.device_values[separator_vapor_enthalpy_value(p)];
    const double separator_outlet_quality =
        candidate.device_values[separator_outlet_quality_value(p)];
    const double previous_separator_outlet_quality =
        previous.device_values[separator_outlet_quality_value(p)];
    const double primary_flow =
        candidate.device_values[primary_flow_value(p)];
    const double feedwater_flow =
        candidate.device_values[feedwater_flow_value(p)];
    const double steam_flow = candidate.device_values[steam_flow_value(p)];
    const double blowdown_flow =
        candidate.device_values[blowdown_flow_value(p)];
    const double circulation_flow =
        candidate.device_values[circulation_flow_value(p)];
    const double previous_circulation_flow =
        previous.device_values[circulation_flow_value(p)];
    double riser_void_fraction = 0.0;
    double previous_riser_void_fraction = 0.0;
    std::array<double, maximum_steam_generator_secondary_segments>
        riser_segment_void_fraction{};
    for (std::size_t segment = 0U; segment < secondary_segments; ++segment) {
        riser_segment_void_fraction[segment] =
            candidate.device_values[riser_void_fraction_value(p, segment)];
        riser_void_fraction += riser_segment_void_fraction[segment];
        previous_riser_void_fraction +=
            previous.device_values[riser_void_fraction_value(p, segment)];
    }
    riser_void_fraction /= static_cast<double>(secondary_segments);
    previous_riser_void_fraction /=
        static_cast<double>(secondary_segments);
    const SaturatedRegionState secondary = evaluate_saturated_region_state(
        p, *properties, secondary_pressure, liquid_mass,
        riser_void_fraction);
    const SaturatedRegionState previous_secondary =
        evaluate_saturated_region_state(
        p, *properties, previous_secondary_pressure, previous_liquid_mass,
        previous_riser_void_fraction);
    const LiquidControlVolumeState preheater =
        evaluate_liquid_control_volume_state(
        *properties, secondary_pressure, preheater_liquid_mass,
        preheater_liquid_enthalpy);
    const LiquidControlVolumeState previous_preheater =
        evaluate_liquid_control_volume_state(
            *properties, previous_secondary_pressure,
            previous_preheater_liquid_mass,
            previous_preheater_liquid_enthalpy);
    const LiquidControlVolumeState separator =
        evaluate_liquid_control_volume_state(
            *properties, secondary_pressure, separator_liquid_mass,
            separator_liquid_enthalpy);
    const LiquidControlVolumeState previous_separator =
        evaluate_liquid_control_volume_state(
            *properties, previous_secondary_pressure,
            previous_separator_liquid_mass,
            previous_separator_liquid_enthalpy);
    const LiquidControlVolumeState downcomer =
        evaluate_liquid_control_volume_state(
            *properties, secondary_pressure, downcomer_liquid_mass,
            downcomer_liquid_enthalpy);
    const LiquidControlVolumeState previous_downcomer =
        evaluate_liquid_control_volume_state(
            *properties, previous_secondary_pressure,
            previous_downcomer_liquid_mass,
            previous_downcomer_liquid_enthalpy);
    const VaporControlVolumeState separator_vapor =
        evaluate_vapor_control_volume_state(
            *properties, separator_vapor_pressure, separator_vapor_enthalpy,
            p.steam_space_volume_m3);
    const VaporControlVolumeState previous_separator_vapor =
        evaluate_vapor_control_volume_state(
            *properties, previous_separator_vapor_pressure,
            previous_separator_vapor_enthalpy, p.steam_space_volume_m3);
    // A feedring without a tube-side economizer conveys the admitted feed
    // through a flooded, unheated mixing holdup. It does not drain/boil away
    // as if it were a separately heated open preheater volume.
    const bool heated_preheater = p.secondary_preheater_conductance_fraction > 0.0;
    const double preheater_flow_per_mass = heated_preheater
        ? 1.0 / p.preheater_residence_time_s : 0.0;
    const double preheater_flow_per_feed = heated_preheater ? 0.0 : 1.0;
    const double preheater_to_downcomer_flow = heated_preheater
        ? preheater_liquid_mass / p.preheater_residence_time_s : feedwater_flow;
    const double separator_to_downcomer_liquid_flow =
        separator_liquid_mass / p.separator_liquid_residence_time_s;
    // The flooded downcomer has a fixed geometric volume. Its outlet need
    // not equal the riser outlet during storage transients: eliminate the
    // downcomer continuity equation to obtain that internal transfer. Using
    // one circulation flow on both sides previously isolated the measured
    // boiling inventory from net feedwater additions/removals.
    const double downcomer_volume = p.downcomer_volume_m3;
    const double downcomer_to_boiling_flow =
        preheater_to_downcomer_flow + separator_to_downcomer_liquid_flow -
        blowdown_flow -
        (downcomer_liquid_mass - previous_downcomer_liquid_mass) / step_s;
    std::array<double, maximum_steam_generator_coordinates>
        downcomer_outflow_derivatives{};
    downcomer_outflow_derivatives[preheater_liquid_mass_coordinate()] =
        preheater_flow_per_mass;
    downcomer_outflow_derivatives[feedwater_flow_coordinate()] =
        preheater_flow_per_feed;
    downcomer_outflow_derivatives[separator_liquid_mass_coordinate()] =
        1.0 / p.separator_liquid_residence_time_s;
    downcomer_outflow_derivatives[blowdown_flow_coordinate()] = -1.0;
    downcomer_outflow_derivatives[downcomer_liquid_mass_coordinate()] =
        -1.0 / step_s;

    PwrUTubeSteamGeneratorEvaluation value;
    value.primary_segment_count = segments;
    value.secondary_riser_segment_count = secondary_segments;
    value.equation_count = 16U + secondary_segments + 2U * segments;
    value.coordinate_count = steam_generator_external_coordinate_count +
        value.equation_count;
    value.secondary_pressure_pa = secondary_pressure;
    value.secondary_saturation_temperature_k =
        secondary.saturation_temperature_k;
    value.secondary_liquid_mass_kg = liquid_mass;
    value.secondary_vapor_mass_kg = secondary.vapor_mass_kg;
    value.secondary_total_working_fluid_mass_kg =
        secondary.total_mass_kg + preheater_liquid_mass +
        separator_liquid_mass + downcomer_liquid_mass +
        separator_vapor.mass_kg;
    value.preheater_liquid_mass_kg = preheater_liquid_mass;
    value.preheater_liquid_enthalpy_j_kg = preheater_liquid_enthalpy;
    value.preheater_liquid_temperature_k = preheater.temperature_k;
    value.preheater_to_downcomer_mass_flow_kg_s =
        preheater_to_downcomer_flow;
    value.separator_liquid_mass_kg = separator_liquid_mass;
    value.separator_liquid_enthalpy_j_kg = separator_liquid_enthalpy;
    value.separator_liquid_temperature_k = separator.temperature_k;
    value.separator_to_downcomer_liquid_mass_flow_kg_s =
        separator_to_downcomer_liquid_flow;
    value.downcomer_liquid_mass_kg = downcomer_liquid_mass;
    value.downcomer_liquid_enthalpy_j_kg = downcomer_liquid_enthalpy;
    value.downcomer_liquid_temperature_k = downcomer.temperature_k;
    value.downcomer_liquid_density_kg_m3 = downcomer.density_kg_m3;
    value.downcomer_to_boiling_mass_flow_kg_s = downcomer_to_boiling_flow;
    value.separator_vapor_pressure_pa = separator_vapor_pressure;
    value.separator_vapor_mass_kg = separator_vapor.mass_kg;
    value.separator_vapor_enthalpy_j_kg = separator_vapor_enthalpy;
    value.separator_vapor_temperature_k = separator_vapor.temperature_k;
    value.true_level_m = liquid_mass /
        (secondary.liquid_density_kg_m3 * p.level_reference_area_m2);
    value.indicated_level_m = indicated_level(p, value.true_level_m, riser_void_fraction);
    value.primary_mass_flow_kg_s = primary_flow;
    value.feedwater_mass_flow_kg_s = feedwater_flow;
    value.steam_mass_flow_kg_s = steam_flow;
    value.blowdown_mass_flow_kg_s = blowdown_flow;
    value.circulation_mass_flow_kg_s = circulation_flow;
    value.riser_void_fraction = riser_void_fraction;
    value.minimum_riser_segment_void_fraction =
        std::numeric_limits<double>::infinity();
    value.maximum_riser_segment_void_fraction =
        -std::numeric_limits<double>::infinity();
    for (std::size_t segment = 0U; segment < secondary_segments; ++segment) {
        value.riser_segment_void_fraction[segment] =
            riser_segment_void_fraction[segment];
        value.minimum_riser_segment_void_fraction = std::min(
            value.minimum_riser_segment_void_fraction,
            riser_segment_void_fraction[segment]);
        value.maximum_riser_segment_void_fraction = std::max(
            value.maximum_riser_segment_void_fraction,
            riser_segment_void_fraction[segment]);
    }
    value.primary_pressure_drop_pa =
        primary_in.pressure_pa - primary_out.pressure_pa;
    value.feedwater_pressure_drop_pa =
        feedwater_in.pressure_pa - secondary_pressure;
    value.steam_pressure_drop_pa =
        separator_vapor_pressure - steam_out.pressure_pa;
    value.blowdown_pressure_drop_pa =
        secondary_pressure - blowdown_out.pressure_pa;
    value.primary_inlet_enthalpy_j_kg =
        primary_in.liquid_enthalpy_j_kg;
    value.feedwater_enthalpy_j_kg = feedwater_in.liquid_enthalpy_j_kg;
    // The blowdown take-off is located on the downcomer liquid region. This
    // keeps the external blowdown enthalpy and the internal inventory balance
    // on the same physical stream.
    value.blowdown_enthalpy_j_kg = downcomer_liquid_enthalpy;
    value.minimum_wall_temperature_k =
        std::numeric_limits<double>::infinity();
    value.maximum_wall_temperature_k =
        -std::numeric_limits<double>::infinity();
    value.minimum_boiling_heat_transfer_multiplier =
        std::numeric_limits<double>::infinity();
    value.maximum_boiling_heat_transfer_multiplier =
        -std::numeric_limits<double>::infinity();

    value.residuals[0] = primary_in.pressure_pa -
        primary_out.pressure_pa - p.design_primary_pressure_drop_pa *
            std::pow(
                primary_flow / p.design_primary_mass_flow_kg_s, 2.0);
    add_jacobian(value, 0U, primary_inlet_pressure, 1.0);
    add_jacobian(value, 0U, primary_outlet_pressure, -1.0);
    add_jacobian(
        value, 0U, primary_flow_coordinate(),
        -2.0 * p.design_primary_pressure_drop_pa * primary_flow /
            (p.design_primary_mass_flow_kg_s *
             p.design_primary_mass_flow_kg_s));

    value.residuals[1] = feedwater_in.pressure_pa - secondary_pressure -
        p.design_feedwater_pressure_drop_pa *
            std::pow(
                feedwater_flow / p.design_feedwater_mass_flow_kg_s, 2.0);
    add_jacobian(value, 1U, feedwater_inlet_pressure, 1.0);
    add_jacobian(value, 1U, secondary_pressure_coordinate(), -1.0);
    add_jacobian(
        value, 1U, feedwater_flow_coordinate(),
        -2.0 * p.design_feedwater_pressure_drop_pa * feedwater_flow /
            (p.design_feedwater_mass_flow_kg_s *
             p.design_feedwater_mass_flow_kg_s));

    value.residuals[2] = separator_vapor_pressure - steam_out.pressure_pa -
        p.design_steam_pressure_drop_pa *
            std::pow(steam_flow / p.design_steam_mass_flow_kg_s, 2.0);
    add_jacobian(value, 2U, steam_outlet_pressure, -1.0);
    add_jacobian(value, 2U, separator_vapor_pressure_coordinate(), 1.0);
    add_jacobian(
        value, 2U, steam_flow_coordinate(),
        -2.0 * p.design_steam_pressure_drop_pa * steam_flow /
            (p.design_steam_mass_flow_kg_s *
             p.design_steam_mass_flow_kg_s));

    // Blowdown is a plant operating demand, not a passive
    // pressure-difference branch. The discharge pressure is still reported,
    // but it does not determine the mass flow.
    const double blowdown_setpoint =
        blowdown_mass_flow_setpoint_kg_s.value_or(
            p.design_blowdown_mass_flow_kg_s);
    if (!std::isfinite(blowdown_setpoint) || blowdown_setpoint < 0.0 ||
        blowdown_setpoint > p.maximum_blowdown_mass_flow_kg_s) {
        throw std::invalid_argument(
            "PWR U-tube steam-generator blowdown setpoint is outside limits");
    }
    value.residuals[3] = blowdown_flow - blowdown_setpoint;
    add_jacobian(value, 3U, blowdown_flow_coordinate(), 1.0);

    const HeatTransferSurfaceEvaluation primary_surface =
        p.heat_transfer_geometry.has_value()
        ? evaluate_heat_transfer_surface(
              p.primary_side_conductance_w_k, segments, 1.0,
              p.heat_transfer_geometry->first_side_area_m2,
              p.heat_transfer_geometry
                  ->first_side_fouling_resistance_m2_k_w,
              0.5 * p.heat_transfer_geometry->wall_thermal_resistance_k_w)
        : HeatTransferSurfaceEvaluation{
              .effective_segment_conductance_w_k =
                  p.primary_side_conductance_w_k /
                  static_cast<double>(segments)};
    const double primary_segment_conductance =
        primary_surface.effective_segment_conductance_w_k;
    value.primary_side_effective_conductance_w_k =
        primary_segment_conductance * static_cast<double>(segments);
    value.primary_average_heat_transfer_coefficient_w_m2_k =
        primary_surface.film_heat_transfer_coefficient_w_m2_k;
    const double preheater_fraction =
        p.secondary_preheater_conductance_fraction;
    const double boiling_fraction = 1.0 - preheater_fraction;
    const HeatTransferSurfaceEvaluation preheater_surface =
        p.heat_transfer_geometry.has_value() && heated_preheater
        ? evaluate_heat_transfer_surface(
              p.secondary_side_conductance_w_k * preheater_fraction,
              segments, 1.0,
              p.heat_transfer_geometry->second_side_area_m2 *
                  preheater_fraction,
              p.heat_transfer_geometry
                  ->second_side_fouling_resistance_m2_k_w,
              0.5 * p.heat_transfer_geometry->wall_thermal_resistance_k_w /
                  preheater_fraction)
        : HeatTransferSurfaceEvaluation{
              .effective_segment_conductance_w_k =
                  p.secondary_side_conductance_w_k * preheater_fraction /
                  static_cast<double>(segments)};
    const double preheater_segment_conductance =
        preheater_surface.effective_segment_conductance_w_k;
    const double wall_segment_capacity =
        p.tube_wall_heat_capacity_j_k / static_cast<double>(segments);
    const double primary_average_pressure =
        0.5 * (primary_in.pressure_pa + primary_out.pressure_pa);
    std::array<thermo::PhaseState, maximum_steam_generator_primary_segments>
        primary_bulk{};
    std::array<double, maximum_steam_generator_primary_segments>
        d_boiling_heat_d_wall_temperature{};
    double d_boiling_heat_d_pressure = 0.0;
    for (std::size_t segment = 0U; segment < segments; ++segment) {
        const double h_in = segment == 0U
            ? primary_in.liquid_enthalpy_j_kg
            : candidate.device_values[primary_enthalpy_value(p, segment - 1U)];
        const double h_out =
            candidate.device_values[primary_enthalpy_value(p, segment)];
        primary_bulk[segment] = properties->evaluate({
            thermo::Phase::liquid, primary_average_pressure,
            0.5 * (h_in + h_out)});
        const double wall_temperature = candidate.device_values[
            wall_temperature_value(p, segments, segment)];
        value.primary_segment_heat_w[segment] =
            primary_segment_conductance *
                (primary_bulk[segment].temperature_k - wall_temperature);
        const double preheater_segment_heat =
            preheater_segment_conductance *
            (wall_temperature - preheater.temperature_k);
        double boiling_multiplier = 1.0;
        double d_boiling_multiplier_d_pressure = 0.0;
        double d_boiling_multiplier_d_wall_temperature = 0.0;
        if (p.boiling_side_correlation.has_value()) {
            const physics::PhaseChangeHeatTransferEvaluation correlation =
                physics::evaluate_phase_change_heat_transfer(
                    *p.boiling_side_correlation, *boiling_side_reference,
                    *properties,
                    secondary_pressure, wall_temperature);
            boiling_multiplier = correlation.conductance_multiplier;
            d_boiling_multiplier_d_pressure =
                correlation.d_multiplier_d_pressure;
            d_boiling_multiplier_d_wall_temperature =
                correlation.d_multiplier_d_wall_temperature;
        }
        const HeatTransferSurfaceEvaluation boiling_surface =
            p.heat_transfer_geometry.has_value()
            ? evaluate_heat_transfer_surface(
                  p.secondary_side_conductance_w_k * boiling_fraction,
                  segments, boiling_multiplier,
                  p.heat_transfer_geometry->second_side_area_m2 *
                      boiling_fraction,
                  p.heat_transfer_geometry
                      ->second_side_fouling_resistance_m2_k_w,
                  0.5 *
                      p.heat_transfer_geometry->wall_thermal_resistance_k_w /
                      boiling_fraction)
            : HeatTransferSurfaceEvaluation{
                  .effective_segment_conductance_w_k =
                      p.secondary_side_conductance_w_k * boiling_fraction *
                      boiling_multiplier / static_cast<double>(segments),
                  .d_conductance_d_multiplier_w_k =
                      p.secondary_side_conductance_w_k * boiling_fraction /
                      static_cast<double>(segments)};
        const double effective_boiling_conductance =
            boiling_surface.effective_segment_conductance_w_k;
        const double boiling_temperature_difference =
            wall_temperature - secondary.saturation_temperature_k;
        const double boiling_segment_heat = effective_boiling_conductance *
            boiling_temperature_difference;
        const double segment_boiling_heat_d_pressure =
            boiling_surface.d_conductance_d_multiplier_w_k *
                d_boiling_multiplier_d_pressure *
                boiling_temperature_difference -
            effective_boiling_conductance *
                secondary.d_saturation_temperature_d_pressure;
        d_boiling_heat_d_wall_temperature[segment] =
            boiling_surface.d_conductance_d_multiplier_w_k *
                d_boiling_multiplier_d_wall_temperature *
                boiling_temperature_difference +
            effective_boiling_conductance;
        d_boiling_heat_d_pressure += segment_boiling_heat_d_pressure;
        value.boiling_side_effective_conductance_w_k +=
            effective_boiling_conductance;
        value.secondary_side_effective_conductance_w_k +=
            preheater_segment_conductance +
            effective_boiling_conductance;
        value.secondary_average_heat_transfer_coefficient_w_m2_k +=
            (preheater_surface.film_heat_transfer_coefficient_w_m2_k *
                 preheater_fraction +
             boiling_surface.film_heat_transfer_coefficient_w_m2_k *
                 boiling_fraction) /
            static_cast<double>(segments);
        value.overall_effective_conductance_w_k +=
            segment_overall_conductance_w_k(
                primary_segment_conductance,
                preheater_segment_conductance +
                    effective_boiling_conductance);
        value.minimum_boiling_heat_transfer_multiplier = std::min(
            value.minimum_boiling_heat_transfer_multiplier,
            boiling_multiplier);
        value.maximum_boiling_heat_transfer_multiplier = std::max(
            value.maximum_boiling_heat_transfer_multiplier,
            boiling_multiplier);
        value.secondary_segment_heat_w[segment] =
            preheater_segment_heat + boiling_segment_heat;
        value.primary_to_wall_heat_w += value.primary_segment_heat_w[segment];
        value.wall_to_secondary_heat_w +=
            value.secondary_segment_heat_w[segment];
        value.preheater_heat_w += preheater_segment_heat;
        value.boiling_region_heat_w += boiling_segment_heat;
        value.minimum_wall_temperature_k = std::min(
            value.minimum_wall_temperature_k, wall_temperature);
        value.maximum_wall_temperature_k = std::max(
            value.maximum_wall_temperature_k, wall_temperature);

        const std::size_t primary_row = 16U + secondary_segments + segment;
        const std::size_t h_in_coordinate = segment == 0U
            ? primary_inlet_enthalpy
            : primary_enthalpy_coordinate(
                secondary_segments, segment - 1U);
        const std::size_t h_out_coordinate =
            primary_enthalpy_coordinate(secondary_segments, segment);
        value.residuals[primary_row] = primary_flow * (h_out - h_in) +
            value.primary_segment_heat_w[segment];
        add_jacobian(
            value, primary_row, primary_inlet_pressure,
            0.5 * primary_segment_conductance *
                primary_bulk[segment].d_temperature_d_pressure);
        add_jacobian(
            value, primary_row, primary_outlet_pressure,
            0.5 * primary_segment_conductance *
                primary_bulk[segment].d_temperature_d_pressure);
        add_jacobian(
            value, primary_row, h_in_coordinate,
            -primary_flow + 0.5 * primary_segment_conductance *
                primary_bulk[segment].d_temperature_d_enthalpy);
        add_jacobian(
            value, primary_row, h_out_coordinate,
            primary_flow + 0.5 * primary_segment_conductance *
                primary_bulk[segment].d_temperature_d_enthalpy);
        add_jacobian(
            value, primary_row, primary_flow_coordinate(), h_out - h_in);
        add_jacobian(
            value, primary_row,
            wall_temperature_coordinate(
                secondary_segments, segments, segment),
            -primary_segment_conductance);

        const double previous_wall_temperature = previous.device_values[
            wall_temperature_value(p, segments, segment)];
        const std::size_t wall_row =
            16U + secondary_segments + segments + segment;
        value.residuals[wall_row] = wall_segment_capacity *
            (wall_temperature - previous_wall_temperature) / step_s -
            value.primary_segment_heat_w[segment] +
            value.secondary_segment_heat_w[segment];
        add_jacobian(
            value, wall_row, primary_inlet_pressure,
            -0.5 * primary_segment_conductance *
                primary_bulk[segment].d_temperature_d_pressure);
        add_jacobian(
            value, wall_row, primary_outlet_pressure,
            -0.5 * primary_segment_conductance *
                primary_bulk[segment].d_temperature_d_pressure);
        add_jacobian(
            value, wall_row, secondary_pressure_coordinate(),
            -preheater_segment_conductance *
                preheater.d_temperature_d_pressure +
            segment_boiling_heat_d_pressure);
        add_jacobian(
            value, wall_row, preheater_liquid_enthalpy_coordinate(),
            -preheater_segment_conductance *
                preheater.d_temperature_d_enthalpy);
        add_jacobian(
            value, wall_row, h_in_coordinate,
            -0.5 * primary_segment_conductance *
                primary_bulk[segment].d_temperature_d_enthalpy);
        add_jacobian(
            value, wall_row, h_out_coordinate,
            -0.5 * primary_segment_conductance *
                primary_bulk[segment].d_temperature_d_enthalpy);
        add_jacobian(
            value, wall_row,
            wall_temperature_coordinate(
                secondary_segments, segments, segment),
            wall_segment_capacity / step_s + primary_segment_conductance +
                preheater_segment_conductance +
                d_boiling_heat_d_wall_temperature[segment]);
        value.wall_energy_storage_rate_w += wall_segment_capacity *
            (wall_temperature - previous_wall_temperature) / step_s;
    }

    value.primary_outlet_enthalpy_j_kg =
        candidate.device_values[primary_enthalpy_value(p, segments - 1U)];
    value.primary_inlet_temperature_k = properties->evaluate({
        thermo::Phase::liquid, primary_in.pressure_pa,
        primary_in.liquid_enthalpy_j_kg}).temperature_k;
    value.primary_outlet_temperature_k = properties->evaluate({
        thermo::Phase::liquid, primary_out.pressure_pa,
        value.primary_outlet_enthalpy_j_kg}).temperature_k;

    value.evaporation_heat_w = value.boiling_region_heat_w +
        circulation_flow *
            (downcomer_liquid_enthalpy -
             secondary.liquid_enthalpy_j_kg);
    const double d_evaporation_heat_d_pressure =
        d_boiling_heat_d_pressure -
        circulation_flow *
            secondary.d_liquid_enthalpy_d_pressure;
    const double d_evaporation_heat_d_downcomer_enthalpy =
        circulation_flow;
    const double d_evaporation_heat_d_circulation_flow =
        downcomer_liquid_enthalpy - secondary.liquid_enthalpy_j_kg;
    std::array<VoidFractionClosure,
        maximum_steam_generator_secondary_segments> void_closures{};
    value.riser_equilibrium_void_fraction = 0.0;
    for (std::size_t segment = 0U; segment < secondary_segments; ++segment) {
        const double axial_fraction = static_cast<double>(segment + 1U) /
            static_cast<double>(secondary_segments);
        void_closures[segment] = evaluate_void_fraction_closure(
            secondary, value.evaporation_heat_w * axial_fraction,
            circulation_flow, p.riser_slip_ratio);
        value.riser_segment_outlet_quality[segment] =
            void_closures[segment].outlet_quality;
        value.riser_segment_equilibrium_void_fraction[segment] =
            void_closures[segment].equilibrium_void_fraction;
        value.riser_equilibrium_void_fraction +=
            void_closures[segment].equilibrium_void_fraction /
            static_cast<double>(secondary_segments);
    }
    const VoidFractionClosure& outlet_void_closure =
        void_closures[secondary_segments - 1U];
    value.riser_outlet_quality = outlet_void_closure.outlet_quality;
    value.separator_liquid_removal_efficiency =
        p.separator_liquid_removal_efficiency;
    const double unremoved_liquid_fraction =
        1.0 - p.separator_liquid_removal_efficiency;
    const double separated_stream_mass_fraction =
        outlet_void_closure.outlet_quality + unremoved_liquid_fraction *
            (1.0 - outlet_void_closure.outlet_quality);
    if (!(separated_stream_mass_fraction > 0.0)) {
        std::ostringstream detail;
        detail.precision(17);
        detail << "steam-generator separated_stream_mass_fraction > 0 failed:"
               << " separated_stream_mass_fraction=" << separated_stream_mass_fraction
               << " riser_outlet_quality=" << outlet_void_closure.outlet_quality
               << " evaporation_heat_w=" << value.evaporation_heat_w
               << " boiling_region_heat_w=" << value.boiling_region_heat_w
               << " circulation_mass_flow_kg_s=" << circulation_flow
               << " downcomer_liquid_enthalpy_j_kg=" << downcomer_liquid_enthalpy
               << " saturated_liquid_enthalpy_j_kg=" << secondary.liquid_enthalpy_j_kg;
        throw std::out_of_range(detail.str());
    }
    value.separator_equilibrium_vapor_mass_fraction =
        outlet_void_closure.outlet_quality / separated_stream_mass_fraction;
    value.steam_vapor_mass_fraction = separator_outlet_quality;
    const double d_steam_quality_d_riser_quality =
        unremoved_liquid_fraction /
        (separated_stream_mass_fraction * separated_stream_mass_fraction);
    const double d_riser_quality_d_pressure =
        outlet_void_closure.d_quality_d_pressure_at_fixed_heat +
        outlet_void_closure.d_quality_d_heat *
            d_evaporation_heat_d_pressure;
    std::array<double, maximum_steam_generator_coordinates>
        equilibrium_quality_derivatives{};
    equilibrium_quality_derivatives[secondary_pressure_coordinate()] =
        d_steam_quality_d_riser_quality * d_riser_quality_d_pressure;
    equilibrium_quality_derivatives[
        downcomer_liquid_enthalpy_coordinate()] =
        d_steam_quality_d_riser_quality *
        outlet_void_closure.d_quality_d_heat *
        d_evaporation_heat_d_downcomer_enthalpy;
    equilibrium_quality_derivatives[circulation_flow_coordinate()] =
        d_steam_quality_d_riser_quality *
        (outlet_void_closure.d_quality_d_circulation_flow +
         outlet_void_closure.d_quality_d_heat *
             d_evaporation_heat_d_circulation_flow);
    for (std::size_t segment = 0U; segment < segments; ++segment) {
        equilibrium_quality_derivatives[wall_temperature_coordinate(
            secondary_segments, segments, segment)] =
            d_steam_quality_d_riser_quality *
            outlet_void_closure.d_quality_d_heat *
            d_boiling_heat_d_wall_temperature[segment];
    }
    value.steam_vapor_mass_fraction_derivatives[
        separator_outlet_quality_coordinate()] = 1.0;
    std::array<double, maximum_steam_generator_coordinates>
        separator_liquid_inflow_derivatives{};
    value.riser_to_separator_liquid_mass_flow_kg_s =
        (1.0 - outlet_void_closure.outlet_quality) * circulation_flow;
    separator_liquid_inflow_derivatives[
        secondary_pressure_coordinate()] =
        -circulation_flow * d_riser_quality_d_pressure;
    separator_liquid_inflow_derivatives[
        downcomer_liquid_enthalpy_coordinate()] =
        -circulation_flow *
        outlet_void_closure.d_quality_d_heat *
        d_evaporation_heat_d_downcomer_enthalpy;
    separator_liquid_inflow_derivatives[circulation_flow_coordinate()] =
        (1.0 - outlet_void_closure.outlet_quality) - circulation_flow *
            (outlet_void_closure.d_quality_d_circulation_flow +
             outlet_void_closure.d_quality_d_heat *
                 d_evaporation_heat_d_circulation_flow);
    for (std::size_t segment = 0U; segment < segments; ++segment) {
        separator_liquid_inflow_derivatives[
            wall_temperature_coordinate(
                secondary_segments, segments, segment)] =
            -circulation_flow *
            outlet_void_closure.d_quality_d_heat *
            d_boiling_heat_d_wall_temperature[segment];
    }
    std::array<double, maximum_steam_generator_coordinates>
        separator_vapor_inflow_derivatives{};
    const double base_riser_to_separator_vapor_flow =
        outlet_void_closure.outlet_quality * circulation_flow;
    for (std::size_t coordinate = 0U;
         coordinate < value.coordinate_count; ++coordinate) {
        separator_vapor_inflow_derivatives[coordinate] =
            -separator_liquid_inflow_derivatives[coordinate];
    }
    separator_vapor_inflow_derivatives[circulation_flow_coordinate()] += 1.0;
    // A conservative internal vapor exchange equalizes the pressure of the
    // boiling-region vapor inventory and the separator steam space.  Using the
    // previous committed pressure capacitances keeps the conductance constant
    // within a Newton solve, so the analytic Jacobian remains exact.  The
    // effective series capacitance makes the uncoupled pressure difference
    // relax with the configured time constant.
    const double boiling_pressure_capacitance = std::max(
        previous_secondary.d_total_mass_d_pressure,
        minimum_pressure_capacitance_kg_pa);
    const double separator_pressure_capacitance = std::max(
        previous_separator_vapor.d_mass_d_pressure,
        minimum_pressure_capacitance_kg_pa);
    const double effective_pressure_capacitance =
        boiling_pressure_capacitance * separator_pressure_capacitance /
        (boiling_pressure_capacitance + separator_pressure_capacitance);
    const double pressure_equalization_conductance =
        effective_pressure_capacitance /
        p.separator_pressure_equalization_time_s;
    const double pressure_equalization_flow =
        pressure_equalization_conductance *
        (secondary_pressure - separator_vapor_pressure);
    value.riser_to_separator_vapor_mass_flow_kg_s =
        base_riser_to_separator_vapor_flow + pressure_equalization_flow;
    separator_vapor_inflow_derivatives[secondary_pressure_coordinate()] +=
        pressure_equalization_conductance;
    separator_vapor_inflow_derivatives[
        separator_vapor_pressure_coordinate()] -=
        pressure_equalization_conductance;
    const double latent_heat = secondary.vapor_enthalpy_j_kg -
        secondary.liquid_enthalpy_j_kg;
    value.steam_enthalpy_j_kg =
        value.steam_vapor_mass_fraction * separator_vapor_enthalpy +
        (1.0 - value.steam_vapor_mass_fraction) *
            separator_liquid_enthalpy;
    value.steam_enthalpy_derivatives[
        separator_liquid_enthalpy_coordinate()] =
        1.0 - value.steam_vapor_mass_fraction;
    value.steam_enthalpy_derivatives[
        separator_vapor_enthalpy_coordinate()] =
        value.steam_vapor_mass_fraction;
    value.steam_enthalpy_derivatives[
        separator_outlet_quality_coordinate()] =
        separator_vapor_enthalpy - separator_liquid_enthalpy;
    value.steam_liquid_carryover_mass_flow_kg_s = steam_flow *
        (1.0 - value.steam_vapor_mass_fraction);
    value.evaporation_rate_kg_s = value.evaporation_heat_w /
        latent_heat;

    const double riser_average_density =
        (1.0 - riser_void_fraction) * secondary.liquid_density_kg_m3 +
        riser_void_fraction * secondary.vapor_density_kg_m3;
    const double riser_average_viscosity = std::exp(
        (1.0 - riser_void_fraction) *
            std::log(secondary.liquid_dynamic_viscosity_pa_s) +
        riser_void_fraction *
            std::log(secondary.vapor_dynamic_viscosity_pa_s));
    const double d_riser_density_d_pressure =
        (1.0 - riser_void_fraction) *
            secondary.d_liquid_density_d_pressure +
        riser_void_fraction * secondary.d_vapor_density_d_pressure;
    const double d_riser_viscosity_d_pressure = riser_average_viscosity *
        ((1.0 - riser_void_fraction) *
             secondary.d_liquid_viscosity_d_pressure /
             secondary.liquid_dynamic_viscosity_pa_s +
         riser_void_fraction * secondary.d_vapor_viscosity_d_pressure /
             secondary.vapor_dynamic_viscosity_pa_s);
    const double d_riser_density_d_void_fraction =
        secondary.vapor_density_kg_m3 - secondary.liquid_density_kg_m3;
    const double d_riser_viscosity_d_void_fraction =
        riser_average_viscosity * std::log(
            secondary.vapor_dynamic_viscosity_pa_s /
            secondary.liquid_dynamic_viscosity_pa_s);
    const auto resistance_geometry = [&] (
        const double length_m,
        const double hydraulic_diameter_m,
        const double area_m2,
        const double local_loss_coefficient) {
        return physics::FlowPathGeometry{
            .length_m = length_m,
            .hydraulic_diameter_m = hydraulic_diameter_m,
            .area_m2 = area_m2,
            .roughness_m = p.circulation_absolute_roughness_m,
            .local_loss_coefficient = local_loss_coefficient,
            .design_mass_flux_kg_m2_s =
                p.design_circulation_mass_flow_kg_s / area_m2,
            .axial_gravity_m_s2 = 0.0,
        };
    };
    const physics::DarcyWeisbachResistanceEvaluation downcomer_resistance =
        physics::evaluate_darcy_weisbach_resistance(
            resistance_geometry(
                p.downcomer_flow_length_m,
                p.downcomer_hydraulic_diameter_m,
                p.downcomer_flow_area_m2,
                p.downcomer_local_loss_coefficient),
            downcomer.density_kg_m3,
            downcomer.dynamic_viscosity_pa_s,
            circulation_flow);
    const physics::DarcyWeisbachResistanceEvaluation lower_plenum_resistance =
        physics::evaluate_darcy_weisbach_resistance(
            resistance_geometry(
                0.0,
                p.downcomer_hydraulic_diameter_m,
                p.lower_plenum_flow_area_m2,
                p.lower_plenum_local_loss_coefficient),
            downcomer.density_kg_m3,
            downcomer.dynamic_viscosity_pa_s,
            circulation_flow);
    const physics::DarcyWeisbachResistanceEvaluation riser_resistance =
        physics::evaluate_darcy_weisbach_resistance(
            resistance_geometry(
                p.riser_flow_length_m,
                p.riser_hydraulic_diameter_m,
                p.riser_flow_area_m2,
                p.riser_local_loss_coefficient),
            riser_average_density,
            riser_average_viscosity,
            circulation_flow);
    value.downcomer_static_head_pa = gravity_m_s2 *
        p.circulation_height_m * downcomer.density_kg_m3;
    value.riser_static_head_pa = gravity_m_s2 *
        p.circulation_height_m * riser_average_density;
    value.circulation_driving_head_pa =
        value.downcomer_static_head_pa - value.riser_static_head_pa;
    value.downcomer_pressure_drop_pa =
        downcomer_resistance.pressure_loss_pa;
    value.lower_plenum_pressure_drop_pa =
        lower_plenum_resistance.pressure_loss_pa;
    value.riser_pressure_drop_pa = riser_resistance.pressure_loss_pa;
    value.circulation_friction_pressure_drop_pa =
        value.downcomer_pressure_drop_pa +
        value.lower_plenum_pressure_drop_pa + value.riser_pressure_drop_pa;
    value.downcomer_reynolds_number =
        downcomer_resistance.reynolds_number;
    value.downcomer_darcy_friction_factor =
        downcomer_resistance.darcy_friction_factor;
    value.riser_reynolds_number = riser_resistance.reynolds_number;
    value.riser_darcy_friction_factor =
        riser_resistance.darcy_friction_factor;
    value.circulation_inertia_pressure_pa =
        p.circulation_inertia_pa_s2_kg *
        (circulation_flow - previous_circulation_flow) / step_s;
    value.residuals[4] = value.circulation_driving_head_pa -
        value.circulation_friction_pressure_drop_pa -
        value.circulation_inertia_pressure_pa;
    value.circulation_pressure_balance_residual_pa = value.residuals[4];
    add_jacobian(
        value, 4U, secondary_pressure_coordinate(),
        gravity_m_s2 * p.circulation_height_m *
            (downcomer.d_density_d_pressure -
             d_riser_density_d_pressure) -
        (downcomer_resistance.d_pressure_loss_d_density +
         lower_plenum_resistance.d_pressure_loss_d_density) *
            downcomer.d_density_d_pressure -
        (downcomer_resistance.d_pressure_loss_d_dynamic_viscosity +
         lower_plenum_resistance.d_pressure_loss_d_dynamic_viscosity) *
            downcomer.d_viscosity_d_pressure -
        riser_resistance.d_pressure_loss_d_density *
            d_riser_density_d_pressure -
        riser_resistance.d_pressure_loss_d_dynamic_viscosity *
            d_riser_viscosity_d_pressure);
    add_jacobian(
        value, 4U, downcomer_liquid_enthalpy_coordinate(),
        gravity_m_s2 * p.circulation_height_m *
            downcomer.d_density_d_enthalpy -
        (downcomer_resistance.d_pressure_loss_d_density +
         lower_plenum_resistance.d_pressure_loss_d_density) *
            downcomer.d_density_d_enthalpy -
        (downcomer_resistance.d_pressure_loss_d_dynamic_viscosity +
         lower_plenum_resistance.d_pressure_loss_d_dynamic_viscosity) *
            downcomer.d_viscosity_d_enthalpy);
    add_jacobian(
        value, 4U, circulation_flow_coordinate(),
        -downcomer_resistance.d_pressure_loss_d_mass_flow -
        lower_plenum_resistance.d_pressure_loss_d_mass_flow -
        riser_resistance.d_pressure_loss_d_mass_flow -
        p.circulation_inertia_pa_s2_kg / step_s);
    for (std::size_t segment = 0U; segment < secondary_segments; ++segment) {
        add_jacobian(
            value, 4U, riser_void_fraction_coordinate(segment),
            (-gravity_m_s2 * p.circulation_height_m *
                 d_riser_density_d_void_fraction -
             riser_resistance.d_pressure_loss_d_density *
                 d_riser_density_d_void_fraction -
             riser_resistance.d_pressure_loss_d_dynamic_viscosity *
                 d_riser_viscosity_d_void_fraction) /
                static_cast<double>(secondary_segments));
    }

    for (std::size_t riser_segment = 0U;
         riser_segment < secondary_segments; ++riser_segment) {
        const VoidFractionClosure& closure = void_closures[riser_segment];
        const double axial_fraction =
            static_cast<double>(riser_segment + 1U) /
            static_cast<double>(secondary_segments);
        const std::size_t row = 5U + riser_segment;
        const double segment_void_fraction =
            riser_segment_void_fraction[riser_segment];
        const double previous_segment_void_fraction = previous.device_values[
            riser_void_fraction_value(p, riser_segment)];
        value.residuals[row] = p.void_fraction_relaxation_s *
            (segment_void_fraction - previous_segment_void_fraction) /
                step_s +
            segment_void_fraction - closure.equilibrium_void_fraction;
        const double d_void_equilibrium_d_pressure =
            closure.d_void_fraction_d_pressure_at_fixed_heat +
            closure.d_void_fraction_d_heat * axial_fraction *
                d_evaporation_heat_d_pressure;
        add_jacobian(
            value, row, secondary_pressure_coordinate(),
            -d_void_equilibrium_d_pressure);
        add_jacobian(
            value, row, downcomer_liquid_enthalpy_coordinate(),
            -closure.d_void_fraction_d_heat * axial_fraction *
                d_evaporation_heat_d_downcomer_enthalpy);
        add_jacobian(
            value, row, circulation_flow_coordinate(),
            -closure.d_void_fraction_d_circulation_flow -
                closure.d_void_fraction_d_heat * axial_fraction *
                    d_evaporation_heat_d_circulation_flow);
        add_jacobian(
            value, row, riser_void_fraction_coordinate(riser_segment),
            p.void_fraction_relaxation_s / step_s + 1.0);
        for (std::size_t segment = 0U; segment < segments; ++segment) {
            add_jacobian(
                value, row,
                wall_temperature_coordinate(
                    secondary_segments, segments, segment),
                -closure.d_void_fraction_d_heat * axial_fraction *
                    d_boiling_heat_d_wall_temperature[segment]);
        }
    }

    const std::size_t preheater_mass_row = 5U + secondary_segments;
    const std::size_t preheater_energy_row = 6U + secondary_segments;
    const std::size_t separator_mass_row = 7U + secondary_segments;
    const std::size_t separator_energy_row = 8U + secondary_segments;
    const std::size_t downcomer_mass_row = 9U + secondary_segments;
    const std::size_t downcomer_energy_row = 10U + secondary_segments;
    const std::size_t separator_vapor_mass_row = 11U + secondary_segments;
    const std::size_t separator_vapor_energy_row = 12U + secondary_segments;
    const std::size_t separator_quality_row = 13U + secondary_segments;
    const std::size_t mass_row = 14U + secondary_segments;
    const std::size_t energy_row = 15U + secondary_segments;
    value.residuals[preheater_mass_row] =
        (preheater_liquid_mass - previous_preheater_liquid_mass) / step_s -
        feedwater_flow + preheater_to_downcomer_flow;
    value.preheater_mass_balance_residual_kg_s =
        value.residuals[preheater_mass_row];
    add_jacobian(
        value, preheater_mass_row, preheater_liquid_mass_coordinate(),
        1.0 / step_s + preheater_flow_per_mass);
    add_jacobian(
        value, preheater_mass_row, feedwater_flow_coordinate(), preheater_flow_per_feed - 1.0);

    value.residuals[preheater_energy_row] =
        (preheater.total_internal_energy_j -
         previous_preheater.total_internal_energy_j) / step_s -
        feedwater_flow * feedwater_in.liquid_enthalpy_j_kg +
        preheater_to_downcomer_flow * preheater_liquid_enthalpy -
        value.preheater_heat_w;
    value.preheater_energy_balance_residual_w =
        value.residuals[preheater_energy_row];
    add_jacobian(
        value, preheater_energy_row, secondary_pressure_coordinate(),
        preheater.d_total_energy_d_pressure / step_s +
            p.secondary_side_conductance_w_k *
                p.secondary_preheater_conductance_fraction *
                preheater.d_temperature_d_pressure);
    add_jacobian(
        value, preheater_energy_row, preheater_liquid_mass_coordinate(),
        preheater.d_total_energy_d_mass / step_s +
            preheater_liquid_enthalpy * preheater_flow_per_mass);
    add_jacobian(
        value, preheater_energy_row,
        preheater_liquid_enthalpy_coordinate(),
        preheater.d_total_energy_d_enthalpy / step_s +
            preheater_to_downcomer_flow +
            p.secondary_side_conductance_w_k *
                p.secondary_preheater_conductance_fraction *
                preheater.d_temperature_d_enthalpy);
    add_jacobian(
        value, preheater_energy_row, feedwater_inlet_enthalpy,
        -feedwater_flow);
    add_jacobian(
        value, preheater_energy_row, feedwater_flow_coordinate(),
        -feedwater_in.liquid_enthalpy_j_kg + preheater_liquid_enthalpy * preheater_flow_per_feed);
    for (std::size_t segment = 0U; segment < segments; ++segment) {
        add_jacobian(
            value, preheater_energy_row,
            wall_temperature_coordinate(
                secondary_segments, segments, segment),
            -preheater_segment_conductance);
    }

    value.residuals[separator_mass_row] =
        (separator_liquid_mass - previous_separator_liquid_mass) / step_s -
        value.riser_to_separator_liquid_mass_flow_kg_s +
        separator_to_downcomer_liquid_flow +
        value.steam_liquid_carryover_mass_flow_kg_s;
    value.separator_mass_balance_residual_kg_s =
        value.residuals[separator_mass_row];
    for (std::size_t coordinate = 0U;
         coordinate < value.coordinate_count; ++coordinate) {
        add_jacobian(
            value, separator_mass_row, coordinate,
            -separator_liquid_inflow_derivatives[coordinate]);
    }
    add_jacobian(
        value, separator_mass_row, separator_liquid_mass_coordinate(),
        1.0 / step_s + 1.0 / p.separator_liquid_residence_time_s);
    add_jacobian(
        value, separator_mass_row, steam_flow_coordinate(),
        1.0 - value.steam_vapor_mass_fraction);
    add_jacobian(
        value, separator_mass_row, separator_outlet_quality_coordinate(),
        -steam_flow);

    value.residuals[separator_energy_row] =
        (separator.total_internal_energy_j -
         previous_separator.total_internal_energy_j) / step_s -
        value.riser_to_separator_liquid_mass_flow_kg_s *
            secondary.liquid_enthalpy_j_kg +
        (separator_to_downcomer_liquid_flow +
         value.steam_liquid_carryover_mass_flow_kg_s) *
            separator_liquid_enthalpy;
    value.separator_energy_balance_residual_w =
        value.residuals[separator_energy_row];
    for (std::size_t coordinate = 0U;
         coordinate < value.coordinate_count; ++coordinate) {
        add_jacobian(
            value, separator_energy_row, coordinate,
            -separator_liquid_inflow_derivatives[coordinate] *
                secondary.liquid_enthalpy_j_kg);
    }
    add_jacobian(
        value, separator_energy_row, secondary_pressure_coordinate(),
        separator.d_total_energy_d_pressure / step_s -
            value.riser_to_separator_liquid_mass_flow_kg_s *
            secondary.d_liquid_enthalpy_d_pressure);
    add_jacobian(
        value, separator_energy_row, separator_liquid_mass_coordinate(),
        separator.d_total_energy_d_mass / step_s +
            separator_liquid_enthalpy /
                p.separator_liquid_residence_time_s);
    add_jacobian(
        value, separator_energy_row,
        separator_liquid_enthalpy_coordinate(),
        separator.d_total_energy_d_enthalpy / step_s +
            separator_to_downcomer_liquid_flow +
            value.steam_liquid_carryover_mass_flow_kg_s);
    add_jacobian(
        value, separator_energy_row, steam_flow_coordinate(),
        (1.0 - value.steam_vapor_mass_fraction) *
            separator_liquid_enthalpy);
    add_jacobian(
        value, separator_energy_row, separator_outlet_quality_coordinate(),
        -steam_flow * separator_liquid_enthalpy);

    const double volume_constraint_normalization_s =
        std::min(step_s, maximum_volume_constraint_normalization_s);
    value.residuals[downcomer_mass_row] =
        (downcomer_liquid_mass -
         downcomer.density_kg_m3 * downcomer_volume) /
        volume_constraint_normalization_s;
    value.downcomer_mass_balance_residual_kg_s =
        (downcomer_liquid_mass - previous_downcomer_liquid_mass) / step_s -
        preheater_to_downcomer_flow - separator_to_downcomer_liquid_flow +
        downcomer_to_boiling_flow + blowdown_flow;
    add_jacobian(
        value, downcomer_mass_row, secondary_pressure_coordinate(),
        -downcomer.d_density_d_pressure * downcomer_volume /
            volume_constraint_normalization_s);
    add_jacobian(
        value, downcomer_mass_row, downcomer_liquid_enthalpy_coordinate(),
        -downcomer.d_density_d_enthalpy * downcomer_volume /
            volume_constraint_normalization_s);
    add_jacobian(
        value, downcomer_mass_row, downcomer_liquid_mass_coordinate(),
        1.0 / volume_constraint_normalization_s);

    value.residuals[downcomer_energy_row] =
        (downcomer.total_internal_energy_j -
         previous_downcomer.total_internal_energy_j) / step_s -
        preheater_to_downcomer_flow * preheater_liquid_enthalpy -
        separator_to_downcomer_liquid_flow * separator_liquid_enthalpy +
        (downcomer_to_boiling_flow + blowdown_flow) * downcomer_liquid_enthalpy;
    value.downcomer_energy_balance_residual_w =
        value.residuals[downcomer_energy_row];
    add_jacobian(
        value, downcomer_energy_row, secondary_pressure_coordinate(),
        downcomer.d_total_energy_d_pressure / step_s);
    add_jacobian(
        value, downcomer_energy_row, preheater_liquid_mass_coordinate(),
        -preheater_liquid_enthalpy * preheater_flow_per_mass);
    add_jacobian(
        value, downcomer_energy_row, feedwater_flow_coordinate(),
        -preheater_liquid_enthalpy * preheater_flow_per_feed);
    add_jacobian(
        value, downcomer_energy_row,
        preheater_liquid_enthalpy_coordinate(),
        -preheater_to_downcomer_flow);
    add_jacobian(
        value, downcomer_energy_row, separator_liquid_mass_coordinate(),
        -separator_liquid_enthalpy /
            p.separator_liquid_residence_time_s);
    add_jacobian(
        value, downcomer_energy_row,
        separator_liquid_enthalpy_coordinate(),
        -separator_to_downcomer_liquid_flow);
    add_jacobian(
        value, downcomer_energy_row, downcomer_liquid_mass_coordinate(),
        downcomer.d_total_energy_d_mass / step_s);
    add_jacobian(
        value, downcomer_energy_row,
        downcomer_liquid_enthalpy_coordinate(),
        downcomer.d_total_energy_d_enthalpy / step_s + downcomer_to_boiling_flow +
            blowdown_flow);
    for (std::size_t coordinate = 0U;
         coordinate < value.coordinate_count; ++coordinate) {
        add_jacobian(value, downcomer_energy_row, coordinate,
            downcomer_outflow_derivatives[coordinate] * downcomer_liquid_enthalpy);
    }
    add_jacobian(
        value, downcomer_energy_row, blowdown_flow_coordinate(),
        downcomer_liquid_enthalpy);

    value.residuals[separator_vapor_mass_row] =
        (separator_vapor.mass_kg - previous_separator_vapor.mass_kg) /
            step_s -
        value.riser_to_separator_vapor_mass_flow_kg_s +
        steam_flow * value.steam_vapor_mass_fraction;
    value.separator_vapor_mass_balance_residual_kg_s =
        value.residuals[separator_vapor_mass_row];
    for (std::size_t coordinate = 0U;
         coordinate < value.coordinate_count; ++coordinate) {
        add_jacobian(
            value, separator_vapor_mass_row, coordinate,
            -separator_vapor_inflow_derivatives[coordinate]);
    }
    add_jacobian(
        value, separator_vapor_mass_row,
        separator_vapor_pressure_coordinate(),
        separator_vapor.d_mass_d_pressure / step_s);
    add_jacobian(
        value, separator_vapor_mass_row,
        separator_vapor_enthalpy_coordinate(),
        separator_vapor.d_mass_d_enthalpy / step_s);
    add_jacobian(
        value, separator_vapor_mass_row, steam_flow_coordinate(),
        value.steam_vapor_mass_fraction);
    add_jacobian(
        value, separator_vapor_mass_row,
        separator_outlet_quality_coordinate(), steam_flow);

    value.residuals[separator_vapor_energy_row] =
        (separator_vapor.total_internal_energy_j -
         previous_separator_vapor.total_internal_energy_j) / step_s -
        value.riser_to_separator_vapor_mass_flow_kg_s *
            secondary.vapor_enthalpy_j_kg +
        steam_flow * value.steam_vapor_mass_fraction *
            separator_vapor_enthalpy;
    value.separator_vapor_energy_balance_residual_w =
        value.residuals[separator_vapor_energy_row];
    for (std::size_t coordinate = 0U;
         coordinate < value.coordinate_count; ++coordinate) {
        add_jacobian(
            value, separator_vapor_energy_row, coordinate,
            -separator_vapor_inflow_derivatives[coordinate] *
                secondary.vapor_enthalpy_j_kg);
    }
    add_jacobian(
        value, separator_vapor_energy_row, secondary_pressure_coordinate(),
        -value.riser_to_separator_vapor_mass_flow_kg_s *
            secondary.d_vapor_enthalpy_d_pressure);
    add_jacobian(
        value, separator_vapor_energy_row,
        separator_vapor_pressure_coordinate(),
        separator_vapor.d_total_energy_d_pressure / step_s);
    add_jacobian(
        value, separator_vapor_energy_row,
        separator_vapor_enthalpy_coordinate(),
        separator_vapor.d_total_energy_d_enthalpy / step_s +
            steam_flow * value.steam_vapor_mass_fraction);
    add_jacobian(
        value, separator_vapor_energy_row, steam_flow_coordinate(),
        value.steam_vapor_mass_fraction * separator_vapor_enthalpy);
    add_jacobian(
        value, separator_vapor_energy_row,
        separator_outlet_quality_coordinate(),
        steam_flow * separator_vapor_enthalpy);

    value.residuals[separator_quality_row] =
        p.separator_carryover_response_time_s *
            (separator_outlet_quality -
             previous_separator_outlet_quality) /
            step_s +
        separator_outlet_quality -
        value.separator_equilibrium_vapor_mass_fraction;
    value.separator_carryover_response_residual =
        value.residuals[separator_quality_row];
    for (std::size_t coordinate = 0U;
         coordinate < value.coordinate_count; ++coordinate) {
        add_jacobian(
            value, separator_quality_row, coordinate,
            -equilibrium_quality_derivatives[coordinate]);
    }
    add_jacobian(
        value, separator_quality_row,
        separator_outlet_quality_coordinate(),
        p.separator_carryover_response_time_s / step_s + 1.0);

    value.residuals[mass_row] =
        (secondary.total_mass_kg - previous_secondary.total_mass_kg) /
            step_s -
        downcomer_to_boiling_flow +
        value.riser_to_separator_liquid_mass_flow_kg_s +
        value.riser_to_separator_vapor_mass_flow_kg_s;
    value.secondary_mass_balance_residual_kg_s =
        value.residuals[preheater_mass_row] +
        value.residuals[separator_mass_row] +
        value.downcomer_mass_balance_residual_kg_s +
        value.residuals[separator_vapor_mass_row] +
        value.residuals[mass_row];
    for (std::size_t coordinate = 0U;
         coordinate < value.coordinate_count; ++coordinate) {
        add_jacobian(
            value, mass_row, coordinate,
            -downcomer_outflow_derivatives[coordinate] +
                separator_liquid_inflow_derivatives[coordinate] +
                separator_vapor_inflow_derivatives[coordinate]);
    }
    add_jacobian(
        value, mass_row, secondary_pressure_coordinate(),
        secondary.d_total_mass_d_pressure / step_s);
    add_jacobian(
        value, mass_row, secondary_liquid_mass_coordinate(),
        secondary.d_total_mass_d_liquid_mass / step_s);
    for (std::size_t segment = 0U; segment < secondary_segments; ++segment) {
        add_jacobian(
            value, mass_row, riser_void_fraction_coordinate(segment),
            secondary.d_total_mass_d_void_fraction /
                (step_s * static_cast<double>(secondary_segments)));
    }

    value.residuals[energy_row] =
        (secondary.total_internal_energy_j -
         previous_secondary.total_internal_energy_j) / step_s -
        downcomer_to_boiling_flow * downcomer_liquid_enthalpy +
        value.riser_to_separator_liquid_mass_flow_kg_s *
            secondary.liquid_enthalpy_j_kg +
        value.riser_to_separator_vapor_mass_flow_kg_s *
            secondary.vapor_enthalpy_j_kg -
        value.boiling_region_heat_w;
    value.secondary_energy_balance_residual_w =
        value.residuals[preheater_energy_row] +
        value.residuals[separator_energy_row] +
        value.residuals[downcomer_energy_row] +
        value.residuals[separator_vapor_energy_row] +
        value.residuals[energy_row];
    for (std::size_t coordinate = 0U;
         coordinate < value.coordinate_count; ++coordinate) {
        add_jacobian(
            value, energy_row, coordinate,
            -downcomer_outflow_derivatives[coordinate] * downcomer_liquid_enthalpy +
                separator_liquid_inflow_derivatives[coordinate] *
                secondary.liquid_enthalpy_j_kg +
                separator_vapor_inflow_derivatives[coordinate] *
                    secondary.vapor_enthalpy_j_kg);
    }
    add_jacobian(
        value, energy_row, secondary_pressure_coordinate(),
        secondary.d_total_energy_d_pressure / step_s +
            value.riser_to_separator_liquid_mass_flow_kg_s *
                secondary.d_liquid_enthalpy_d_pressure +
            value.riser_to_separator_vapor_mass_flow_kg_s *
                secondary.d_vapor_enthalpy_d_pressure -
            d_boiling_heat_d_pressure);
    add_jacobian(
        value, energy_row, secondary_liquid_mass_coordinate(),
        secondary.d_total_energy_d_liquid_mass / step_s);
    add_jacobian(
        value, energy_row, downcomer_liquid_enthalpy_coordinate(),
        -downcomer_to_boiling_flow);
    for (std::size_t segment = 0U; segment < secondary_segments; ++segment) {
        add_jacobian(
            value, energy_row, riser_void_fraction_coordinate(segment),
            secondary.d_total_energy_d_void_fraction /
                (step_s * static_cast<double>(secondary_segments)));
    }
    for (std::size_t segment = 0U; segment < segments; ++segment) {
        add_jacobian(
            value, energy_row,
            wall_temperature_coordinate(
                secondary_segments, segments, segment),
            -d_boiling_heat_d_wall_temperature[segment]);
    }

    value.heat_balance_residual_w = value.primary_to_wall_heat_w -
        value.wall_to_secondary_heat_w - value.wall_energy_storage_rate_w;
    return value;
}

PwrUTubeSteamGeneratorEquationBlockDefinition::
    PwrUTubeSteamGeneratorEquationBlockDefinition(
        PwrUTubeSteamGeneratorParameters parameters)
    : parameters_(std::move(parameters)) {
    validate_parameters(parameters_);
    const std::size_t segments = parameters_.primary_segment_count;
    const std::size_t secondary_segments =
        parameters_.secondary_riser_segment_count;
    descriptor_.type_id =
        "pwr_u_tube_natural_circulation_steam_generator_v1";
    descriptor_.equation_count = 16U + secondary_segments + 2U * segments;
    descriptor_.variables.reserve(descriptor_.equation_count);
    descriptor_.variables.push_back({
        .id = "secondary_pressure_pa",
        .kind = solver::EquationVariableKind::differential,
        .nominal_scale = 1.0e6,
        .minimum = parameters_.minimum_secondary_pressure_pa,
        .maximum = parameters_.maximum_secondary_pressure_pa,
        .snapshot_required = true,
        .unit = "Pa"});
    descriptor_.variables.push_back({
        .id = "secondary_liquid_mass_kg",
        .kind = solver::EquationVariableKind::differential,
        .nominal_scale = 1000.0 * parameters_.level_reference_area_m2 *
            parameters_.nominal_true_level_m,
        .minimum = 0.0,
        .maximum = 1200.0 * parameters_.level_reference_area_m2 *
            parameters_.maximum_true_level_m,
        .snapshot_required = true,
        .unit = "kg",
        .steady_state_storage_equation = 14U + secondary_segments});
    descriptor_.variables.push_back({
        .id = "preheater_liquid_mass_kg",
        .kind = solver::EquationVariableKind::differential,
        .nominal_scale = parameters_.design_feedwater_mass_flow_kg_s *
            parameters_.preheater_residence_time_s,
        .minimum = 1.0e-6,
        .maximum = parameters_.maximum_feedwater_mass_flow_kg_s *
            parameters_.preheater_residence_time_s * 4.0,
        .snapshot_required = true,
        .unit = "kg"});
    descriptor_.variables.push_back({
        .id = "preheater_liquid_enthalpy_j_kg",
        .kind = solver::EquationVariableKind::differential,
        .nominal_scale = 1.0e6,
        .minimum = 1.0e4,
        .maximum = 2.0e6,
        .snapshot_required = true,
        .unit = "J/kg"});
    descriptor_.variables.push_back({
        .id = "separator_liquid_mass_kg",
        .kind = solver::EquationVariableKind::differential,
        .nominal_scale = parameters_.design_circulation_mass_flow_kg_s *
            parameters_.separator_liquid_residence_time_s,
        .minimum = 1.0e-6,
        .maximum = parameters_.maximum_circulation_mass_flow_kg_s *
            parameters_.separator_liquid_residence_time_s * 2.0,
        .snapshot_required = true,
        .unit = "kg"});
    descriptor_.variables.push_back({
        .id = "separator_liquid_enthalpy_j_kg",
        .kind = solver::EquationVariableKind::differential,
        .nominal_scale = 1.25e6,
        .minimum = 1.0e4,
        .maximum = 2.0e6,
        .snapshot_required = true,
        .unit = "J/kg"});
    descriptor_.variables.push_back({
        .id = "downcomer_liquid_mass_kg",
        .kind = solver::EquationVariableKind::algebraic,
        .nominal_scale = parameters_.design_circulation_mass_flow_kg_s * 5.0,
        .minimum = 1.0e-6,
        .maximum = parameters_.maximum_circulation_mass_flow_kg_s * 60.0,
        .snapshot_required = true,
        .unit = "kg"});
    descriptor_.variables.push_back({
        .id = "downcomer_liquid_enthalpy_j_kg",
        .kind = solver::EquationVariableKind::differential,
        .nominal_scale = 1.25e6,
        .minimum = 1.0e4,
        .maximum = 2.0e6,
        .snapshot_required = true,
        .unit = "J/kg"});
    descriptor_.variables.push_back({
        .id = "separator_vapor_pressure_pa",
        .kind = solver::EquationVariableKind::differential,
        .nominal_scale = 1.0e6,
        .minimum = parameters_.minimum_secondary_pressure_pa,
        .maximum = parameters_.maximum_secondary_pressure_pa,
        .snapshot_required = true,
        .unit = "Pa"});
    descriptor_.variables.push_back({
        .id = "separator_vapor_enthalpy_j_kg",
        .kind = solver::EquationVariableKind::differential,
        .nominal_scale = 2.8e6,
        .minimum = 2.0e6,
        .maximum = 4.0e6,
        .snapshot_required = true,
        .unit = "J/kg"});
    descriptor_.variables.push_back({
        .id = "separator_outlet_vapor_mass_fraction",
        .kind = solver::EquationVariableKind::differential,
        .nominal_scale = 1.0,
        .minimum = parameters_.minimum_steam_vapor_mass_fraction,
        .maximum = 1.0,
        .snapshot_required = true,
        .unit = "1"});
    const std::array<std::pair<std::string, double>, 5U> flows{
        std::pair{"primary_mass_flow_kg_s",
            parameters_.maximum_primary_mass_flow_kg_s},
        std::pair{"feedwater_mass_flow_kg_s",
            parameters_.maximum_feedwater_mass_flow_kg_s},
        std::pair{"steam_mass_flow_kg_s",
            parameters_.maximum_steam_mass_flow_kg_s},
        std::pair{"blowdown_mass_flow_kg_s",
            parameters_.maximum_blowdown_mass_flow_kg_s},
        std::pair{"circulation_mass_flow_kg_s",
            parameters_.maximum_circulation_mass_flow_kg_s}};
    for (std::size_t index = 0U; index < flows.size(); ++index) {
        descriptor_.variables.push_back({
            .id = flows[index].first,
            .kind = index == 4U
                ? solver::EquationVariableKind::differential
                : solver::EquationVariableKind::algebraic,
            .nominal_scale = flows[index].second,
            .minimum = index == 4U ? 1.0e-8 : 0.0,
            .maximum = flows[index].second,
            .snapshot_required = true,
            .unit = "kg/s"});
    }
    for (std::size_t segment = 0U; segment < secondary_segments; ++segment) {
        descriptor_.variables.push_back({
            .id = "riser_segment_" + std::to_string(segment + 1U) +
                "_void_fraction",
            .kind = solver::EquationVariableKind::differential,
            .nominal_scale = 0.2,
            .minimum = parameters_.minimum_riser_void_fraction,
            .maximum = parameters_.maximum_riser_void_fraction,
            .snapshot_required = true,
            .unit = "1"});
    }
    for (std::size_t segment = 0U; segment < segments; ++segment) {
        descriptor_.variables.push_back({
            .id = "primary_segment_" + std::to_string(segment + 1U) +
                "_outlet_enthalpy_j_kg",
            .kind = solver::EquationVariableKind::algebraic,
            .nominal_scale = 1.5e6,
            .minimum = 1.0e4,
            .maximum = 3.0e6,
            .snapshot_required = true,
            .unit = "J/kg"});
    }
    for (std::size_t segment = 0U; segment < segments; ++segment) {
        descriptor_.variables.push_back({
            .id = "tube_wall_segment_" + std::to_string(segment + 1U) +
                "_temperature_k",
            .kind = solver::EquationVariableKind::differential,
            .nominal_scale = parameters_.nominal_wall_temperature_k,
            .minimum = parameters_.minimum_wall_temperature_k,
            .maximum = parameters_.maximum_wall_temperature_k,
            .snapshot_required = true,
            .unit = "K"});
    }
    descriptor_.equation_ids = {
        "primary_pressure_drop",
        "feedwater_pressure_drop",
        "steam_pressure_drop",
        "blowdown_mass_flow_setpoint",
        "natural_circulation_pressure_balance",
    };
    for (std::size_t segment = 0U; segment < secondary_segments; ++segment) {
        descriptor_.equation_ids.push_back(
            "riser_segment_" + std::to_string(segment + 1U) +
            "_void_fraction_response");
    }
    const std::array<std::string, 11U> secondary_equations{
        "preheater_liquid_mass_balance",
        "preheater_liquid_energy_balance",
        "separator_liquid_mass_balance",
        "separator_liquid_energy_balance",
        "downcomer_flooded_volume_constraint",
        "downcomer_liquid_energy_balance",
        "separator_vapor_mass_balance",
        "separator_vapor_energy_balance",
        "separator_outlet_quality_response",
        "boiling_region_mass_balance",
        "boiling_region_energy_balance",
    };
    descriptor_.equation_ids.insert(
        descriptor_.equation_ids.end(),
        secondary_equations.begin(), secondary_equations.end());
    for (std::size_t segment = 0U; segment < segments; ++segment) {
        descriptor_.equation_ids.push_back(
            "primary_segment_" + std::to_string(segment + 1U) +
            "_energy_balance");
    }
    for (std::size_t segment = 0U; segment < segments; ++segment) {
        descriptor_.equation_ids.push_back(
            "tube_wall_segment_" + std::to_string(segment + 1U) +
            "_energy_balance");
    }
    descriptor_.inputs = {{
        .id = "blowdown_mass_flow_setpoint_kg_s",
        .nominal_scale = parameters_.design_blowdown_mass_flow_kg_s,
        .minimum = 0.0,
        .maximum = parameters_.maximum_blowdown_mass_flow_kg_s,
        .default_value = parameters_.design_blowdown_mass_flow_kg_s,
        .unit = "kg/s",
    }, {
        .id = "feedwater_isolated",
        .nominal_scale = 1.0,
        .minimum = 0.0,
        .maximum = 1.0,
        .default_value = 0.0,
        .unit = "1",
    }};
    // Publish an enclosing range for the raw control signal. These are neither
    // transmitter calibration limits nor operating trips. The existing true-level
    // and segment void limits still independently constrain the physical state.
    const double max_indication = indicated_level(parameters_,
        parameters_.maximum_true_level_m, parameters_.maximum_riser_void_fraction);
    if (!std::isfinite(max_indication)) {
        throw std::invalid_argument("PWR U-tube steam-generator indicated level range must be finite");
    }
    descriptor_.control_measurements = {
        {
            .id = "true_level_m",
            .minimum = parameters_.minimum_true_level_m,
            .maximum = parameters_.maximum_true_level_m,
            .unit = "m",
        },
        {
            .id = "indicated_level_m",
            .minimum = parameters_.minimum_true_level_m,
            .maximum = max_indication,
            .unit = "m",
        },
    };
    solver::EquationBlockInternalSolvePartition partition;
    partition.variable_indices.resize(descriptor_.variables.size());
    partition.equation_indices.resize(descriptor_.equation_count);
    std::iota(
        partition.variable_indices.begin(),
        partition.variable_indices.end(), 0U);
    std::iota(
        partition.equation_indices.begin(),
        partition.equation_indices.end(), 0U);
    partition.static_condensation_trial_enabled = true;
    descriptor_.internal_solve_partition = std::move(partition);
}

const solver::EquationBlockDescriptor&
PwrUTubeSteamGeneratorEquationBlockDefinition::descriptor()
    const noexcept {
    return descriptor_;
}

double PwrUTubeSteamGeneratorEquationBlockDefinition::control_measurement(
    const std::size_t measurement_index,
    const core::ModelState& committed) const {
    const PwrUTubeSteamGeneratorEvaluation value =
        evaluate_pwr_u_tube_steam_generator(
            parameters_, committed, committed, 0.02);
    if (measurement_index == 0U) {
        return value.true_level_m;
    }
    if (measurement_index == 1U) {
        return value.indicated_level_m;
    }
    throw std::out_of_range(
        "PWR U-tube steam-generator control measurement index is invalid");
}

void PwrUTubeSteamGeneratorEquationBlockDefinition::append_sparsity(
    const solver::EquationBlockLocation location,
    const solver::DofLayout& layout,
    std::vector<solver::SparseEntry>& entries) const {
    const std::size_t segments = parameters_.primary_segment_count;
    const std::size_t secondary_segments =
        parameters_.secondary_riser_segment_count;
    const std::size_t coordinate_count =
        steam_generator_external_coordinate_count +
        descriptor_.variables.size();
    std::array<std::size_t, maximum_steam_generator_coordinates> columns{};
    columns[primary_inlet_pressure] = endpoint_pressure_column(
        parameters_.primary_in, layout);
    columns[primary_inlet_enthalpy] = endpoint_enthalpy_column(
        parameters_.primary_in, layout, thermo::Phase::liquid);
    columns[primary_outlet_pressure] = endpoint_pressure_column(
        parameters_.primary_out, layout);
    columns[feedwater_inlet_pressure] = endpoint_pressure_column(
        parameters_.feedwater_in, layout);
    columns[feedwater_inlet_enthalpy] = endpoint_enthalpy_column(
        parameters_.feedwater_in, layout, thermo::Phase::liquid);
    columns[steam_outlet_pressure] = endpoint_pressure_column(
        parameters_.steam_out, layout);
    columns[blowdown_outlet_pressure] = endpoint_pressure_column(
        parameters_.blowdown_out, layout);
    for (std::size_t index = steam_generator_external_coordinate_count;
         index < coordinate_count; ++index) {
        columns[index] = location.global_variable_begin + index -
            steam_generator_external_coordinate_count;
    }
    for (std::size_t row = 0U; row < descriptor_.equation_count; ++row) {
        for (std::size_t column = 0U; column < coordinate_count; ++column) {
            entries.push_back({
                location.global_equation_begin + row, columns[column]});
        }
    }
    const auto primary_in_rows = endpoint_rows(parameters_.primary_in, layout);
    const auto primary_out_rows = endpoint_rows(parameters_.primary_out, layout);
    const auto feedwater_rows = endpoint_rows(parameters_.feedwater_in, layout);
    const auto steam_rows = endpoint_rows(parameters_.steam_out, layout);
    const auto blowdown_rows = endpoint_rows(parameters_.blowdown_out, layout);
    entries.push_back({
        primary_in_rows[1], columns[primary_flow_coordinate()]});
    entries.push_back({
        primary_in_rows[3], columns[primary_inlet_enthalpy]});
    entries.push_back({
        primary_in_rows[3], columns[primary_flow_coordinate()]});
    entries.push_back({
        primary_out_rows[1], columns[primary_flow_coordinate()]});
    entries.push_back({
        primary_out_rows[3], columns[primary_flow_coordinate()]});
    entries.push_back({
        primary_out_rows[3],
        columns[primary_enthalpy_coordinate(
            secondary_segments, segments - 1U)]});
    entries.push_back({
        feedwater_rows[1], columns[feedwater_flow_coordinate()]});
    entries.push_back({
        feedwater_rows[3], columns[feedwater_inlet_enthalpy]});
    entries.push_back({
        feedwater_rows[3], columns[feedwater_flow_coordinate()]});
    for (const std::size_t row : steam_rows) {
        for (std::size_t column = 0U; column < coordinate_count; ++column) {
            entries.push_back({row, columns[column]});
        }
    }
    entries.push_back({
        blowdown_rows[1], columns[blowdown_flow_coordinate()]});
    entries.push_back({
        blowdown_rows[3],
        columns[downcomer_liquid_enthalpy_coordinate()]});
    entries.push_back({
        blowdown_rows[3], columns[blowdown_flow_coordinate()]});
}

std::unique_ptr<solver::CompiledEquationBlock>
PwrUTubeSteamGeneratorEquationBlockDefinition::compile(
    const solver::EquationBlockLocation location,
    const solver::CscPattern& pattern) const {
    return std::make_unique<CompiledPwrUTubeSteamGeneratorBlock>(
        parameters_, descriptor_, location, pattern);
}

std::shared_ptr<const solver::EquationBlockDefinition>
make_pwr_u_tube_steam_generator_equation_block(
    PwrUTubeSteamGeneratorParameters parameters) {
    return std::make_shared<PwrUTubeSteamGeneratorEquationBlockDefinition>(
        std::move(parameters));
}

}  // namespace pts::devices
