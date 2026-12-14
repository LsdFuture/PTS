#include "pts/devices/shell_and_tube_surface_condenser.hpp"

#include "pts/thermo/seuif97_backend.hpp"
#include "pts/thermo/phase_property_access.hpp"

#include <algorithm>
#include <array>
#include <cmath>
#include <limits>
#include <numeric>
#include <optional>
#include <sstream>
#include <stdexcept>
#include <string>
#include <utility>

namespace pts::devices {
namespace {

constexpr double closed_flow_trial_band_kg_s = 1.0e-4;

constexpr double gravity_m_s2 = 9.80665;
constexpr double dry_air_specific_gas_constant_j_kg_k = 287.05;
constexpr double dry_air_specific_heat_cv_j_kg_k = 718.0;
constexpr double dry_air_specific_heat_cp_j_kg_k =
    dry_air_specific_heat_cv_j_kg_k +
    dry_air_specific_gas_constant_j_kg_k;

constexpr std::size_t steam_inlet_pressure = 0U;
constexpr std::size_t steam_inlet_void_fraction = 1U;
constexpr std::size_t steam_inlet_vapor_enthalpy = 2U;
constexpr std::size_t steam_inlet_liquid_enthalpy = 3U;
constexpr std::size_t condensate_outlet_pressure = 4U;
constexpr std::size_t cooling_inlet_pressure = 5U;
constexpr std::size_t cooling_inlet_enthalpy = 6U;
constexpr std::size_t cooling_outlet_pressure = 7U;
constexpr std::size_t steam_inlet_coordinate_count = 4U;

constexpr std::size_t shell_pressure_coordinate() { return 8U; }
constexpr std::size_t hotwell_mass_coordinate() { return 9U; }
constexpr std::size_t steam_flow_coordinate() { return 10U; }
constexpr std::size_t condensate_flow_coordinate() { return 11U; }
constexpr std::size_t cooling_flow_coordinate() { return 12U; }
constexpr std::size_t noncondensable_mass_coordinate() { return 13U; }
constexpr std::size_t optional_noncondensable_count(
    const bool enabled) { return enabled ? 1U : 0U; }
constexpr std::size_t cooling_enthalpy_coordinate(
    const std::size_t segment,
    const bool noncondensable_enabled = false) {
    return 13U + optional_noncondensable_count(noncondensable_enabled) +
        segment;
}
constexpr std::size_t wall_temperature_coordinate(
    const std::size_t segments,
    const std::size_t segment,
    const bool noncondensable_enabled = false) {
    return 13U + optional_noncondensable_count(noncondensable_enabled) +
        segments + segment;
}

template <typename Visitor>
void for_each_condenser_local_dependency(
    const std::size_t segments,
    const bool cooling_water_correlation_enabled,
    const bool noncondensable_enabled,
    const bool air_removal_device_enabled,
    Visitor&& visitor) {
    const auto add = [&visitor](const std::size_t row, const std::size_t column) {
        visitor(row, column);
    };

    add(0U, steam_inlet_pressure);
    add(0U, shell_pressure_coordinate());
    if (noncondensable_enabled) {
        add(0U, hotwell_mass_coordinate());
        add(0U, noncondensable_mass_coordinate());
    }
    add(0U, steam_flow_coordinate());

    add(1U, condensate_outlet_pressure);
    add(1U, shell_pressure_coordinate());
    add(1U, hotwell_mass_coordinate());
    if (noncondensable_enabled) {
        add(1U, noncondensable_mass_coordinate());
    }
    add(1U, condensate_flow_coordinate());

    add(2U, cooling_inlet_pressure);
    add(2U, cooling_outlet_pressure);
    add(2U, cooling_flow_coordinate());

    add(3U, shell_pressure_coordinate());
    add(3U, hotwell_mass_coordinate());
    add(3U, steam_flow_coordinate());
    add(3U, condensate_flow_coordinate());

    for (std::size_t coordinate = 0U;
         coordinate < steam_inlet_coordinate_count; ++coordinate) {
        add(4U, coordinate);
    }
    add(4U, shell_pressure_coordinate());
    add(4U, hotwell_mass_coordinate());
    add(4U, steam_flow_coordinate());
    add(4U, condensate_flow_coordinate());
    if (noncondensable_enabled) {
        add(4U, noncondensable_mass_coordinate());
    }
    for (std::size_t segment = 0U; segment < segments; ++segment) {
        add(4U, wall_temperature_coordinate(
            segments, segment, noncondensable_enabled));

        const std::size_t cooling_row = 5U + segment;
        const std::size_t wall_row = 5U + segments + segment;
        const std::size_t h_in_coordinate = segment == 0U
            ? cooling_inlet_enthalpy
            : cooling_enthalpy_coordinate(
                  segment - 1U, noncondensable_enabled);
        const std::size_t h_out_coordinate =
            cooling_enthalpy_coordinate(segment, noncondensable_enabled);
        const std::size_t wall_coordinate =
            wall_temperature_coordinate(
                segments, segment, noncondensable_enabled);

        add(cooling_row, cooling_inlet_pressure);
        add(cooling_row, cooling_outlet_pressure);
        add(cooling_row, h_in_coordinate);
        add(cooling_row, h_out_coordinate);
        add(cooling_row, cooling_flow_coordinate());
        add(cooling_row, wall_coordinate);

        add(wall_row, shell_pressure_coordinate());
        if (noncondensable_enabled) {
            add(wall_row, hotwell_mass_coordinate());
            add(wall_row, noncondensable_mass_coordinate());
        }
        add(wall_row, cooling_inlet_pressure);
        add(wall_row, cooling_outlet_pressure);
        add(wall_row, h_in_coordinate);
        add(wall_row, h_out_coordinate);
        if (cooling_water_correlation_enabled) {
            add(wall_row, cooling_flow_coordinate());
        }
        add(wall_row, wall_coordinate);
    }
    if (noncondensable_enabled) {
        const std::size_t gas_row = 5U + 2U * segments;
        add(gas_row, noncondensable_mass_coordinate());
        if (air_removal_device_enabled) {
            add(gas_row, shell_pressure_coordinate());
            add(gas_row, hotwell_mass_coordinate());
        }
    }
}

bool positive_finite(const double value) {
    return std::isfinite(value) && value > 0.0;
}

bool finite_in_range(
    const double value,
    const double minimum,
    const double maximum) {
    return std::isfinite(value) && value >= minimum && value <= maximum;
}

void validate_cooling_water_correlation(
    const std::optional<HeatExchangerSideCorrelation>& correlation) {
    if (!correlation.has_value()) {
        return;
    }
    const auto& value = *correlation;
    if (!positive_finite(value.reference_pressure_pa) ||
        !positive_finite(value.reference_temperature_k)) {
        throw std::invalid_argument(
            "surface-condenser cooling-water correlation reference state "
            "is invalid");
    }
    if (value.heat_transfer_model ==
            physics::SinglePhaseHeatTransferModel::design_point_power_law &&
        (!finite_in_range(
             value.heat_transfer_mass_flow_exponent, 0.0, 2.0) ||
         !finite_in_range(
             value.heat_transfer_temperature_exponent, -2.0, 2.0) ||
         !finite_in_range(
             value.heat_transfer_pressure_exponent, -2.0, 2.0))) {
        throw std::invalid_argument(
            "surface-condenser cooling-water power-law correlation is "
            "invalid");
    }
    if (value.heat_transfer_model ==
            physics::SinglePhaseHeatTransferModel::reynolds_prandtl &&
        (!positive_finite(value.flow_area_m2) ||
         !positive_finite(value.hydraulic_diameter_m) ||
         !positive_finite(value.minimum_heat_transfer_multiplier) ||
         !positive_finite(value.maximum_heat_transfer_multiplier) ||
         value.minimum_heat_transfer_multiplier >
             value.maximum_heat_transfer_multiplier)) {
        throw std::invalid_argument(
            "surface-condenser cooling-water Reynolds-Prandtl geometry is "
            "invalid");
    }
}

physics::SinglePhaseTransportState transport_state(
    const thermo::PhaseState& state) {
    return {
        .dynamic_viscosity_pa_s = state.dynamic_viscosity_pa_s,
        .thermal_conductivity_w_m_k =
            state.thermal_conductivity_w_m_k,
        .specific_heat_cp_j_kg_k = state.specific_heat_cp_j_kg_k,
        .d_viscosity_d_pressure_at_enthalpy =
            state.d_viscosity_d_pressure,
        .d_viscosity_d_enthalpy_at_pressure =
            state.d_viscosity_d_enthalpy,
        .d_conductivity_d_pressure_at_enthalpy =
            state.d_conductivity_d_pressure,
        .d_conductivity_d_enthalpy_at_pressure =
            state.d_conductivity_d_enthalpy,
        .d_specific_heat_cp_d_pressure_at_enthalpy =
            state.d_specific_heat_cp_d_pressure,
        .d_specific_heat_cp_d_enthalpy_at_pressure =
            state.d_specific_heat_cp_d_enthalpy,
    };
}

physics::SinglePhaseTransportState reference_transport_state(
    const TwoPhaseFluidEndpoint& endpoint,
    const HeatExchangerSideCorrelation& correlation) {
    const auto backend = endpoint.property_backend != nullptr
        ? endpoint.property_backend
        : std::make_shared<thermo::Seuif97Backend>();
    const auto state = backend->evaluate(thermo::PressureTemperaturePoint{
        correlation.reference_pressure_pa,
        correlation.reference_temperature_k});
    return {
        .dynamic_viscosity_pa_s = state.dynamic_viscosity_pa_s,
        .thermal_conductivity_w_m_k =
            state.thermal_conductivity_w_m_k,
        .specific_heat_cp_j_kg_k = state.specific_heat_cp_j_kg_k,
    };
}

struct CoolingWaterHeatEvaluation {
    double heat_w{};
    double conductance_w_k{};
    double heat_transfer_coefficient_w_m2_k{};
    double multiplier{1.0};
    double reynolds_number{};
    double prandtl_number{};
    double nusselt_number{};
    double d_heat_d_average_pressure{};
    double d_heat_d_inlet_enthalpy{};
    double d_heat_d_outlet_enthalpy{};
    double d_heat_d_mass_flow{};
    double d_heat_d_wall_temperature{};
};

CoolingWaterHeatEvaluation evaluate_cooling_water_heat(
    const ShellAndTubeSurfaceCondenserParameters& p,
    const std::size_t segments,
    const double mass_flow_kg_s,
    const double average_pressure_pa,
    const thermo::PhaseState& bulk,
    const physics::SinglePhaseTransportState* reference_transport,
    const double wall_temperature_k) {
    double multiplier = 1.0;
    double d_multiplier_d_flow = 0.0;
    double d_multiplier_d_pressure = 0.0;
    double d_multiplier_d_enthalpy = 0.0;
    CoolingWaterHeatEvaluation result;
    if (p.cooling_water_side_correlation.has_value()) {
        const auto& correlation = *p.cooling_water_side_correlation;
        if (correlation.heat_transfer_model ==
            physics::SinglePhaseHeatTransferModel::reynolds_prandtl) {
            if (reference_transport == nullptr) {
                throw std::logic_error(
                    "surface-condenser cooling-water reference transport is "
                    "missing");
            }
            const auto physical =
                physics::evaluate_single_phase_forced_convection(
                    {
                        .design_mass_flow_kg_s =
                            p.design_cooling_water_mass_flow_kg_s,
                        .flow_area_m2 = correlation.flow_area_m2,
                        .hydraulic_diameter_m =
                            correlation.hydraulic_diameter_m,
                        .minimum_multiplier =
                            correlation.minimum_heat_transfer_multiplier,
                        .maximum_multiplier =
                            correlation.maximum_heat_transfer_multiplier,
                    },
                    mass_flow_kg_s,
                    transport_state(bulk),
                    *reference_transport);
            multiplier = physical.conductance_multiplier;
            d_multiplier_d_flow = physical.d_multiplier_d_mass_flow;
            d_multiplier_d_pressure =
                physical.d_multiplier_d_pressure_at_enthalpy;
            d_multiplier_d_enthalpy =
                physical.d_multiplier_d_enthalpy_at_pressure;
            result.reynolds_number = physical.reynolds_number;
            result.prandtl_number = physical.prandtl_number;
            result.nusselt_number = physical.nusselt_number;
        } else {
            multiplier =
                std::pow(
                    mass_flow_kg_s /
                        p.design_cooling_water_mass_flow_kg_s,
                    correlation.heat_transfer_mass_flow_exponent) *
                std::pow(
                    bulk.temperature_k /
                        correlation.reference_temperature_k,
                    correlation.heat_transfer_temperature_exponent) *
                std::pow(
                    average_pressure_pa /
                        correlation.reference_pressure_pa,
                    correlation.heat_transfer_pressure_exponent);
            d_multiplier_d_flow = multiplier *
                correlation.heat_transfer_mass_flow_exponent /
                mass_flow_kg_s;
            const double d_multiplier_d_temperature = multiplier *
                correlation.heat_transfer_temperature_exponent /
                bulk.temperature_k;
            d_multiplier_d_pressure = multiplier *
                    correlation.heat_transfer_pressure_exponent /
                    average_pressure_pa +
                d_multiplier_d_temperature *
                    bulk.d_temperature_d_pressure;
            d_multiplier_d_enthalpy = d_multiplier_d_temperature *
                bulk.d_temperature_d_enthalpy;
        }
    }
    const HeatTransferSurfaceEvaluation surface =
        p.heat_transfer_geometry.has_value()
        ? evaluate_heat_transfer_surface(
              p.cooling_water_side_conductance_w_k,
              segments,
              multiplier,
              p.heat_transfer_geometry->second_side_area_m2,
              p.heat_transfer_geometry
                  ->second_side_fouling_resistance_m2_k_w,
              0.5 * p.heat_transfer_geometry->wall_thermal_resistance_k_w)
        : HeatTransferSurfaceEvaluation{
              .effective_segment_conductance_w_k =
                  p.cooling_water_side_conductance_w_k * multiplier /
                  static_cast<double>(segments),
              .d_conductance_d_multiplier_w_k =
                  p.cooling_water_side_conductance_w_k /
                  static_cast<double>(segments)};
    result.conductance_w_k = surface.effective_segment_conductance_w_k;
    result.heat_transfer_coefficient_w_m2_k =
        surface.film_heat_transfer_coefficient_w_m2_k;
    result.multiplier = multiplier;
    const double temperature_difference =
        wall_temperature_k - bulk.temperature_k;
    result.heat_w = result.conductance_w_k * temperature_difference;
    const double d_conductance_d_pressure =
        surface.d_conductance_d_multiplier_w_k *
        d_multiplier_d_pressure;
    const double d_conductance_d_enthalpy =
        surface.d_conductance_d_multiplier_w_k *
        d_multiplier_d_enthalpy;
    result.d_heat_d_average_pressure =
        d_conductance_d_pressure * temperature_difference -
        result.conductance_w_k * bulk.d_temperature_d_pressure;
    result.d_heat_d_inlet_enthalpy = 0.5 *
        (d_conductance_d_enthalpy * temperature_difference -
         result.conductance_w_k * bulk.d_temperature_d_enthalpy);
    result.d_heat_d_outlet_enthalpy =
        result.d_heat_d_inlet_enthalpy;
    result.d_heat_d_mass_flow =
        surface.d_conductance_d_multiplier_w_k *
        d_multiplier_d_flow * temperature_difference;
    result.d_heat_d_wall_temperature = result.conductance_w_k;
    return result;
}

constexpr std::size_t shell_pressure_value(
    const ShellAndTubeSurfaceCondenserParameters& p) {
    return p.first_device_value;
}
constexpr std::size_t hotwell_mass_value(
    const ShellAndTubeSurfaceCondenserParameters& p) {
    return p.first_device_value + 1U;
}
constexpr std::size_t steam_flow_value(
    const ShellAndTubeSurfaceCondenserParameters& p) {
    return p.first_device_value + 2U;
}
constexpr std::size_t condensate_flow_value(
    const ShellAndTubeSurfaceCondenserParameters& p) {
    return p.first_device_value + 3U;
}
constexpr std::size_t cooling_flow_value(
    const ShellAndTubeSurfaceCondenserParameters& p) {
    return p.first_device_value + 4U;
}
constexpr bool noncondensable_gas_enabled(
    const ShellAndTubeSurfaceCondenserParameters& p) {
    return p.noncondensable_gas.has_value();
}
constexpr bool air_removal_device_enabled(
    const ShellAndTubeSurfaceCondenserParameters& p) {
    return p.noncondensable_gas.has_value() &&
        p.noncondensable_gas->air_removal_device.model ==
            CondenserAirRemovalModel::pressure_capacity_curve;
}
constexpr bool prescribed_air_removal_input_enabled(
    const ShellAndTubeSurfaceCondenserParameters& p) {
    return p.noncondensable_gas.has_value() &&
        !p.external_air_removal_connected &&
        p.noncondensable_gas->air_removal_device.model !=
            CondenserAirRemovalModel::none;
}
constexpr std::size_t condenser_base_variable_count(
    const ShellAndTubeSurfaceCondenserParameters& p) {
    return 5U + optional_noncondensable_count(
        noncondensable_gas_enabled(p));
}
constexpr std::size_t noncondensable_mass_value(
    const ShellAndTubeSurfaceCondenserParameters& p) {
    return p.first_device_value + 5U;
}
constexpr std::size_t cooling_enthalpy_value(
    const ShellAndTubeSurfaceCondenserParameters& p,
    const std::size_t segment) {
    return p.first_device_value + condenser_base_variable_count(p) + segment;
}
constexpr std::size_t wall_temperature_value(
    const ShellAndTubeSurfaceCondenserParameters& p,
    const std::size_t segments,
    const std::size_t segment) {
    return p.first_device_value + condenser_base_variable_count(p) +
        segments + segment;
}

std::size_t tube_segment_count(
    const ShellAndTubeSurfaceCondenserParameters& p) {
    return p.tube_pass_count * p.segments_per_pass;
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
        throw std::invalid_argument(std::string("surface-condenser ") + role +
            " endpoint is not phase-compatible water/steam");
    }
}

void validate_parameters(
    const ShellAndTubeSurfaceCondenserParameters& p,
    const bool prepare_phase_reference = true) {
    validate_endpoint(
        p.exhaust_steam_in, solver::FluidPhaseCapability::vapor,
        "exhaust-steam inlet");
    validate_endpoint(
        p.condensate_out, solver::FluidPhaseCapability::liquid,
        "condensate outlet");
    validate_endpoint(
        p.cooling_water_in, solver::FluidPhaseCapability::liquid,
        "cooling-water inlet");
    validate_endpoint(
        p.cooling_water_out, solver::FluidPhaseCapability::liquid,
        "cooling-water outlet");
    const std::array<const TwoPhaseFluidEndpoint*, 4U> endpoints{
        &p.exhaust_steam_in, &p.condensate_out,
        &p.cooling_water_in, &p.cooling_water_out};
    for (std::size_t left = 0U; left < endpoints.size(); ++left) {
        for (std::size_t right = left + 1U; right < endpoints.size(); ++right) {
            if (same_endpoint(*endpoints[left], *endpoints[right])) {
                throw std::invalid_argument(
                    "surface-condenser endpoints must be distinct");
            }
        }
    }
    const auto positive_finite = [](const double value) {
        return std::isfinite(value) && value > 0.0;
    };
    if ((p.tube_pass_count != 1U && p.tube_pass_count != 2U) ||
        p.segments_per_pass == 0U ||
        p.segments_per_pass > maximum_condenser_segments_per_pass ||
        !positive_finite(p.steam_side_conductance_w_k) ||
        !positive_finite(p.cooling_water_side_conductance_w_k) ||
        !positive_finite(p.tube_wall_heat_capacity_j_k) ||
        !positive_finite(p.shell_volume_m3) ||
        !positive_finite(p.hotwell_cross_section_area_m2) ||
        !std::isfinite(p.minimum_hotwell_level_m) ||
        p.minimum_hotwell_level_m < 0.0 ||
        !positive_finite(p.maximum_hotwell_level_m) ||
        !std::isfinite(p.nominal_hotwell_level_m) ||
        p.minimum_hotwell_level_m >= p.maximum_hotwell_level_m ||
        p.nominal_hotwell_level_m < p.minimum_hotwell_level_m ||
        p.nominal_hotwell_level_m > p.maximum_hotwell_level_m ||
        p.maximum_hotwell_level_m * p.hotwell_cross_section_area_m2 >=
            p.shell_volume_m3 ||
        !positive_finite(p.design_steam_mass_flow_kg_s) ||
        !positive_finite(p.design_condensate_mass_flow_kg_s) ||
        !positive_finite(p.design_cooling_water_mass_flow_kg_s) ||
        !positive_finite(p.design_steam_pressure_drop_pa) ||
        !positive_finite(p.design_condensate_pressure_drop_pa) ||
        !positive_finite(p.design_cooling_water_pressure_drop_pa) ||
        !positive_finite(p.maximum_steam_mass_flow_kg_s) ||
        !positive_finite(p.maximum_condensate_mass_flow_kg_s) ||
        !positive_finite(p.maximum_cooling_water_mass_flow_kg_s) ||
        p.maximum_steam_mass_flow_kg_s < p.design_steam_mass_flow_kg_s ||
        p.maximum_condensate_mass_flow_kg_s <
            p.design_condensate_mass_flow_kg_s ||
        p.maximum_cooling_water_mass_flow_kg_s <
            p.design_cooling_water_mass_flow_kg_s ||
        !std::isfinite(p.minimum_inlet_vapor_mass_fraction) ||
        p.minimum_inlet_vapor_mass_fraction < 0.5 ||
        p.minimum_inlet_vapor_mass_fraction > 1.0 ||
        !std::isfinite(p.minimum_liquid_mass_fraction) ||
        p.minimum_liquid_mass_fraction < 0.9 ||
        p.minimum_liquid_mass_fraction > 1.0 ||
        !positive_finite(p.minimum_shell_pressure_pa) ||
        !positive_finite(p.maximum_shell_pressure_pa) ||
        p.minimum_shell_pressure_pa <
            thermo::first_release_minimum_pressure_pa ||
        p.maximum_shell_pressure_pa >
            thermo::first_release_maximum_pressure_pa ||
        p.minimum_shell_pressure_pa >= p.maximum_shell_pressure_pa ||
        !std::isfinite(p.minimum_wall_temperature_k) ||
        !std::isfinite(p.maximum_wall_temperature_k) ||
        !std::isfinite(p.nominal_wall_temperature_k) ||
        p.minimum_wall_temperature_k >= p.maximum_wall_temperature_k ||
        p.nominal_wall_temperature_k < p.minimum_wall_temperature_k ||
        p.nominal_wall_temperature_k > p.maximum_wall_temperature_k) {
        throw std::invalid_argument(
            "surface-condenser parameters are outside their domain");
    }
    if (p.steam_side_correlation.has_value()) {
        const auto properties =
            p.exhaust_steam_in.phase_property_backend != nullptr
            ? p.exhaust_steam_in.phase_property_backend
            : thermo::default_water_steam_phase_property_backend();
        if (prepare_phase_reference) {
            physics::validate_phase_change_heat_transfer_parameters(
                *p.steam_side_correlation, *properties);
        }
        if (p.steam_side_correlation->model != physics::
                PhaseChangeHeatTransferModel::nusselt_film_condensation) {
            throw std::invalid_argument(
                "surface-condenser steam side requires a film-condensation "
                "correlation");
        }
    }
    validate_cooling_water_correlation(
        p.cooling_water_side_correlation);
    if (p.heat_transfer_geometry.has_value()) {
        validate_two_side_heat_transfer_geometry(
            *p.heat_transfer_geometry,
            p.steam_side_conductance_w_k,
            p.cooling_water_side_conductance_w_k);
    }
    if (p.noncondensable_gas.has_value()) {
        const auto& gas = *p.noncondensable_gas;
        if (!positive_finite(gas.ingress_temperature_k) ||
            !std::isfinite(gas.default_ingress_mass_flow_kg_s) ||
            gas.default_ingress_mass_flow_kg_s < 0.0 ||
            !std::isfinite(gas.default_extraction_mass_flow_kg_s) ||
            gas.default_extraction_mass_flow_kg_s < 0.0 ||
            !positive_finite(gas.maximum_ingress_mass_flow_kg_s) ||
            !positive_finite(gas.maximum_extraction_mass_flow_kg_s) ||
            gas.default_ingress_mass_flow_kg_s >
                gas.maximum_ingress_mass_flow_kg_s ||
            gas.default_extraction_mass_flow_kg_s >
                gas.maximum_extraction_mass_flow_kg_s ||
            !positive_finite(gas.maximum_partial_pressure_pa) ||
            gas.maximum_partial_pressure_pa >= p.maximum_shell_pressure_pa ||
            !std::isfinite(gas.heat_transfer_degradation_coefficient) ||
            gas.heat_transfer_degradation_coefficient < 0.0 ||
            !finite_in_range(
                gas.heat_transfer_degradation_exponent, 1.0, 4.0) ||
            !finite_in_range(
                gas.minimum_heat_transfer_multiplier, 0.01, 1.0)) {
            throw std::invalid_argument(
                "surface-condenser noncondensable-gas parameters are "
                "outside their domain");
        }
        if (gas.air_removal_device.model ==
            CondenserAirRemovalModel::pressure_capacity_curve) {
            if (p.external_air_removal_connected) {
                throw std::invalid_argument(
                    "surface-condenser internal and external air-removal "
                    "models may not be enabled together");
            }
            const auto& device = gas.air_removal_device;
            if (!finite_in_range(device.default_command, 0.0, 1.0) ||
                !positive_finite(
                    device.rated_extraction_mass_flow_kg_s) ||
                device.rated_extraction_mass_flow_kg_s >
                    gas.maximum_extraction_mass_flow_kg_s ||
                !positive_finite(
                    device.reference_noncondensable_partial_pressure_pa) ||
                device.reference_noncondensable_partial_pressure_pa >
                    gas.maximum_partial_pressure_pa ||
                !finite_in_range(
                    device.capacity_pressure_exponent, 1.0, 4.0)) {
                throw std::invalid_argument(
                    "surface-condenser air-removal-device parameters are "
                "outside their domain");
            }
        }
        if (gas.air_removal_device.model == CondenserAirRemovalModel::none &&
            (p.external_air_removal_connected ||
             gas.default_extraction_mass_flow_kg_s != 0.0)) {
            throw std::invalid_argument(
                "surface-condenser no-air-removal mode conflicts with an "
                "extraction flow or independent air-removal device");
        }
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

std::size_t endpoint_void_fraction_column(
    const TwoPhaseFluidEndpoint& endpoint,
    const solver::DofLayout& layout) {
    return endpoint.kind == TwoPhaseFluidEndpointKind::network_node
        ? layout.node_dof(
              endpoint.node_index, solver::NodeVariable::void_fraction)
        : layout.device_dof(endpoint.device_value_indices[1]);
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
    const double vapor_density = properties.evaluate({
        thermo::Phase::vapor, state.pressure_pa,
        state.vapor_enthalpy_j_kg}).density_kg_m3;
    const double liquid_density = properties.evaluate({
        thermo::Phase::liquid, state.pressure_pa,
        state.liquid_enthalpy_j_kg}).density_kg_m3;
    const double vapor_inventory = state.void_fraction * vapor_density;
    const double liquid_inventory =
        (1.0 - state.void_fraction) * liquid_density;
    const double total = vapor_inventory + liquid_inventory;
    if (!(total > 0.0)) {
        return 0.0;
    }
    return phase == thermo::Phase::vapor
        ? vapor_inventory / total
        : liquid_inventory / total;
}

struct InletMixture {
    double vapor_mass_fraction{};
    double enthalpy_j_kg{};
    double vapor_transport_enthalpy_j_kg{};
    double liquid_transport_enthalpy_j_kg{};
    std::array<double, steam_inlet_coordinate_count>
        d_vapor_mass_fraction{};
    std::array<double, steam_inlet_coordinate_count>
        d_vapor_transport_enthalpy{};
    std::array<double, steam_inlet_coordinate_count>
        d_liquid_transport_enthalpy{};
    std::array<double, steam_inlet_coordinate_count> d_enthalpy{};
};

InletMixture evaluate_inlet_mixture(
    const core::NodeState& state,
    const thermo::PhasePropertyBackend& properties) {
    // Upstream storage and outgoing flux must use the same non-equilibrium
    // phase states. Saturation belongs to the condenser shell, not its inlet.
    const auto vapor = properties.evaluate({
        thermo::Phase::vapor, state.pressure_pa,
        state.vapor_enthalpy_j_kg});
    const auto liquid = properties.evaluate({
        thermo::Phase::liquid, state.pressure_pa,
        state.liquid_enthalpy_j_kg});
    const double d_vapor_density_d_pressure =
        vapor.d_density_d_pressure;
    const double d_liquid_density_d_pressure =
        liquid.d_density_d_pressure;
    const double vapor_mass = state.void_fraction * vapor.density_kg_m3;
    const double liquid_mass =
        (1.0 - state.void_fraction) * liquid.density_kg_m3;
    const double total_mass = vapor_mass + liquid_mass;
    if (!(total_mass > 0.0)) {
        throw std::out_of_range(
            "surface-condenser inlet mixture has no positive inventory");
    }
    InletMixture value;
    value.vapor_mass_fraction = vapor_mass / total_mass;
    const auto set_quality_derivative = [&] (
        const std::size_t coordinate,
        const double d_vapor_mass,
        const double d_liquid_mass) {
        value.d_vapor_mass_fraction[coordinate] =
            (d_vapor_mass * liquid_mass -
             vapor_mass * d_liquid_mass) /
            (total_mass * total_mass);
    };
    set_quality_derivative(
        steam_inlet_pressure,
        state.void_fraction * d_vapor_density_d_pressure,
        (1.0 - state.void_fraction) * d_liquid_density_d_pressure);
    set_quality_derivative(
        steam_inlet_void_fraction,
        vapor.density_kg_m3,
        -liquid.density_kg_m3);
    {
        set_quality_derivative(
            steam_inlet_vapor_enthalpy,
            state.void_fraction * vapor.d_density_d_enthalpy,
            0.0);
        set_quality_derivative(
            steam_inlet_liquid_enthalpy,
            0.0,
            (1.0 - state.void_fraction) * liquid.d_density_d_enthalpy);
    }
    {
        value.vapor_transport_enthalpy_j_kg =
            state.vapor_enthalpy_j_kg;
        value.liquid_transport_enthalpy_j_kg =
            state.liquid_enthalpy_j_kg;
        value.d_vapor_transport_enthalpy[steam_inlet_vapor_enthalpy] = 1.0;
        value.d_liquid_transport_enthalpy[steam_inlet_liquid_enthalpy] = 1.0;
    }
    value.enthalpy_j_kg = value.vapor_mass_fraction *
            value.vapor_transport_enthalpy_j_kg +
        (1.0 - value.vapor_mass_fraction) *
            value.liquid_transport_enthalpy_j_kg;
    for (std::size_t coordinate = 0U;
         coordinate < steam_inlet_coordinate_count; ++coordinate) {
        value.d_enthalpy[coordinate] =
            value.d_vapor_mass_fraction[coordinate] *
                (value.vapor_transport_enthalpy_j_kg -
                 value.liquid_transport_enthalpy_j_kg) +
            value.vapor_mass_fraction *
                value.d_vapor_transport_enthalpy[coordinate] +
            (1.0 - value.vapor_mass_fraction) *
                value.d_liquid_transport_enthalpy[coordinate];
    }
    return value;
}

void add_jacobian(
    ShellAndTubeSurfaceCondenserEvaluation& value,
    const std::size_t row,
    const std::size_t column,
    const double derivative) {
    value.jacobian[
        row * maximum_condenser_coordinates + column] += derivative;
}

struct ShellInventory {
    double vapor_mass_kg{};
    double vapor_volume_m3{};
    double total_mass_kg{};
    double total_internal_energy_j{};
    double d_total_mass_d_pressure{};
    double d_total_mass_d_hotwell_mass{};
    double d_total_energy_d_pressure{};
    double d_total_energy_d_hotwell_mass{};
    double d_vapor_volume_d_pressure{};
    double d_vapor_volume_d_hotwell_mass{};
    double saturation_temperature_derivative_k_pa{};
};

ShellInventory evaluate_shell_inventory(
    const ShellAndTubeSurfaceCondenserParameters& p,
    const thermo::SaturationState& saturation,
    const thermo::PhaseState& liquid,
    const thermo::PhaseState& vapor,
    const double hotwell_mass_kg) {
    const double d_liquid_density_d_pressure =
        liquid.d_density_d_pressure + liquid.d_density_d_enthalpy *
            saturation.d_liquid_enthalpy_d_pressure;
    const double d_vapor_density_d_pressure =
        vapor.d_density_d_pressure + vapor.d_density_d_enthalpy *
            saturation.d_vapor_enthalpy_d_pressure;
    const double d_liquid_internal_energy_d_pressure =
        liquid.d_internal_energy_d_pressure +
        liquid.d_internal_energy_d_enthalpy *
            saturation.d_liquid_enthalpy_d_pressure;
    const double d_vapor_internal_energy_d_pressure =
        vapor.d_internal_energy_d_pressure +
        vapor.d_internal_energy_d_enthalpy *
            saturation.d_vapor_enthalpy_d_pressure;
    const double liquid_volume = hotwell_mass_kg / liquid.density_kg_m3;
    const double vapor_volume = p.shell_volume_m3 - liquid_volume;
    const double vapor_mass = vapor.density_kg_m3 * vapor_volume;
    const double d_vapor_mass_d_hotwell_mass =
        -vapor.density_kg_m3 / liquid.density_kg_m3;
    const double d_vapor_mass_d_pressure =
        d_vapor_density_d_pressure * vapor_volume +
        vapor.density_kg_m3 * hotwell_mass_kg *
            d_liquid_density_d_pressure /
            (liquid.density_kg_m3 * liquid.density_kg_m3);
    return {
        .vapor_mass_kg = vapor_mass,
        .vapor_volume_m3 = vapor_volume,
        .total_mass_kg = hotwell_mass_kg + vapor_mass,
        .total_internal_energy_j =
            hotwell_mass_kg * liquid.specific_internal_energy_j_kg +
            vapor_mass * vapor.specific_internal_energy_j_kg,
        .d_total_mass_d_pressure = d_vapor_mass_d_pressure,
        .d_total_mass_d_hotwell_mass =
            1.0 + d_vapor_mass_d_hotwell_mass,
        .d_total_energy_d_pressure =
            hotwell_mass_kg * d_liquid_internal_energy_d_pressure +
            d_vapor_mass_d_pressure * vapor.specific_internal_energy_j_kg +
            vapor_mass * d_vapor_internal_energy_d_pressure,
        .d_total_energy_d_hotwell_mass =
            liquid.specific_internal_energy_j_kg +
            d_vapor_mass_d_hotwell_mass *
                vapor.specific_internal_energy_j_kg,
        .d_vapor_volume_d_pressure = hotwell_mass_kg *
            d_liquid_density_d_pressure /
            (liquid.density_kg_m3 * liquid.density_kg_m3),
        .d_vapor_volume_d_hotwell_mass = -1.0 / liquid.density_kg_m3,
        .saturation_temperature_derivative_k_pa =
            vapor.d_temperature_d_pressure +
            vapor.d_temperature_d_enthalpy *
                saturation.d_vapor_enthalpy_d_pressure,
    };
}

struct NoncondensableGasState {
    double mass_kg{};
    double partial_pressure_pa{};
    double total_shell_pressure_pa{};
    double pressure_fraction{};
    double heat_transfer_multiplier{1.0};
    double internal_energy_j{};
    double d_partial_pressure_d_steam_pressure{};
    double d_partial_pressure_d_hotwell_mass{};
    double d_partial_pressure_d_mass{};
    double d_total_pressure_d_steam_pressure{1.0};
    double d_total_pressure_d_hotwell_mass{};
    double d_total_pressure_d_mass{};
    double d_multiplier_d_steam_pressure{};
    double d_multiplier_d_hotwell_mass{};
    double d_multiplier_d_mass{};
    double d_internal_energy_d_steam_pressure{};
    double d_internal_energy_d_mass{};
};

NoncondensableGasState evaluate_noncondensable_gas_state(
    const ShellAndTubeSurfaceCondenserParameters& p,
    const ShellInventory& shell,
    const double saturation_temperature_k,
    const double steam_partial_pressure_pa,
    const double mass_kg) {
    NoncondensableGasState value;
    value.mass_kg = mass_kg;
    value.total_shell_pressure_pa = steam_partial_pressure_pa;
    if (!p.noncondensable_gas.has_value()) {
        return value;
    }
    if (!std::isfinite(mass_kg) || mass_kg < 0.0 ||
        !(shell.vapor_volume_m3 > 0.0)) {
        throw std::invalid_argument(
            "surface-condenser noncondensable-gas state is invalid");
    }
    const double temperature_k = saturation_temperature_k;
    const double volume_m3 = shell.vapor_volume_m3;
    value.partial_pressure_pa = mass_kg *
        dry_air_specific_gas_constant_j_kg_k * temperature_k / volume_m3;
    value.d_partial_pressure_d_steam_pressure = value.partial_pressure_pa *
        (shell.saturation_temperature_derivative_k_pa /
             temperature_k -
         shell.d_vapor_volume_d_pressure / volume_m3);
    value.d_partial_pressure_d_hotwell_mass = -value.partial_pressure_pa *
        shell.d_vapor_volume_d_hotwell_mass / volume_m3;
    value.d_partial_pressure_d_mass =
        dry_air_specific_gas_constant_j_kg_k * temperature_k / volume_m3;
    value.total_shell_pressure_pa = steam_partial_pressure_pa +
        value.partial_pressure_pa;
    value.d_total_pressure_d_steam_pressure = 1.0 +
        value.d_partial_pressure_d_steam_pressure;
    value.d_total_pressure_d_hotwell_mass =
        value.d_partial_pressure_d_hotwell_mass;
    value.d_total_pressure_d_mass = value.d_partial_pressure_d_mass;
    value.pressure_fraction = value.partial_pressure_pa /
        value.total_shell_pressure_pa;

    const auto& gas = *p.noncondensable_gas;
    const double fraction_power = std::pow(
        value.pressure_fraction, gas.heat_transfer_degradation_exponent);
    const double raw_multiplier = 1.0 /
        (1.0 + gas.heat_transfer_degradation_coefficient * fraction_power);
    value.heat_transfer_multiplier = std::max(
        gas.minimum_heat_transfer_multiplier, raw_multiplier);
    if (raw_multiplier > gas.minimum_heat_transfer_multiplier &&
        gas.heat_transfer_degradation_coefficient > 0.0 &&
        value.pressure_fraction > 0.0) {
        const double d_multiplier_d_fraction =
            -gas.heat_transfer_degradation_coefficient *
            gas.heat_transfer_degradation_exponent *
            std::pow(
                value.pressure_fraction,
                gas.heat_transfer_degradation_exponent - 1.0) *
            raw_multiplier * raw_multiplier;
        const auto multiplier_derivative = [&] (
            const double d_partial,
            const double d_total) {
            const double d_fraction =
                (d_partial * value.total_shell_pressure_pa -
                 value.partial_pressure_pa * d_total) /
                (value.total_shell_pressure_pa *
                 value.total_shell_pressure_pa);
            return d_multiplier_d_fraction * d_fraction;
        };
        value.d_multiplier_d_steam_pressure = multiplier_derivative(
            value.d_partial_pressure_d_steam_pressure,
            value.d_total_pressure_d_steam_pressure);
        value.d_multiplier_d_hotwell_mass = multiplier_derivative(
            value.d_partial_pressure_d_hotwell_mass,
            value.d_total_pressure_d_hotwell_mass);
        value.d_multiplier_d_mass = multiplier_derivative(
            value.d_partial_pressure_d_mass,
            value.d_total_pressure_d_mass);
    }
    value.internal_energy_j = mass_kg *
        dry_air_specific_heat_cv_j_kg_k * temperature_k;
    value.d_internal_energy_d_steam_pressure = mass_kg *
        dry_air_specific_heat_cv_j_kg_k *
        shell.saturation_temperature_derivative_k_pa;
    value.d_internal_energy_d_mass =
        dry_air_specific_heat_cv_j_kg_k * temperature_k;
    return value;
}

struct AirRemovalDeviceEvaluation {
    double command{};
    double available_capacity_kg_s{};
    double extraction_mass_flow_kg_s{};
    double d_extraction_d_steam_pressure{};
    double d_extraction_d_hotwell_mass{};
    double d_extraction_d_noncondensable_mass{};
};

AirRemovalDeviceEvaluation evaluate_air_removal_device(
    const ShellAndTubeSurfaceCondenserParameters& p,
    const NoncondensableGasState& gas,
    const double extraction_control) {
    AirRemovalDeviceEvaluation value;
    if (!air_removal_device_enabled(p)) {
        value.extraction_mass_flow_kg_s = extraction_control;
        return value;
    }
    const auto& model = p.noncondensable_gas->air_removal_device;
    const double pressure_ratio = gas.partial_pressure_pa /
        model.reference_noncondensable_partial_pressure_pa;
    const double raw_capacity = model.rated_extraction_mass_flow_kg_s *
        std::pow(std::max(0.0, pressure_ratio),
                 model.capacity_pressure_exponent);
    value.command = extraction_control;
    value.available_capacity_kg_s = std::min(
        p.noncondensable_gas->maximum_extraction_mass_flow_kg_s,
        raw_capacity);
    value.extraction_mass_flow_kg_s =
        value.command * value.available_capacity_kg_s;

    if (raw_capacity > 0.0 &&
        raw_capacity <
            p.noncondensable_gas->maximum_extraction_mass_flow_kg_s &&
        gas.partial_pressure_pa > 0.0) {
        const double d_capacity_d_partial_pressure =
            raw_capacity * model.capacity_pressure_exponent /
            gas.partial_pressure_pa;
        const double factor = value.command *
            d_capacity_d_partial_pressure;
        value.d_extraction_d_steam_pressure =
            factor * gas.d_partial_pressure_d_steam_pressure;
        value.d_extraction_d_hotwell_mass =
            factor * gas.d_partial_pressure_d_hotwell_mass;
        value.d_extraction_d_noncondensable_mass =
            factor * gas.d_partial_pressure_d_mass;
    }
    return value;
}

struct ShellThermodynamicState {
    thermo::SaturationState saturation;
    thermo::PhaseState liquid;
    thermo::PhaseState vapor;
    ShellInventory inventory;
};

ShellThermodynamicState evaluate_shell_thermodynamic_state(
    const ShellAndTubeSurfaceCondenserParameters& p,
    const thermo::PhasePropertyBackend& properties,
    const double pressure_pa,
    const double hotwell_mass_kg) {
    ShellThermodynamicState state;
    state.saturation = properties.evaluate_saturation(pressure_pa);
    state.liquid = properties.evaluate({
        thermo::Phase::liquid, pressure_pa,
        state.saturation.liquid_enthalpy_j_kg});
    state.vapor = properties.evaluate({
        thermo::Phase::vapor, pressure_pa,
        state.saturation.vapor_enthalpy_j_kg});
    state.inventory = evaluate_shell_inventory(
        p, state.saturation, state.liquid, state.vapor, hotwell_mass_kg);
    return state;
}

double evaluate_hotwell_level_m(
    const ShellAndTubeSurfaceCondenserParameters& p,
    const core::ModelState& state,
    const thermo::PhasePropertyBackend& properties) {
    const std::size_t segments = tube_segment_count(p);
    if (state.device_values.size() < p.first_device_value +
            condenser_base_variable_count(p) + 2U * segments) {
        throw std::invalid_argument(
            "surface-condenser measurement state is incomplete");
    }
    const double pressure_pa = state.device_values[shell_pressure_value(p)];
    const double hotwell_mass_kg = state.device_values[hotwell_mass_value(p)];
    const auto saturation = properties.evaluate_saturation(pressure_pa);
    const auto saturated_liquid = properties.evaluate({
        thermo::Phase::liquid, pressure_pa,
        saturation.liquid_enthalpy_j_kg});
    return hotwell_mass_kg /
        (saturated_liquid.density_kg_m3 * p.hotwell_cross_section_area_m2);
}

bool condenser_candidate_state_is_valid(
    const ShellAndTubeSurfaceCondenserParameters& p,
    const core::ModelState& candidate,
    const thermo::PhasePropertyBackend& properties,
    const physics::PhaseChangeHeatTransferReference* steam_side_reference) {
    const std::size_t segments = tube_segment_count(p);
    if (candidate.device_values.size() <
        p.first_device_value + condenser_base_variable_count(p) +
            2U * segments) {
        return false;
    }

    const double steam_partial_pressure =
        candidate.device_values[shell_pressure_value(p)];
    const double hotwell_mass = candidate.device_values[hotwell_mass_value(p)];
    const double steam_flow = candidate.device_values[steam_flow_value(p)];
    const double condensate_flow =
        candidate.device_values[condensate_flow_value(p)];
    const double cooling_flow = candidate.device_values[cooling_flow_value(p)];
    if (!std::isfinite(steam_partial_pressure) ||
        steam_partial_pressure < p.minimum_shell_pressure_pa ||
        steam_partial_pressure > p.maximum_shell_pressure_pa ||
        !std::isfinite(hotwell_mass) || hotwell_mass < 0.0 ||
        !std::isfinite(steam_flow) || steam_flow < 0.0 ||
        steam_flow > p.maximum_steam_mass_flow_kg_s ||
        !std::isfinite(condensate_flow) ||
        condensate_flow < -closed_flow_trial_band_kg_s ||
        condensate_flow > p.maximum_condensate_mass_flow_kg_s ||
        !std::isfinite(cooling_flow) || cooling_flow < 0.0 ||
        cooling_flow > p.maximum_cooling_water_mass_flow_kg_s) {
        return false;
    }

    const ShellThermodynamicState shell = evaluate_shell_thermodynamic_state(
        p, properties, steam_partial_pressure, hotwell_mass);
    const double noncondensable_mass = noncondensable_gas_enabled(p)
        ? candidate.device_values[noncondensable_mass_value(p)]
        : 0.0;
    const auto gas = evaluate_noncondensable_gas_state(
        p, shell.inventory, shell.saturation.temperature_k,
        steam_partial_pressure, noncondensable_mass);
    const double hotwell_level = hotwell_mass /
        (shell.liquid.density_kg_m3 * p.hotwell_cross_section_area_m2);
    if (!std::isfinite(hotwell_level) ||
        hotwell_level < p.minimum_hotwell_level_m ||
        hotwell_level > p.maximum_hotwell_level_m ||
        !(shell.inventory.vapor_mass_kg > 0.0) ||
        gas.total_shell_pressure_pa < p.minimum_shell_pressure_pa ||
        gas.total_shell_pressure_pa > p.maximum_shell_pressure_pa ||
        (p.noncondensable_gas.has_value() &&
         gas.partial_pressure_pa >
             p.noncondensable_gas->maximum_partial_pressure_pa)) {
        return false;
    }

    const auto steam_in =
        two_phase_fluid_endpoint_state(p.exhaust_steam_in, candidate);
    const auto condensate_out =
        two_phase_fluid_endpoint_state(p.condensate_out, candidate);
    const auto cooling_in =
        two_phase_fluid_endpoint_state(p.cooling_water_in, candidate);
    const auto cooling_out =
        two_phase_fluid_endpoint_state(p.cooling_water_out, candidate);
    if ((steam_flow > closed_flow_trial_band_kg_s &&
         evaluate_inlet_mixture(steam_in, properties).vapor_mass_fraction <
             p.minimum_inlet_vapor_mass_fraction) ||
        phase_mass_fraction(condensate_out, properties, thermo::Phase::liquid) <
            p.minimum_liquid_mass_fraction ||
        phase_mass_fraction(cooling_in, properties, thermo::Phase::liquid) <
            p.minimum_liquid_mass_fraction ||
        phase_mass_fraction(cooling_out, properties, thermo::Phase::liquid) <
            p.minimum_liquid_mass_fraction) {
        return false;
    }

    const double cooling_pressure_average =
        0.5 * (cooling_in.pressure_pa + cooling_out.pressure_pa);
    std::array<double, maximum_condenser_tube_segments> wall_temperatures{};
    bool requires_reverse_heat_check = false;
    for (std::size_t segment = 0U; segment < segments; ++segment) {
        const double h_in = segment == 0U
            ? cooling_in.liquid_enthalpy_j_kg
            : candidate.device_values[cooling_enthalpy_value(p, segment - 1U)];
        const double h_out =
            candidate.device_values[cooling_enthalpy_value(p, segment)];
        if (!std::isfinite(h_out) || h_out < 1.0e4 || h_out > 2.0e6) {
            return false;
        }
        static_cast<void>(properties.evaluate({
            thermo::Phase::liquid, cooling_pressure_average,
            0.5 * (h_in + h_out)}));
        const double wall_temperature =
            candidate.device_values[wall_temperature_value(p, segments, segment)];
        if (!std::isfinite(wall_temperature) ||
            wall_temperature < p.minimum_wall_temperature_k ||
            wall_temperature > p.maximum_wall_temperature_k) {
            return false;
        }
        wall_temperatures[segment] = wall_temperature;
        requires_reverse_heat_check = requires_reverse_heat_check ||
            wall_temperature > shell.saturation.temperature_k;
    }

    if (!requires_reverse_heat_check) {
        return true;
    }

    std::array<physics::PhaseChangeHeatTransferEvaluation,
        maximum_condenser_tube_segments> correlations{};
    std::optional<physics::PhaseChangeHeatTransferReference> local_reference;
    if (p.steam_side_correlation.has_value()) {
        if (steam_side_reference == nullptr) {
            local_reference = physics::prepare_phase_change_heat_transfer_reference(
                *p.steam_side_correlation, properties);
            steam_side_reference = &*local_reference;
        }
        physics::evaluate_phase_change_heat_transfer_batch(
            *p.steam_side_correlation,
            *steam_side_reference,
            properties,
            steam_partial_pressure,
            std::span<const double>(wall_temperatures.data(), segments),
            std::span<physics::PhaseChangeHeatTransferEvaluation>(
                correlations.data(), segments));
    }
    double shell_to_wall_heat_w = 0.0;
    for (std::size_t segment = 0U; segment < segments; ++segment) {
        const double multiplier = p.steam_side_correlation.has_value()
            ? correlations[segment].conductance_multiplier
            : 1.0;
        const HeatTransferSurfaceEvaluation surface =
            p.heat_transfer_geometry.has_value()
            ? evaluate_heat_transfer_surface(
                  p.steam_side_conductance_w_k,
                  segments,
                  multiplier,
                  p.heat_transfer_geometry->first_side_area_m2,
                  p.heat_transfer_geometry
                      ->first_side_fouling_resistance_m2_k_w,
                  0.5 * p.heat_transfer_geometry
                      ->wall_thermal_resistance_k_w)
            : HeatTransferSurfaceEvaluation{
                  .effective_segment_conductance_w_k =
                      p.steam_side_conductance_w_k * multiplier /
                      static_cast<double>(segments)};
        shell_to_wall_heat_w += surface.effective_segment_conductance_w_k *
            (shell.saturation.temperature_k - wall_temperatures[segment]);
    }
    return shell_to_wall_heat_w >= -1.0e3;
}

class CompiledShellAndTubeSurfaceCondenserBlock final
    : public solver::CompiledEquationBlock {
public:
    CompiledShellAndTubeSurfaceCondenserBlock(
        ShellAndTubeSurfaceCondenserParameters parameters,
        solver::EquationBlockDescriptor descriptor,
        const solver::EquationBlockLocation location,
        const solver::CscPattern& pattern)
        : parameters_(std::move(parameters)),
          descriptor_(std::move(descriptor)),
          location_(location),
          steam_rows_(endpoint_rows(parameters_.exhaust_steam_in, pattern.layout())),
          condensate_rows_(endpoint_rows(parameters_.condensate_out, pattern.layout())),
          cooling_inlet_rows_(endpoint_rows(
              parameters_.cooling_water_in, pattern.layout())),
          cooling_outlet_rows_(endpoint_rows(
              parameters_.cooling_water_out, pattern.layout())),
          properties_(parameters_.exhaust_steam_in.phase_property_backend != nullptr
                  ? parameters_.exhaust_steam_in.phase_property_backend
                  : thermo::default_water_steam_phase_property_backend()) {
        if (parameters_.steam_side_correlation.has_value()) {
            steam_side_reference_ =
                physics::prepare_phase_change_heat_transfer_reference(
                    *parameters_.steam_side_correlation, *properties_);
        }
        if (parameters_.cooling_water_side_correlation.has_value() &&
            parameters_.cooling_water_side_correlation->heat_transfer_model ==
                physics::SinglePhaseHeatTransferModel::reynolds_prandtl) {
            cooling_water_side_reference_ = reference_transport_state(
                parameters_.cooling_water_in,
                *parameters_.cooling_water_side_correlation);
        }
        if (parameters_.first_device_value != location_.device_value_begin) {
            throw std::logic_error("surface-condenser coordinates are misaligned");
        }
        segment_count_ = tube_segment_count(parameters_);
        equation_count_ = descriptor_.equation_count;
        coordinate_count_ = condenser_external_coordinate_count +
            descriptor_.variables.size();
        columns_[steam_inlet_pressure] = endpoint_pressure_column(
            parameters_.exhaust_steam_in, pattern.layout());
        columns_[steam_inlet_void_fraction] = endpoint_void_fraction_column(
            parameters_.exhaust_steam_in, pattern.layout());
        columns_[steam_inlet_vapor_enthalpy] = endpoint_enthalpy_column(
            parameters_.exhaust_steam_in, pattern.layout(), thermo::Phase::vapor);
        columns_[steam_inlet_liquid_enthalpy] = endpoint_enthalpy_column(
            parameters_.exhaust_steam_in, pattern.layout(), thermo::Phase::liquid);
        columns_[condensate_outlet_pressure] = endpoint_pressure_column(
            parameters_.condensate_out, pattern.layout());
        columns_[cooling_inlet_pressure] = endpoint_pressure_column(
            parameters_.cooling_water_in, pattern.layout());
        columns_[cooling_inlet_enthalpy] = endpoint_enthalpy_column(
            parameters_.cooling_water_in, pattern.layout(), thermo::Phase::liquid);
        columns_[cooling_outlet_pressure] = endpoint_pressure_column(
            parameters_.cooling_water_out, pattern.layout());
        for (std::size_t index = condenser_external_coordinate_count;
             index < coordinate_count_; ++index) {
            columns_[index] = location_.global_variable_begin +
                index - condenser_external_coordinate_count;
        }
        for_each_condenser_local_dependency(
            segment_count_,
            parameters_.cooling_water_side_correlation.has_value(),
            noncondensable_gas_enabled(parameters_),
            air_removal_device_enabled(parameters_),
            [&](const std::size_t row, const std::size_t column) {
                local_slots_[row * maximum_condenser_coordinates + column] =
                    required_slot(
                        pattern, location_.global_equation_begin + row,
                        columns_[column]);
            });
        for (std::size_t coordinate = 0U;
             coordinate < steam_inlet_coordinate_count; ++coordinate) {
            steam_vapor_mass_slots_[coordinate] = required_slot(
                pattern, steam_rows_[0], columns_[coordinate]);
            steam_liquid_mass_slots_[coordinate] = required_slot(
                pattern, steam_rows_[1], columns_[coordinate]);
            steam_vapor_energy_slots_[coordinate] = required_slot(
                pattern, steam_rows_[2], columns_[coordinate]);
            steam_liquid_energy_slots_[coordinate] = required_slot(
                pattern, steam_rows_[3], columns_[coordinate]);
        }
        steam_vapor_mass_slots_[steam_inlet_coordinate_count] = required_slot(
            pattern, steam_rows_[0], columns_[steam_flow_coordinate()]);
        steam_liquid_mass_slots_[steam_inlet_coordinate_count] = required_slot(
            pattern, steam_rows_[1], columns_[steam_flow_coordinate()]);
        steam_vapor_energy_slots_[steam_inlet_coordinate_count] = required_slot(
            pattern, steam_rows_[2], columns_[steam_flow_coordinate()]);
        steam_liquid_energy_slots_[steam_inlet_coordinate_count] = required_slot(
            pattern, steam_rows_[3], columns_[steam_flow_coordinate()]);
        condensate_mass_slot_ = required_slot(
            pattern, condensate_rows_[1],
            columns_[condensate_flow_coordinate()]);
        condensate_energy_slots_[0] = required_slot(
            pattern, condensate_rows_[3], columns_[shell_pressure_coordinate()]);
        condensate_energy_slots_[1] = required_slot(
            pattern, condensate_rows_[3],
            columns_[condensate_flow_coordinate()]);
        cooling_inlet_mass_slot_ = required_slot(
            pattern, cooling_inlet_rows_[1], columns_[cooling_flow_coordinate()]);
        cooling_inlet_energy_slots_[0] = required_slot(
            pattern, cooling_inlet_rows_[3], columns_[cooling_inlet_enthalpy]);
        cooling_inlet_energy_slots_[1] = required_slot(
            pattern, cooling_inlet_rows_[3], columns_[cooling_flow_coordinate()]);
        cooling_outlet_mass_slot_ = required_slot(
            pattern, cooling_outlet_rows_[1], columns_[cooling_flow_coordinate()]);
        cooling_outlet_energy_slots_[0] = required_slot(
            pattern, cooling_outlet_rows_[3], columns_[cooling_flow_coordinate()]);
        cooling_outlet_energy_slots_[1] = required_slot(
            pattern, cooling_outlet_rows_[3],
            columns_[cooling_enthalpy_coordinate(
                segment_count_ - 1U,
                noncondensable_gas_enabled(parameters_))]);
    }

    [[nodiscard]] const solver::EquationBlockDescriptor& descriptor()
        const noexcept override { return descriptor_; }
    [[nodiscard]] solver::EquationBlockLocation location()
        const noexcept override { return location_; }

    void initialize_inputs(
        const core::ModelState& initial,
        const std::span<double> inputs) const override {
        const bool gas_enabled = noncondensable_gas_enabled(parameters_);
        const std::size_t expected_inputs = gas_enabled
            ? (prescribed_air_removal_input_enabled(parameters_) ? 2U : 1U)
            : 0U;
        if (inputs.size() != expected_inputs) {
            throw std::invalid_argument(
                "surface-condenser input shape is invalid");
        }
        if (gas_enabled) {
            inputs[0] = parameters_.noncondensable_gas
                ->default_ingress_mass_flow_kg_s;
            if (prescribed_air_removal_input_enabled(parameters_)) {
                inputs[1] = air_removal_device_enabled(parameters_)
                    ? parameters_.noncondensable_gas->air_removal_device
                          .default_command
                    : parameters_.noncondensable_gas
                          ->default_extraction_mass_flow_kg_s;
            }
        }
        static_cast<void>(evaluate_shell_and_tube_surface_condenser(
            parameters_, initial, initial, 0.02,
            steam_side_reference_.has_value()
                ? &*steam_side_reference_
                : nullptr,
            cooling_water_side_reference_.has_value()
                ? &*cooling_water_side_reference_
                : nullptr,
            gas_enabled ? inputs[0] : 0.0,
            prescribed_air_removal_input_enabled(parameters_)
                ? inputs[1]
                : 0.0));
    }

    [[nodiscard]] bool input_is_valid(
        const std::size_t input, const double value) const noexcept override {
        if (!noncondensable_gas_enabled(parameters_) ||
            !std::isfinite(value)) {
            return false;
        }
        if (input == 0U) {
            return value >= 0.0 && value <= parameters_.noncondensable_gas
                ->maximum_ingress_mass_flow_kg_s;
        }
        return input == 1U && value >= 0.0 &&
            value <= (air_removal_device_enabled(parameters_)
                ? 1.0
                : parameters_.noncondensable_gas
                      ->maximum_extraction_mass_flow_kg_s);
    }

    void update_scales(
        const core::ModelState&,
        const double step_s,
        const std::span<double> row_scales,
        const std::span<double> column_scales) const override {
        if (!std::isfinite(step_s) || step_s <= 0.0 ||
            row_scales.size() < location_.global_equation_begin + equation_count_ ||
            column_scales.size() < location_.global_variable_begin +
                descriptor_.variables.size()) {
            throw std::invalid_argument("surface-condenser scale context is invalid");
        }
        const double mass_scale = std::max({
            1.0, parameters_.maximum_steam_mass_flow_kg_s,
            parameters_.maximum_condensate_mass_flow_kg_s});
        const double transport_power_scale = std::max({
            1.0, parameters_.maximum_steam_mass_flow_kg_s * 3.0e6,
            parameters_.maximum_cooling_water_mass_flow_kg_s * 1.0e6});
        const double wall_storage_power_scale = std::max(
            transport_power_scale,
            parameters_.tube_wall_heat_capacity_j_k *
                parameters_.nominal_wall_temperature_k / step_s);
        row_scales[location_.global_equation_begin] =
            parameters_.design_steam_pressure_drop_pa;
        row_scales[location_.global_equation_begin + 1U] =
            parameters_.design_condensate_pressure_drop_pa;
        row_scales[location_.global_equation_begin + 2U] =
            parameters_.design_cooling_water_pressure_drop_pa;
        row_scales[location_.global_equation_begin + 3U] = mass_scale;
        row_scales[location_.global_equation_begin + 4U] =
            transport_power_scale;
        const std::size_t cooling_row_end = 5U + segment_count_;
        const std::size_t thermal_row_end = cooling_row_end + segment_count_;
        for (std::size_t row = 5U; row < cooling_row_end; ++row) {
            row_scales[location_.global_equation_begin + row] =
                transport_power_scale;
        }
        for (std::size_t row = cooling_row_end; row < thermal_row_end; ++row) {
            row_scales[location_.global_equation_begin + row] =
                wall_storage_power_scale;
        }
        if (noncondensable_gas_enabled(parameters_)) {
            row_scales[location_.global_equation_begin + thermal_row_end] =
                std::max({
                    1.0e-6,
                    parameters_.noncondensable_gas
                        ->maximum_ingress_mass_flow_kg_s,
                    parameters_.noncondensable_gas
                        ->maximum_extraction_mass_flow_kg_s});
        }
        for (std::size_t index = 0U; index < descriptor_.variables.size(); ++index) {
            column_scales[location_.global_variable_begin + index] =
                descriptor_.variables[index].nominal_scale;
        }
    }

    void accumulate_flow_local_loss(
        const core::ModelState&, const std::span<double>) const override {}

    void assemble(
        const solver::EquationBlockAssemblyContext& context,
        solver::SparseSystem& system) const override {
        const bool gas_enabled = noncondensable_gas_enabled(parameters_);
        const std::size_t expected_inputs = gas_enabled
            ? (prescribed_air_removal_input_enabled(parameters_) ? 2U : 1U)
            : 0U;
        if (context.inputs.size() != expected_inputs ||
            (gas_enabled && !input_is_valid(0U, context.inputs[0])) ||
            (expected_inputs == 2U &&
             !input_is_valid(1U, context.inputs[1]))) {
            throw std::invalid_argument(
                "surface condenser received an invalid input shape");
        }
        auto value = [&]() {
            if ((!gas_enabled || parameters_.external_air_removal_connected) &&
                validated_step_evaluation_.has_value()) {
                auto retained = std::move(*validated_step_evaluation_);
                validated_step_evaluation_.reset();
                if (parameters_.external_air_removal_connected) {
                    const double ingress_mass_flow_kg_s = context.inputs[0];
                    const double ingress_energy_flow_w =
                        ingress_mass_flow_kg_s *
                        dry_air_specific_heat_cp_j_kg_k *
                        parameters_.noncondensable_gas->ingress_temperature_k;
                    retained.noncondensable_ingress_mass_flow_kg_s =
                        ingress_mass_flow_kg_s;
                    retained.residuals[4U] -= ingress_energy_flow_w;
                    retained.shell_energy_balance_residual_w -=
                        ingress_energy_flow_w;
                    const std::size_t gas_row =
                        5U + 2U * retained.tube_segment_count;
                    retained.residuals[gas_row] -= ingress_mass_flow_kg_s;
                    retained.noncondensable_mass_balance_residual_kg_s -=
                        ingress_mass_flow_kg_s;
                }
                return retained;
            }
            return evaluate_shell_and_tube_surface_condenser(
                parameters_,
                context.previous,
                context.candidate,
                context.step_s,
                steam_side_reference_.has_value()
                    ? &*steam_side_reference_
                    : nullptr,
                cooling_water_side_reference_.has_value()
                    ? &*cooling_water_side_reference_
                    : nullptr,
                gas_enabled ? context.inputs[0] : 0.0,
                prescribed_air_removal_input_enabled(parameters_)
                    ? context.inputs[1]
                    : 0.0);
        }();
        for (std::size_t row = 0U; row < equation_count_; ++row) {
            system.add_residual(
                location_.global_equation_begin + row, value.residuals[row]);
        }
        for_each_condenser_local_dependency(
            segment_count_,
            parameters_.cooling_water_side_correlation.has_value(),
            noncondensable_gas_enabled(parameters_),
            air_removal_device_enabled(parameters_),
            [&](const std::size_t row, const std::size_t column) {
                system.add_jacobian(
                    local_slots_[row * maximum_condenser_coordinates + column],
                    value.jacobian[
                        row * maximum_condenser_coordinates + column]);
            });

        const double steam_flow = value.steam_mass_flow_kg_s;
        const double quality = value.inlet_vapor_mass_fraction;
        const double vapor_h = value.inlet_steam_vapor_enthalpy_j_kg;
        const double liquid_h = value.inlet_steam_liquid_enthalpy_j_kg;
        system.add_residual(steam_rows_[0], steam_flow * quality);
        system.add_residual(steam_rows_[1], steam_flow * (1.0 - quality));
        system.add_residual(
            steam_rows_[2], steam_flow * quality * vapor_h);
        system.add_residual(
            steam_rows_[3], steam_flow * (1.0 - quality) * liquid_h);
        for (std::size_t coordinate = 0U;
             coordinate < steam_inlet_coordinate_count; ++coordinate) {
            const double d_quality =
                value.d_inlet_vapor_mass_fraction[coordinate];
            system.add_jacobian(
                steam_vapor_mass_slots_[coordinate], steam_flow * d_quality);
            system.add_jacobian(
                steam_liquid_mass_slots_[coordinate], -steam_flow * d_quality);
            system.add_jacobian(
                steam_vapor_energy_slots_[coordinate],
                steam_flow * (d_quality * vapor_h +
                    quality *
                        value.d_inlet_steam_vapor_enthalpy[coordinate]));
            system.add_jacobian(
                steam_liquid_energy_slots_[coordinate],
                steam_flow * (-d_quality * liquid_h +
                    (1.0 - quality) *
                        value.d_inlet_steam_liquid_enthalpy[coordinate]));
        }
        system.add_jacobian(
            steam_vapor_mass_slots_[steam_inlet_coordinate_count], quality);
        system.add_jacobian(
            steam_liquid_mass_slots_[steam_inlet_coordinate_count],
            1.0 - quality);
        system.add_jacobian(
            steam_vapor_energy_slots_[steam_inlet_coordinate_count],
            quality * vapor_h);
        system.add_jacobian(
            steam_liquid_energy_slots_[steam_inlet_coordinate_count],
            (1.0 - quality) * liquid_h);

        const double condensate_h = value.condensate_enthalpy_j_kg;
        system.add_residual(
            condensate_rows_[1], -value.condensate_mass_flow_kg_s);
        system.add_residual(
            condensate_rows_[3],
            -value.condensate_mass_flow_kg_s * condensate_h);
        system.add_jacobian(condensate_mass_slot_, -1.0);
        system.add_jacobian(
            condensate_energy_slots_[0],
            -value.condensate_mass_flow_kg_s *
                value.d_condensate_enthalpy_d_shell_pressure);
        system.add_jacobian(condensate_energy_slots_[1], -condensate_h);

        const double cooling_inlet_h = value.cooling_water_inlet_enthalpy_j_kg;
        const double cooling_outlet_h = value.cooling_water_outlet_enthalpy_j_kg;
        system.add_residual(
            cooling_inlet_rows_[1], value.cooling_water_mass_flow_kg_s);
        system.add_residual(
            cooling_inlet_rows_[3],
            value.cooling_water_mass_flow_kg_s * cooling_inlet_h);
        system.add_residual(
            cooling_outlet_rows_[1], -value.cooling_water_mass_flow_kg_s);
        system.add_residual(
            cooling_outlet_rows_[3],
            -value.cooling_water_mass_flow_kg_s * cooling_outlet_h);
        system.add_jacobian(cooling_inlet_mass_slot_, 1.0);
        system.add_jacobian(
            cooling_inlet_energy_slots_[0], value.cooling_water_mass_flow_kg_s);
        system.add_jacobian(cooling_inlet_energy_slots_[1], cooling_inlet_h);
        system.add_jacobian(cooling_outlet_mass_slot_, -1.0);
        system.add_jacobian(cooling_outlet_energy_slots_[0], -cooling_outlet_h);
        system.add_jacobian(
            cooling_outlet_energy_slots_[1], -value.cooling_water_mass_flow_kg_s);
    }

    [[nodiscard]] bool state_is_valid(
        const core::ModelState& candidate) const noexcept override {
        try {
            return condenser_candidate_state_is_valid(
                parameters_,
                candidate,
                *properties_,
                steam_side_reference_.has_value()
                    ? &*steam_side_reference_
                    : nullptr);
        } catch (...) {
            return false;
        }
    }

    [[nodiscard]] bool state_is_valid_for_step(
        const core::ModelState& previous,
        const core::ModelState& candidate,
        const double step_s) const noexcept override {
        discard_step_validation_cache();
        try {
            const auto value = evaluate_shell_and_tube_surface_condenser(
                parameters_,
                previous,
                candidate,
                step_s,
                steam_side_reference_.has_value()
                    ? &*steam_side_reference_
                    : nullptr,
                cooling_water_side_reference_.has_value()
                    ? &*cooling_water_side_reference_
                    : nullptr);
            const auto condensate = two_phase_fluid_endpoint_state(
                parameters_.condensate_out, candidate);
            const auto cooling_in = two_phase_fluid_endpoint_state(
                parameters_.cooling_water_in, candidate);
            const auto cooling_out = two_phase_fluid_endpoint_state(
                parameters_.cooling_water_out, candidate);
            const bool valid =
                value.shell_pressure_pa >= parameters_.minimum_shell_pressure_pa &&
                value.shell_pressure_pa <= parameters_.maximum_shell_pressure_pa &&
                value.hotwell_level_m >= parameters_.minimum_hotwell_level_m &&
                value.hotwell_level_m <= parameters_.maximum_hotwell_level_m &&
                value.shell_vapor_mass_kg > 0.0 &&
                value.steam_mass_flow_kg_s >= 0.0 &&
                value.steam_mass_flow_kg_s <=
                    parameters_.maximum_steam_mass_flow_kg_s &&
                value.condensate_mass_flow_kg_s >=
                    -closed_flow_trial_band_kg_s &&
                value.condensate_mass_flow_kg_s <=
                    parameters_.maximum_condensate_mass_flow_kg_s &&
                value.cooling_water_mass_flow_kg_s >= 0.0 &&
                value.cooling_water_mass_flow_kg_s <=
                    parameters_.maximum_cooling_water_mass_flow_kg_s &&
                value.minimum_wall_temperature_k >=
                    parameters_.minimum_wall_temperature_k &&
                value.maximum_wall_temperature_k <=
                    parameters_.maximum_wall_temperature_k &&
                value.shell_to_wall_heat_w >= -1.0e3 &&
                (value.steam_mass_flow_kg_s <= closed_flow_trial_band_kg_s ||
                 value.inlet_vapor_mass_fraction >=
                     parameters_.minimum_inlet_vapor_mass_fraction) &&
                phase_mass_fraction(
                    condensate, *properties_, thermo::Phase::liquid) >=
                    parameters_.minimum_liquid_mass_fraction &&
                phase_mass_fraction(
                    cooling_in, *properties_, thermo::Phase::liquid) >=
                    parameters_.minimum_liquid_mass_fraction &&
                phase_mass_fraction(
                    cooling_out, *properties_, thermo::Phase::liquid) >=
                    parameters_.minimum_liquid_mass_fraction;
            if (valid) {
                validated_step_evaluation_ = value;
            }
            return valid;
        } catch (...) {
            return false;
        }
    }

    [[nodiscard]] std::string state_validation_detail(
        const core::ModelState& candidate) const override {
        // Failure-only context: do not retain additional data or change the
        // accepted-state predicate. In particular, an adverse head is not a
        // check valve condition and is not evidence about the converged state.
        const auto& p = parameters_;
        if (candidate.device_values.size() <= condensate_flow_value(p)) {
            return {};
        }
        const double flow = candidate.device_values[condensate_flow_value(p)];
        if (!std::isfinite(flow) || flow > closed_flow_trial_band_kg_s) {
            return {};
        }
        try {
            const double steam_pressure =
                candidate.device_values[shell_pressure_value(p)];
            const double hotwell_mass =
                candidate.device_values[hotwell_mass_value(p)];
            const auto shell = evaluate_shell_thermodynamic_state(
                p, *properties_, steam_pressure, hotwell_mass);
            const auto gas = evaluate_noncondensable_gas_state(
                p, shell.inventory, shell.saturation.temperature_k,
                steam_pressure, noncondensable_gas_enabled(p)
                    ? candidate.device_values.at(noncondensable_mass_value(p))
                    : 0.0);
            const double outlet_pressure = two_phase_fluid_endpoint_state(
                p.condensate_out, candidate).pressure_pa;
            const double head = gas.total_shell_pressure_pa +
                gravity_m_s2 * hotwell_mass / p.hotwell_cross_section_area_m2 -
                outlet_pressure;
            const double resistance = p.design_condensate_pressure_drop_pa /
                (p.design_condensate_mass_flow_kg_s *
                 p.design_condensate_mass_flow_kg_s);
            std::ostringstream detail;
            detail.precision(17);
            detail << "context=condensate_forward_flow_boundary"
                   << " condensate_mass_flow_kg_s=" << flow
                   << " available_pressure_head_pa=" << head
                   << " pressure_drop_residual_pa=" << head - resistance * flow * flow
                   << " d_pressure_residual_d_mass_flow=" << -2.0 * resistance * flow
                   << " negative_trial_band_kg_s=" << closed_flow_trial_band_kg_s
                   << " physical_flow_scope=forward_only"
                   << " diagnostic_scope=failed_trial_not_converged_state";
            return detail.str();
        } catch (...) {
            // The original state validator and bounded-variable diagnostic
            // remain authoritative when thermodynamic context is unavailable.
            return {};
        }
    }

    void discard_step_validation_cache() const noexcept override {
        validated_step_evaluation_.reset();
    }

private:
    static std::size_t required_slot(
        const solver::CscPattern& pattern,
        const std::size_t row,
        const std::size_t column) {
        const std::optional<std::size_t> slot = pattern.find_slot(row, column);
        if (!slot.has_value()) {
            throw std::logic_error(
                "surface-condenser sparse entry was not declared");
        }
        return *slot;
    }

    ShellAndTubeSurfaceCondenserParameters parameters_;
    solver::EquationBlockDescriptor descriptor_;
    solver::EquationBlockLocation location_{};
    std::size_t segment_count_{};
    std::size_t equation_count_{};
    std::size_t coordinate_count_{};
    std::array<std::size_t, maximum_condenser_coordinates> columns_{};
    std::array<std::size_t,
        maximum_condenser_equations * maximum_condenser_coordinates>
        local_slots_{};
    std::array<std::size_t, 4U> steam_rows_{};
    std::array<std::size_t, 4U> condensate_rows_{};
    std::array<std::size_t, 4U> cooling_inlet_rows_{};
    std::array<std::size_t, 4U> cooling_outlet_rows_{};
    mutable std::optional<ShellAndTubeSurfaceCondenserEvaluation>
        validated_step_evaluation_;
    std::array<std::size_t, steam_inlet_coordinate_count + 1U>
        steam_vapor_mass_slots_{};
    std::array<std::size_t, steam_inlet_coordinate_count + 1U>
        steam_liquid_mass_slots_{};
    std::array<std::size_t, steam_inlet_coordinate_count + 1U>
        steam_vapor_energy_slots_{};
    std::array<std::size_t, steam_inlet_coordinate_count + 1U>
        steam_liquid_energy_slots_{};
    std::size_t condensate_mass_slot_{};
    std::array<std::size_t, 2U> condensate_energy_slots_{};
    std::size_t cooling_inlet_mass_slot_{};
    std::array<std::size_t, 2U> cooling_inlet_energy_slots_{};
    std::size_t cooling_outlet_mass_slot_{};
    std::array<std::size_t, 2U> cooling_outlet_energy_slots_{};
    std::shared_ptr<const thermo::PhasePropertyBackend> properties_;
    std::optional<physics::PhaseChangeHeatTransferReference>
        steam_side_reference_;
    std::optional<physics::SinglePhaseTransportState>
        cooling_water_side_reference_;
};

}  // namespace

CondenserAirRemovalSuctionState
evaluate_condenser_air_removal_suction_state(
    const ShellAndTubeSurfaceCondenserParameters& p,
    const core::ModelState& candidate) {
    validate_parameters(p);
    if (!p.noncondensable_gas.has_value()) {
        throw std::invalid_argument(
            "condenser air-removal suction requires the noncondensable-gas "
            "model");
    }
    const std::size_t required_values = p.first_device_value +
        condenser_base_variable_count(p) + 2U * tube_segment_count(p);
    if (candidate.device_values.size() < required_values) {
        throw std::invalid_argument(
            "condenser air-removal suction state shape is invalid");
    }
    const auto properties = p.exhaust_steam_in.phase_property_backend != nullptr
        ? p.exhaust_steam_in.phase_property_backend
        : thermo::default_water_steam_phase_property_backend();
    const double steam_pressure =
        candidate.device_values[shell_pressure_value(p)];
    const double hotwell_mass =
        candidate.device_values[hotwell_mass_value(p)];
    const double gas_mass =
        candidate.device_values[noncondensable_mass_value(p)];
    const ShellThermodynamicState shell_state =
        evaluate_shell_thermodynamic_state(
            p, *properties, steam_pressure, hotwell_mass);
    const NoncondensableGasState gas = evaluate_noncondensable_gas_state(
        p, shell_state.inventory, shell_state.saturation.temperature_k,
        steam_pressure, gas_mass);
    return {
        .noncondensable_partial_pressure_pa = gas.partial_pressure_pa,
        .saturation_temperature_k = shell_state.saturation.temperature_k,
        .saturated_liquid_enthalpy_j_kg =
            shell_state.saturation.liquid_enthalpy_j_kg,
        .d_partial_pressure_d_steam_pressure =
            gas.d_partial_pressure_d_steam_pressure,
        .d_partial_pressure_d_hotwell_mass =
            gas.d_partial_pressure_d_hotwell_mass,
        .d_partial_pressure_d_noncondensable_mass =
            gas.d_partial_pressure_d_mass,
        .d_saturation_temperature_d_steam_pressure =
            shell_state.inventory.saturation_temperature_derivative_k_pa,
        .d_saturated_liquid_enthalpy_d_steam_pressure =
            shell_state.saturation.d_liquid_enthalpy_d_pressure,
    };
}

ShellAndTubeSurfaceCondenserEvaluation
evaluate_shell_and_tube_surface_condenser(
    const ShellAndTubeSurfaceCondenserParameters& p,
    const core::ModelState& previous,
    const core::ModelState& candidate,
    const double step_s,
    const physics::PhaseChangeHeatTransferReference*
        steam_side_reference,
    const physics::SinglePhaseTransportState*
        cooling_water_side_reference,
    const double noncondensable_ingress_mass_flow_kg_s,
    const double noncondensable_extraction_mass_flow_kg_s) {
    validate_parameters(p, steam_side_reference == nullptr);
    const std::size_t segments = tube_segment_count(p);
    const std::size_t required_values = p.first_device_value +
        condenser_base_variable_count(p) + 2U * segments;
    if (!std::isfinite(step_s) || step_s <= 0.0 ||
        previous.device_values.size() < required_values ||
        candidate.device_values.size() < required_values ||
        !std::isfinite(noncondensable_ingress_mass_flow_kg_s) ||
        !std::isfinite(noncondensable_extraction_mass_flow_kg_s) ||
        noncondensable_ingress_mass_flow_kg_s < 0.0 ||
        noncondensable_extraction_mass_flow_kg_s < 0.0 ||
        (!p.noncondensable_gas.has_value() &&
         (noncondensable_ingress_mass_flow_kg_s != 0.0 ||
          noncondensable_extraction_mass_flow_kg_s != 0.0)) ||
        (p.noncondensable_gas.has_value() &&
         (noncondensable_ingress_mass_flow_kg_s >
              p.noncondensable_gas->maximum_ingress_mass_flow_kg_s ||
          (p.noncondensable_gas->air_removal_device.model ==
                   CondenserAirRemovalModel::none &&
           noncondensable_extraction_mass_flow_kg_s != 0.0) ||
          (air_removal_device_enabled(p)
               ? noncondensable_extraction_mass_flow_kg_s > 1.0
               : noncondensable_extraction_mass_flow_kg_s >
                     p.noncondensable_gas
                         ->maximum_extraction_mass_flow_kg_s)))) {
        throw std::invalid_argument("surface-condenser evaluation context is invalid");
    }

    const auto properties = p.exhaust_steam_in.phase_property_backend != nullptr
        ? p.exhaust_steam_in.phase_property_backend
        : thermo::default_water_steam_phase_property_backend();
    std::optional<physics::PhaseChangeHeatTransferReference>
        local_steam_side_reference;
    if (p.steam_side_correlation.has_value() &&
        steam_side_reference == nullptr) {
        local_steam_side_reference =
            physics::prepare_phase_change_heat_transfer_reference(
                *p.steam_side_correlation, *properties);
        steam_side_reference = &*local_steam_side_reference;
    }
    std::optional<physics::SinglePhaseTransportState>
        local_cooling_water_side_reference;
    if (p.cooling_water_side_correlation.has_value() &&
        p.cooling_water_side_correlation->heat_transfer_model ==
            physics::SinglePhaseHeatTransferModel::reynolds_prandtl &&
        cooling_water_side_reference == nullptr) {
        local_cooling_water_side_reference = reference_transport_state(
            p.cooling_water_in,
            *p.cooling_water_side_correlation);
        cooling_water_side_reference =
            &*local_cooling_water_side_reference;
    }
    const auto steam_in = two_phase_fluid_endpoint_state(p.exhaust_steam_in, candidate);
    const auto condensate_out = two_phase_fluid_endpoint_state(p.condensate_out, candidate);
    const auto cooling_in = two_phase_fluid_endpoint_state(p.cooling_water_in, candidate);
    const auto cooling_out = two_phase_fluid_endpoint_state(p.cooling_water_out, candidate);
    const double shell_pressure = candidate.device_values[shell_pressure_value(p)];
    const double previous_shell_pressure =
        previous.device_values[shell_pressure_value(p)];
    const double hotwell_mass = candidate.device_values[hotwell_mass_value(p)];
    const double previous_hotwell_mass =
        previous.device_values[hotwell_mass_value(p)];
    const double steam_flow = candidate.device_values[steam_flow_value(p)];
    const double condensate_flow = candidate.device_values[condensate_flow_value(p)];
    const double cooling_flow = candidate.device_values[cooling_flow_value(p)];
    const double noncondensable_mass = noncondensable_gas_enabled(p)
        ? candidate.device_values[noncondensable_mass_value(p)]
        : 0.0;
    const double previous_noncondensable_mass = noncondensable_gas_enabled(p)
        ? previous.device_values[noncondensable_mass_value(p)]
        : 0.0;
    const InletMixture inlet_mixture =
        evaluate_inlet_mixture(steam_in, *properties);
    const ShellThermodynamicState shell_state =
        evaluate_shell_thermodynamic_state(
            p, *properties, shell_pressure, hotwell_mass);
    const ShellThermodynamicState previous_shell_state =
        evaluate_shell_thermodynamic_state(
            p, *properties, previous_shell_pressure, previous_hotwell_mass);
    const auto& saturation = shell_state.saturation;
    const auto& saturated_liquid = shell_state.liquid;
    const auto& shell = shell_state.inventory;
    const auto& previous_shell = previous_shell_state.inventory;
    const auto gas = evaluate_noncondensable_gas_state(
        p, shell, saturation.temperature_k, shell_pressure,
        noncondensable_mass);
    const auto previous_gas = evaluate_noncondensable_gas_state(
        p, previous_shell, previous_shell_state.saturation.temperature_k,
        previous_shell_pressure, previous_noncondensable_mass);
    const auto air_removal = evaluate_air_removal_device(
        p, gas, noncondensable_extraction_mass_flow_kg_s);
    const double actual_extraction_mass_flow_kg_s =
        air_removal.extraction_mass_flow_kg_s;

    ShellAndTubeSurfaceCondenserEvaluation value;
    value.tube_pass_count = p.tube_pass_count;
    value.segments_per_pass = p.segments_per_pass;
    value.tube_segment_count = segments;
    value.equation_count = 5U + 2U * segments +
        optional_noncondensable_count(noncondensable_gas_enabled(p));
    value.coordinate_count = condenser_external_coordinate_count +
        value.equation_count;
    value.shell_pressure_pa = gas.total_shell_pressure_pa;
    value.steam_partial_pressure_pa = shell_pressure;
    value.noncondensable_partial_pressure_pa = gas.partial_pressure_pa;
    value.noncondensable_gas_mass_kg = gas.mass_kg;
    value.noncondensable_pressure_fraction = gas.pressure_fraction;
    value.noncondensable_heat_transfer_multiplier =
        gas.heat_transfer_multiplier;
    value.noncondensable_ingress_mass_flow_kg_s =
        noncondensable_ingress_mass_flow_kg_s;
    value.noncondensable_extraction_mass_flow_kg_s =
        actual_extraction_mass_flow_kg_s;
    value.air_removal_command = air_removal.command;
    value.air_removal_available_capacity_kg_s =
        air_removal.available_capacity_kg_s;
    value.saturation_temperature_k = saturation.temperature_k;
    value.hotwell_liquid_mass_kg = hotwell_mass;
    value.hotwell_level_m = hotwell_mass /
        (saturated_liquid.density_kg_m3 * p.hotwell_cross_section_area_m2);
    value.shell_vapor_mass_kg = shell.vapor_mass_kg;
    value.steam_mass_flow_kg_s = steam_flow;
    value.condensate_mass_flow_kg_s = condensate_flow;
    value.cooling_water_mass_flow_kg_s = cooling_flow;
    value.steam_pressure_drop_pa =
        steam_in.pressure_pa - gas.total_shell_pressure_pa;
    value.condensate_pressure_drop_pa = gas.total_shell_pressure_pa +
        gravity_m_s2 * hotwell_mass / p.hotwell_cross_section_area_m2 -
        condensate_out.pressure_pa;
    value.cooling_water_pressure_drop_pa =
        cooling_in.pressure_pa - cooling_out.pressure_pa;
    value.inlet_steam_enthalpy_j_kg = inlet_mixture.enthalpy_j_kg;
    value.inlet_steam_vapor_enthalpy_j_kg =
        inlet_mixture.vapor_transport_enthalpy_j_kg;
    value.inlet_steam_liquid_enthalpy_j_kg =
        inlet_mixture.liquid_transport_enthalpy_j_kg;
    value.inlet_vapor_mass_fraction = inlet_mixture.vapor_mass_fraction;
    value.d_inlet_vapor_mass_fraction =
        inlet_mixture.d_vapor_mass_fraction;
    value.d_inlet_steam_vapor_enthalpy =
        inlet_mixture.d_vapor_transport_enthalpy;
    value.d_inlet_steam_liquid_enthalpy =
        inlet_mixture.d_liquid_transport_enthalpy;
    value.condensate_enthalpy_j_kg = saturation.liquid_enthalpy_j_kg;
    value.d_condensate_enthalpy_d_shell_pressure =
        saturation.d_liquid_enthalpy_d_pressure;
    value.cooling_water_inlet_enthalpy_j_kg =
        cooling_in.liquid_enthalpy_j_kg;
    value.minimum_wall_temperature_k = std::numeric_limits<double>::infinity();
    value.maximum_wall_temperature_k =
        -std::numeric_limits<double>::infinity();
    value.minimum_steam_side_heat_transfer_multiplier =
        std::numeric_limits<double>::infinity();
    value.maximum_steam_side_heat_transfer_multiplier =
        -std::numeric_limits<double>::infinity();
    value.minimum_cooling_water_side_heat_transfer_multiplier =
        std::numeric_limits<double>::infinity();
    value.maximum_cooling_water_side_heat_transfer_multiplier =
        -std::numeric_limits<double>::infinity();

    value.residuals[0] = steam_in.pressure_pa -
        gas.total_shell_pressure_pa -
        p.design_steam_pressure_drop_pa *
            std::pow(steam_flow / p.design_steam_mass_flow_kg_s, 2.0);
    add_jacobian(value, 0U, steam_inlet_pressure, 1.0);
    add_jacobian(
        value, 0U, shell_pressure_coordinate(),
        -gas.d_total_pressure_d_steam_pressure);
    if (noncondensable_gas_enabled(p)) {
        add_jacobian(
            value, 0U, hotwell_mass_coordinate(),
            -gas.d_total_pressure_d_hotwell_mass);
        add_jacobian(
            value, 0U, noncondensable_mass_coordinate(),
            -gas.d_total_pressure_d_mass);
    }
    add_jacobian(
        value, 0U, steam_flow_coordinate(),
        -2.0 * p.design_steam_pressure_drop_pa * steam_flow /
            (p.design_steam_mass_flow_kg_s * p.design_steam_mass_flow_kg_s));

    value.residuals[1] = gas.total_shell_pressure_pa +
        gravity_m_s2 * hotwell_mass / p.hotwell_cross_section_area_m2 -
        condensate_out.pressure_pa -
        p.design_condensate_pressure_drop_pa *
            std::pow(
                condensate_flow / p.design_condensate_mass_flow_kg_s, 2.0);
    add_jacobian(value, 1U, condensate_outlet_pressure, -1.0);
    add_jacobian(
        value, 1U, shell_pressure_coordinate(),
        gas.d_total_pressure_d_steam_pressure);
    add_jacobian(
        value, 1U, hotwell_mass_coordinate(),
        gravity_m_s2 / p.hotwell_cross_section_area_m2 +
            gas.d_total_pressure_d_hotwell_mass);
    if (noncondensable_gas_enabled(p)) {
        add_jacobian(
            value, 1U, noncondensable_mass_coordinate(),
            gas.d_total_pressure_d_mass);
    }
    add_jacobian(
        value, 1U, condensate_flow_coordinate(),
        -2.0 * p.design_condensate_pressure_drop_pa * condensate_flow /
            (p.design_condensate_mass_flow_kg_s *
             p.design_condensate_mass_flow_kg_s));

    value.residuals[2] = cooling_in.pressure_pa - cooling_out.pressure_pa -
        p.design_cooling_water_pressure_drop_pa *
            std::pow(
                cooling_flow / p.design_cooling_water_mass_flow_kg_s, 2.0);
    add_jacobian(value, 2U, cooling_inlet_pressure, 1.0);
    add_jacobian(value, 2U, cooling_outlet_pressure, -1.0);
    add_jacobian(
        value, 2U, cooling_flow_coordinate(),
        -2.0 * p.design_cooling_water_pressure_drop_pa * cooling_flow /
            (p.design_cooling_water_mass_flow_kg_s *
             p.design_cooling_water_mass_flow_kg_s));

    value.residuals[3] = (shell.total_mass_kg - previous_shell.total_mass_kg) /
        step_s - steam_flow + condensate_flow;
    value.shell_mass_balance_residual_kg_s = value.residuals[3];
    add_jacobian(
        value, 3U, shell_pressure_coordinate(),
        shell.d_total_mass_d_pressure / step_s);
    add_jacobian(
        value, 3U, hotwell_mass_coordinate(),
        shell.d_total_mass_d_hotwell_mass / step_s);
    add_jacobian(value, 3U, steam_flow_coordinate(), -1.0);
    add_jacobian(value, 3U, condensate_flow_coordinate(), 1.0);

    const double wall_segment_capacity =
        p.tube_wall_heat_capacity_j_k / static_cast<double>(segments);
    const double cooling_pressure_average =
        0.5 * (cooling_in.pressure_pa + cooling_out.pressure_pa);
    std::array<thermo::PhaseState, maximum_condenser_tube_segments>
        cooling_bulk{};
    std::array<CoolingWaterHeatEvaluation,
        maximum_condenser_tube_segments> cooling_heat{};
    std::array<double, maximum_condenser_tube_segments>
        d_shell_heat_d_pressure{};
    std::array<double, maximum_condenser_tube_segments>
        d_shell_heat_d_hotwell_mass{};
    std::array<double, maximum_condenser_tube_segments>
        d_shell_heat_d_noncondensable_mass{};
    std::array<double, maximum_condenser_tube_segments>
        d_shell_heat_d_wall_temperature{};
    std::array<double, maximum_condenser_tube_segments> wall_temperatures{};
    std::array<physics::PhaseChangeHeatTransferEvaluation,
        maximum_condenser_tube_segments> steam_correlations{};
    for (std::size_t segment = 0U; segment < segments; ++segment) {
        wall_temperatures[segment] = candidate.device_values[
            wall_temperature_value(p, segments, segment)];
    }
    if (p.steam_side_correlation.has_value()) {
        physics::evaluate_phase_change_heat_transfer_batch(
            *p.steam_side_correlation,
            *steam_side_reference,
            *properties,
            shell_pressure,
            std::span<const double>(wall_temperatures.data(), segments),
            std::span<physics::PhaseChangeHeatTransferEvaluation>(
                steam_correlations.data(), segments));
    }

    for (std::size_t segment = 0U; segment < segments; ++segment) {
        const double h_in = segment == 0U
            ? cooling_in.liquid_enthalpy_j_kg
            : candidate.device_values[cooling_enthalpy_value(p, segment - 1U)];
        const double h_out =
            candidate.device_values[cooling_enthalpy_value(p, segment)];
        cooling_bulk[segment] = properties->evaluate({
            thermo::Phase::liquid, cooling_pressure_average,
            0.5 * (h_in + h_out)});
        const double wall_temperature = wall_temperatures[segment];
        cooling_heat[segment] = evaluate_cooling_water_heat(
            p,
            segments,
            cooling_flow,
            cooling_pressure_average,
            cooling_bulk[segment],
            cooling_water_side_reference,
            wall_temperature);
        double steam_multiplier = 1.0;
        double d_multiplier_d_pressure = 0.0;
        double d_multiplier_d_hotwell_mass = 0.0;
        double d_multiplier_d_noncondensable_mass = 0.0;
        double d_multiplier_d_wall_temperature = 0.0;
        if (p.steam_side_correlation.has_value()) {
            const auto& correlation = steam_correlations[segment];
            steam_multiplier = correlation.conductance_multiplier;
            d_multiplier_d_pressure = correlation.d_multiplier_d_pressure;
            d_multiplier_d_wall_temperature =
                correlation.d_multiplier_d_wall_temperature;
        }
        d_multiplier_d_pressure =
            d_multiplier_d_pressure * gas.heat_transfer_multiplier +
            steam_multiplier * gas.d_multiplier_d_steam_pressure;
        d_multiplier_d_hotwell_mass =
            steam_multiplier * gas.d_multiplier_d_hotwell_mass;
        d_multiplier_d_noncondensable_mass =
            steam_multiplier * gas.d_multiplier_d_mass;
        d_multiplier_d_wall_temperature *=
            gas.heat_transfer_multiplier;
        steam_multiplier *= gas.heat_transfer_multiplier;
        const HeatTransferSurfaceEvaluation steam_surface =
            p.heat_transfer_geometry.has_value()
            ? evaluate_heat_transfer_surface(
                  p.steam_side_conductance_w_k, segments, steam_multiplier,
                  p.heat_transfer_geometry->first_side_area_m2,
                  p.heat_transfer_geometry
                      ->first_side_fouling_resistance_m2_k_w,
                  0.5 *
                      p.heat_transfer_geometry->wall_thermal_resistance_k_w)
            : HeatTransferSurfaceEvaluation{
                  .effective_segment_conductance_w_k =
                      p.steam_side_conductance_w_k * steam_multiplier /
                      static_cast<double>(segments),
                  .d_conductance_d_multiplier_w_k =
                      p.steam_side_conductance_w_k /
                      static_cast<double>(segments)};
        const double effective_steam_conductance =
            steam_surface.effective_segment_conductance_w_k;
        const double steam_temperature_difference =
            saturation.temperature_k - wall_temperature;
        value.shell_segment_heat_w[segment] =
            effective_steam_conductance * steam_temperature_difference;
        d_shell_heat_d_pressure[segment] =
            steam_surface.d_conductance_d_multiplier_w_k *
                d_multiplier_d_pressure * steam_temperature_difference +
            effective_steam_conductance *
                shell.saturation_temperature_derivative_k_pa;
        d_shell_heat_d_hotwell_mass[segment] =
            steam_surface.d_conductance_d_multiplier_w_k *
            d_multiplier_d_hotwell_mass * steam_temperature_difference;
        d_shell_heat_d_noncondensable_mass[segment] =
            steam_surface.d_conductance_d_multiplier_w_k *
            d_multiplier_d_noncondensable_mass *
            steam_temperature_difference;
        d_shell_heat_d_wall_temperature[segment] =
            steam_surface.d_conductance_d_multiplier_w_k *
                d_multiplier_d_wall_temperature * steam_temperature_difference -
            effective_steam_conductance;
        value.steam_side_effective_conductance_w_k +=
            effective_steam_conductance;
        value.steam_side_average_heat_transfer_coefficient_w_m2_k +=
            steam_surface.film_heat_transfer_coefficient_w_m2_k /
            static_cast<double>(segments);
        value.overall_effective_conductance_w_k +=
            segment_overall_conductance_w_k(
                effective_steam_conductance,
                cooling_heat[segment].conductance_w_k);
        value.minimum_steam_side_heat_transfer_multiplier = std::min(
            value.minimum_steam_side_heat_transfer_multiplier,
            steam_multiplier);
        value.maximum_steam_side_heat_transfer_multiplier = std::max(
            value.maximum_steam_side_heat_transfer_multiplier,
            steam_multiplier);
        value.cooling_water_segment_heat_w[segment] =
            cooling_heat[segment].heat_w;
        value.cooling_water_side_effective_conductance_w_k +=
            cooling_heat[segment].conductance_w_k;
        value.cooling_water_side_average_heat_transfer_coefficient_w_m2_k +=
            cooling_heat[segment]
                .heat_transfer_coefficient_w_m2_k /
            static_cast<double>(segments);
        value.cooling_water_side_average_reynolds_number +=
            cooling_heat[segment].reynolds_number /
            static_cast<double>(segments);
        value.cooling_water_side_average_prandtl_number +=
            cooling_heat[segment].prandtl_number /
            static_cast<double>(segments);
        value.cooling_water_side_average_nusselt_number +=
            cooling_heat[segment].nusselt_number /
            static_cast<double>(segments);
        value.minimum_cooling_water_side_heat_transfer_multiplier = std::min(
            value.minimum_cooling_water_side_heat_transfer_multiplier,
            cooling_heat[segment].multiplier);
        value.maximum_cooling_water_side_heat_transfer_multiplier = std::max(
            value.maximum_cooling_water_side_heat_transfer_multiplier,
            cooling_heat[segment].multiplier);
        value.shell_to_wall_heat_w += value.shell_segment_heat_w[segment];
        value.wall_to_cooling_water_heat_w +=
            value.cooling_water_segment_heat_w[segment];

        const std::size_t cooling_row = 5U + segment;
        value.residuals[cooling_row] = cooling_flow * (h_out - h_in) -
            value.cooling_water_segment_heat_w[segment];
        const std::size_t h_in_coordinate = segment == 0U
            ? cooling_inlet_enthalpy
            : cooling_enthalpy_coordinate(
                  segment - 1U, noncondensable_gas_enabled(p));
        const std::size_t h_out_coordinate =
            cooling_enthalpy_coordinate(
                segment, noncondensable_gas_enabled(p));
        add_jacobian(
            value, cooling_row, cooling_inlet_pressure,
            -0.5 * cooling_heat[segment].d_heat_d_average_pressure);
        add_jacobian(
            value, cooling_row, cooling_outlet_pressure,
            -0.5 * cooling_heat[segment].d_heat_d_average_pressure);
        add_jacobian(
            value, cooling_row, h_in_coordinate,
            -cooling_flow -
                cooling_heat[segment].d_heat_d_inlet_enthalpy);
        add_jacobian(
            value, cooling_row, h_out_coordinate,
            cooling_flow -
                cooling_heat[segment].d_heat_d_outlet_enthalpy);
        add_jacobian(
            value, cooling_row, cooling_flow_coordinate(),
            h_out - h_in - cooling_heat[segment].d_heat_d_mass_flow);
        add_jacobian(
            value, cooling_row,
            wall_temperature_coordinate(
                segments, segment, noncondensable_gas_enabled(p)),
            -cooling_heat[segment].d_heat_d_wall_temperature);

        const double previous_wall_temperature =
            previous.device_values[wall_temperature_value(p, segments, segment)];
        const std::size_t wall_row = 5U + segments + segment;
        value.residuals[wall_row] = wall_segment_capacity *
            (wall_temperature - previous_wall_temperature) / step_s -
            value.shell_segment_heat_w[segment] +
            value.cooling_water_segment_heat_w[segment];
        add_jacobian(
            value, wall_row, shell_pressure_coordinate(),
            -d_shell_heat_d_pressure[segment]);
        if (noncondensable_gas_enabled(p)) {
            add_jacobian(
                value, wall_row, hotwell_mass_coordinate(),
                -d_shell_heat_d_hotwell_mass[segment]);
            add_jacobian(
                value, wall_row, noncondensable_mass_coordinate(),
                -d_shell_heat_d_noncondensable_mass[segment]);
        }
        add_jacobian(
            value, wall_row, cooling_inlet_pressure,
            0.5 * cooling_heat[segment].d_heat_d_average_pressure);
        add_jacobian(
            value, wall_row, cooling_outlet_pressure,
            0.5 * cooling_heat[segment].d_heat_d_average_pressure);
        add_jacobian(
            value, wall_row, h_in_coordinate,
            cooling_heat[segment].d_heat_d_inlet_enthalpy);
        add_jacobian(
            value, wall_row, h_out_coordinate,
            cooling_heat[segment].d_heat_d_outlet_enthalpy);
        if (p.cooling_water_side_correlation.has_value()) {
            add_jacobian(
                value, wall_row, cooling_flow_coordinate(),
                cooling_heat[segment].d_heat_d_mass_flow);
        }
        add_jacobian(
            value, wall_row,
            wall_temperature_coordinate(
                segments, segment, noncondensable_gas_enabled(p)),
            wall_segment_capacity / step_s -
                d_shell_heat_d_wall_temperature[segment] +
                cooling_heat[segment].d_heat_d_wall_temperature);
        value.wall_energy_storage_rate_w += wall_segment_capacity *
            (wall_temperature - previous_wall_temperature) / step_s;
        value.minimum_wall_temperature_k = std::min(
            value.minimum_wall_temperature_k, wall_temperature);
        value.maximum_wall_temperature_k = std::max(
            value.maximum_wall_temperature_k, wall_temperature);
    }

    value.cooling_water_outlet_enthalpy_j_kg =
        candidate.device_values[cooling_enthalpy_value(p, segments - 1U)];
    value.cooling_water_inlet_temperature_k = properties->evaluate({
        thermo::Phase::liquid, cooling_in.pressure_pa,
        cooling_in.liquid_enthalpy_j_kg}).temperature_k;
    value.cooling_water_outlet_temperature_k = properties->evaluate({
        thermo::Phase::liquid, cooling_out.pressure_pa,
        value.cooling_water_outlet_enthalpy_j_kg}).temperature_k;

    value.residuals[4] =
        (shell.total_internal_energy_j -
         previous_shell.total_internal_energy_j +
         gas.internal_energy_j - previous_gas.internal_energy_j) / step_s -
        steam_flow * inlet_mixture.enthalpy_j_kg +
        condensate_flow * saturation.liquid_enthalpy_j_kg +
        actual_extraction_mass_flow_kg_s *
            dry_air_specific_heat_cp_j_kg_k * saturation.temperature_k -
        noncondensable_ingress_mass_flow_kg_s *
            dry_air_specific_heat_cp_j_kg_k *
            (p.noncondensable_gas.has_value()
                ? p.noncondensable_gas->ingress_temperature_k
                : saturation.temperature_k) +
        value.shell_to_wall_heat_w;
    value.shell_energy_balance_residual_w = value.residuals[4];
    for (std::size_t coordinate = 0U;
         coordinate < steam_inlet_coordinate_count; ++coordinate) {
        add_jacobian(
            value, 4U, coordinate,
            -steam_flow * inlet_mixture.d_enthalpy[coordinate]);
    }
    add_jacobian(
        value, 4U, shell_pressure_coordinate(),
        (shell.d_total_energy_d_pressure +
         gas.d_internal_energy_d_steam_pressure) / step_s +
            condensate_flow * saturation.d_liquid_enthalpy_d_pressure +
            dry_air_specific_heat_cp_j_kg_k *
                (actual_extraction_mass_flow_kg_s *
                     shell.saturation_temperature_derivative_k_pa +
                 air_removal.d_extraction_d_steam_pressure *
                     saturation.temperature_k) +
            std::accumulate(
                d_shell_heat_d_pressure.begin(),
                d_shell_heat_d_pressure.begin() +
                    static_cast<std::ptrdiff_t>(segments),
                0.0));
    add_jacobian(
        value, 4U, hotwell_mass_coordinate(),
        shell.d_total_energy_d_hotwell_mass / step_s +
            dry_air_specific_heat_cp_j_kg_k *
                air_removal.d_extraction_d_hotwell_mass *
                saturation.temperature_k +
            std::accumulate(
                d_shell_heat_d_hotwell_mass.begin(),
                d_shell_heat_d_hotwell_mass.begin() +
                    static_cast<std::ptrdiff_t>(segments),
                0.0));
    if (noncondensable_gas_enabled(p)) {
        add_jacobian(
            value, 4U, noncondensable_mass_coordinate(),
            gas.d_internal_energy_d_mass / step_s +
                dry_air_specific_heat_cp_j_kg_k *
                    air_removal.d_extraction_d_noncondensable_mass *
                    saturation.temperature_k +
                std::accumulate(
                    d_shell_heat_d_noncondensable_mass.begin(),
                    d_shell_heat_d_noncondensable_mass.begin() +
                        static_cast<std::ptrdiff_t>(segments),
                    0.0));
    }
    add_jacobian(
        value, 4U, steam_flow_coordinate(),
        -inlet_mixture.enthalpy_j_kg);
    add_jacobian(
        value, 4U, condensate_flow_coordinate(),
        saturation.liquid_enthalpy_j_kg);
    for (std::size_t segment = 0U; segment < segments; ++segment) {
        add_jacobian(
            value, 4U, wall_temperature_coordinate(
                segments, segment, noncondensable_gas_enabled(p)),
            d_shell_heat_d_wall_temperature[segment]);
    }

    if (noncondensable_gas_enabled(p)) {
        const std::size_t gas_row = 5U + 2U * segments;
        value.residuals[gas_row] =
            (noncondensable_mass - previous_noncondensable_mass) / step_s -
            noncondensable_ingress_mass_flow_kg_s +
            actual_extraction_mass_flow_kg_s;
        value.noncondensable_mass_balance_residual_kg_s =
            value.residuals[gas_row];
        add_jacobian(
            value, gas_row, shell_pressure_coordinate(),
            air_removal.d_extraction_d_steam_pressure);
        add_jacobian(
            value, gas_row, hotwell_mass_coordinate(),
            air_removal.d_extraction_d_hotwell_mass);
        add_jacobian(
            value, gas_row, noncondensable_mass_coordinate(),
            1.0 / step_s +
                air_removal.d_extraction_d_noncondensable_mass);
    }

    value.condensation_rate_kg_s =
        (hotwell_mass - previous_hotwell_mass) / step_s + condensate_flow;
    return value;
}

ShellAndTubeSurfaceCondenserEquationBlockDefinition::
    ShellAndTubeSurfaceCondenserEquationBlockDefinition(
        ShellAndTubeSurfaceCondenserParameters parameters)
    : parameters_(std::move(parameters)) {
    validate_parameters(parameters_);
    const std::size_t segments = tube_segment_count(parameters_);
    const bool gas_enabled = noncondensable_gas_enabled(parameters_);
    descriptor_.type_id = "shell_and_tube_surface_condenser_v1";
    descriptor_.equation_count = 5U + 2U * segments +
        optional_noncondensable_count(gas_enabled);
    descriptor_.variables.reserve(descriptor_.equation_count);
    descriptor_.variables.push_back({
        .id = gas_enabled
            ? "steam_partial_pressure_pa"
            : "shell_pressure_pa",
        .kind = solver::EquationVariableKind::differential,
        .nominal_scale = 1.0e4,
        .minimum = parameters_.minimum_shell_pressure_pa,
        .maximum = parameters_.maximum_shell_pressure_pa,
        .snapshot_required = true,
        .unit = "Pa"});
    descriptor_.variables.push_back({
        .id = "hotwell_liquid_mass_kg",
        .kind = solver::EquationVariableKind::differential,
        .nominal_scale = 1000.0 * parameters_.hotwell_cross_section_area_m2 *
            parameters_.nominal_hotwell_level_m,
        .minimum = 0.0,
        .maximum = 1200.0 * parameters_.shell_volume_m3,
        .snapshot_required = true,
        .unit = "kg",
        .steady_state_storage_equation = 3U});
    const std::array<std::pair<std::string, double>, 3U> flows{
        std::pair{"steam_mass_flow_kg_s",
            parameters_.maximum_steam_mass_flow_kg_s},
        std::pair{"condensate_mass_flow_kg_s",
            parameters_.maximum_condensate_mass_flow_kg_s},
        std::pair{"cooling_water_mass_flow_kg_s",
            parameters_.maximum_cooling_water_mass_flow_kg_s}};
    for (const auto& [id, maximum] : flows) {
        descriptor_.variables.push_back({
            .id = id,
            .kind = solver::EquationVariableKind::algebraic,
            .nominal_scale = maximum,
            .minimum = id == "condensate_mass_flow_kg_s"
                ? -closed_flow_trial_band_kg_s
                : 0.0,
            .maximum = maximum,
            .snapshot_required = true,
            .unit = "kg/s"});
    }
    if (gas_enabled) {
        const double maximum_mass_kg =
            parameters_.noncondensable_gas->maximum_partial_pressure_pa *
            parameters_.shell_volume_m3 /
            (dry_air_specific_gas_constant_j_kg_k *
             parameters_.minimum_wall_temperature_k);
        descriptor_.variables.push_back({
            .id = "noncondensable_gas_mass_kg",
            .kind = solver::EquationVariableKind::differential,
            .nominal_scale = std::max(1.0e-6, 0.1 * maximum_mass_kg),
            .minimum = 0.0,
            .maximum = maximum_mass_kg,
            .snapshot_required = true,
            .unit = "kg",
            .steady_state_storage_equation = 5U + 2U * segments});
    }
    for (std::size_t segment = 0U; segment < segments; ++segment) {
        descriptor_.variables.push_back({
            .id = "cooling_water_segment_" + std::to_string(segment + 1U) +
                "_outlet_enthalpy_j_kg",
            .kind = solver::EquationVariableKind::algebraic,
            .nominal_scale = 2.0e5,
            .minimum = 1.0e4,
            .maximum = 2.0e6,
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
        "steam_inlet_pressure_drop",
        "condensate_outlet_pressure_drop",
        "cooling_water_pressure_drop",
        "shell_total_mass_balance",
        "shell_total_energy_balance",
    };
    for (std::size_t segment = 0U; segment < segments; ++segment) {
        descriptor_.equation_ids.push_back(
            "cooling_water_segment_" + std::to_string(segment + 1U) +
            "_energy_balance");
    }
    if (gas_enabled) {
        descriptor_.inputs = {{
                .id = "noncondensable_ingress_mass_flow_kg_s",
                .nominal_scale = std::max(
                    1.0e-6,
                    parameters_.noncondensable_gas
                        ->maximum_ingress_mass_flow_kg_s),
                .minimum = 0.0,
                .maximum = parameters_.noncondensable_gas
                    ->maximum_ingress_mass_flow_kg_s,
                .default_value = parameters_.noncondensable_gas
                    ->default_ingress_mass_flow_kg_s,
                .unit = "kg/s",
            }};
        if (prescribed_air_removal_input_enabled(parameters_)) {
            descriptor_.inputs.push_back(
                air_removal_device_enabled(parameters_)
                ? solver::EquationBlockInputDefinition{
                      .id = "air_removal_command",
                      .nominal_scale = 1.0,
                      .minimum = 0.0,
                      .maximum = 1.0,
                      .default_value = parameters_.noncondensable_gas
                          ->air_removal_device.default_command,
                      .unit = "1",
                  }
                : solver::EquationBlockInputDefinition{
                      .id =
                          "noncondensable_extraction_mass_flow_kg_s",
                      .nominal_scale = std::max(
                          1.0e-6,
                          parameters_.noncondensable_gas
                              ->maximum_extraction_mass_flow_kg_s),
                      .minimum = 0.0,
                      .maximum = parameters_.noncondensable_gas
                          ->maximum_extraction_mass_flow_kg_s,
                      .default_value = parameters_.noncondensable_gas
                          ->default_extraction_mass_flow_kg_s,
                      .unit = "kg/s",
                  });
        }
    }
    for (std::size_t segment = 0U; segment < segments; ++segment) {
        descriptor_.equation_ids.push_back(
            "tube_wall_segment_" + std::to_string(segment + 1U) +
            "_energy_balance");
    }
    if (gas_enabled) {
        descriptor_.equation_ids.push_back(
            "noncondensable_gas_mass_balance");
    }
    descriptor_.control_measurements = {{
        .id = "hotwell_level_m",
        .minimum = parameters_.minimum_hotwell_level_m,
        .maximum = parameters_.maximum_hotwell_level_m,
        .unit = "m",
    }};
    if (gas_enabled) {
        descriptor_.control_measurements.push_back({
            .id = "shell_pressure_pa",
            .minimum = parameters_.minimum_shell_pressure_pa,
            .maximum = parameters_.maximum_shell_pressure_pa,
            .unit = "Pa",
        });
        descriptor_.control_measurements.push_back({
            .id = "noncondensable_partial_pressure_pa",
            .minimum = 0.0,
            .maximum = parameters_.noncondensable_gas
                ->maximum_partial_pressure_pa,
            .unit = "Pa",
        });
    }
    solver::EquationBlockInternalSolvePartition partition;
    partition.variable_indices.resize(descriptor_.variables.size());
    partition.equation_indices.resize(descriptor_.equation_count);
    std::iota(
        partition.variable_indices.begin(),
        partition.variable_indices.end(), 0U);
    std::iota(
        partition.equation_indices.begin(),
        partition.equation_indices.end(), 0U);
    descriptor_.internal_solve_partition = std::move(partition);
}

const solver::EquationBlockDescriptor&
ShellAndTubeSurfaceCondenserEquationBlockDefinition::descriptor()
    const noexcept {
    return descriptor_;
}

double ShellAndTubeSurfaceCondenserEquationBlockDefinition::
    control_measurement(
        const std::size_t measurement_index,
        const core::ModelState& committed) const {
    if (measurement_index >= descriptor_.control_measurements.size()) {
        throw std::out_of_range(
            "surface-condenser control measurement index is invalid");
    }
    const auto properties =
        parameters_.exhaust_steam_in.phase_property_backend != nullptr
        ? parameters_.exhaust_steam_in.phase_property_backend
        : thermo::default_water_steam_phase_property_backend();
    if (measurement_index == 0U) {
        return evaluate_hotwell_level_m(parameters_, committed, *properties);
    }
    if (!noncondensable_gas_enabled(parameters_)) {
        throw std::out_of_range(
            "surface-condenser control measurement index is invalid");
    }
    const double steam_pressure =
        committed.device_values[shell_pressure_value(parameters_)];
    const double hotwell_mass =
        committed.device_values[hotwell_mass_value(parameters_)];
    const auto shell = evaluate_shell_thermodynamic_state(
        parameters_, *properties, steam_pressure, hotwell_mass);
    const auto gas = evaluate_noncondensable_gas_state(
        parameters_, shell.inventory, shell.saturation.temperature_k,
        steam_pressure,
        committed.device_values[noncondensable_mass_value(parameters_)]);
    return measurement_index == 1U
        ? gas.total_shell_pressure_pa
        : gas.partial_pressure_pa;
}

void ShellAndTubeSurfaceCondenserEquationBlockDefinition::append_sparsity(
    const solver::EquationBlockLocation location,
    const solver::DofLayout& layout,
    std::vector<solver::SparseEntry>& entries) const {
    const std::size_t segments = tube_segment_count(parameters_);
    const std::size_t coordinate_count = condenser_external_coordinate_count +
        descriptor_.variables.size();
    std::array<std::size_t, maximum_condenser_coordinates> columns{};
    columns[steam_inlet_pressure] = endpoint_pressure_column(
        parameters_.exhaust_steam_in, layout);
    columns[steam_inlet_void_fraction] = endpoint_void_fraction_column(
        parameters_.exhaust_steam_in, layout);
    columns[steam_inlet_vapor_enthalpy] = endpoint_enthalpy_column(
        parameters_.exhaust_steam_in, layout, thermo::Phase::vapor);
    columns[steam_inlet_liquid_enthalpy] = endpoint_enthalpy_column(
        parameters_.exhaust_steam_in, layout, thermo::Phase::liquid);
    columns[condensate_outlet_pressure] = endpoint_pressure_column(
        parameters_.condensate_out, layout);
    columns[cooling_inlet_pressure] = endpoint_pressure_column(
        parameters_.cooling_water_in, layout);
    columns[cooling_inlet_enthalpy] = endpoint_enthalpy_column(
        parameters_.cooling_water_in, layout, thermo::Phase::liquid);
    columns[cooling_outlet_pressure] = endpoint_pressure_column(
        parameters_.cooling_water_out, layout);
    for (std::size_t index = condenser_external_coordinate_count;
         index < coordinate_count; ++index) {
        columns[index] = location.global_variable_begin +
            index - condenser_external_coordinate_count;
    }
    for_each_condenser_local_dependency(
        segments,
        parameters_.cooling_water_side_correlation.has_value(),
        noncondensable_gas_enabled(parameters_),
        air_removal_device_enabled(parameters_),
        [&](const std::size_t row, const std::size_t column) {
            entries.push_back({
                location.global_equation_begin + row, columns[column]});
        });
    const auto steam_rows = endpoint_rows(parameters_.exhaust_steam_in, layout);
    const auto condensate_rows = endpoint_rows(parameters_.condensate_out, layout);
    const auto cooling_inlet_rows = endpoint_rows(
        parameters_.cooling_water_in, layout);
    const auto cooling_outlet_rows = endpoint_rows(
        parameters_.cooling_water_out, layout);
    for (std::size_t coordinate = 0U;
         coordinate < steam_inlet_coordinate_count; ++coordinate) {
        entries.push_back({steam_rows[0], columns[coordinate]});
        entries.push_back({steam_rows[1], columns[coordinate]});
        entries.push_back({steam_rows[2], columns[coordinate]});
        entries.push_back({steam_rows[3], columns[coordinate]});
    }
    entries.push_back({steam_rows[0], columns[steam_flow_coordinate()]});
    entries.push_back({steam_rows[1], columns[steam_flow_coordinate()]});
    entries.push_back({steam_rows[2], columns[steam_flow_coordinate()]});
    entries.push_back({steam_rows[3], columns[steam_flow_coordinate()]});
    entries.push_back({
        condensate_rows[1], columns[condensate_flow_coordinate()]});
    entries.push_back({
        condensate_rows[3], columns[shell_pressure_coordinate()]});
    entries.push_back({
        condensate_rows[3], columns[condensate_flow_coordinate()]});
    entries.push_back({
        cooling_inlet_rows[1], columns[cooling_flow_coordinate()]});
    entries.push_back({
        cooling_inlet_rows[3], columns[cooling_inlet_enthalpy]});
    entries.push_back({
        cooling_inlet_rows[3], columns[cooling_flow_coordinate()]});
    entries.push_back({
        cooling_outlet_rows[1], columns[cooling_flow_coordinate()]});
    entries.push_back({
        cooling_outlet_rows[3], columns[cooling_flow_coordinate()]});
    entries.push_back({
        cooling_outlet_rows[3],
        columns[cooling_enthalpy_coordinate(
            segments - 1U, noncondensable_gas_enabled(parameters_))]});
}

std::unique_ptr<solver::CompiledEquationBlock>
ShellAndTubeSurfaceCondenserEquationBlockDefinition::compile(
    const solver::EquationBlockLocation location,
    const solver::CscPattern& pattern) const {
    return std::make_unique<CompiledShellAndTubeSurfaceCondenserBlock>(
        parameters_, descriptor_, location, pattern);
}

std::shared_ptr<const solver::EquationBlockDefinition>
make_shell_and_tube_surface_condenser_equation_block(
    ShellAndTubeSurfaceCondenserParameters parameters) {
    return std::make_shared<ShellAndTubeSurfaceCondenserEquationBlockDefinition>(
        std::move(parameters));
}

}  // namespace pts::devices
