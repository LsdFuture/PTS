#include "pts/devices/closed_feedwater_heater.hpp"

#include "pts/thermo/phase_property_access.hpp"

#include <algorithm>
#include <array>
#include <cmath>
#include <numeric>
#include <optional>
#include <stdexcept>
#include <utility>

namespace pts::devices {
namespace {

constexpr std::size_t endpoint_width = 4U;
constexpr std::size_t endpoint_count = 4U;
constexpr std::size_t local_equation_count = 4U;
constexpr std::size_t projection_count =
    endpoint_count * endpoint_width + local_equation_count;
constexpr std::size_t derivative_count = 14U;
constexpr std::size_t dynamic_local_equation_count = 8U;
constexpr std::size_t dynamic_projection_count =
    endpoint_count * endpoint_width + dynamic_local_equation_count;
constexpr std::size_t dynamic_derivative_count = 18U;

constexpr std::size_t steam_pressure = 0U;
constexpr std::size_t steam_void_fraction = 1U;
constexpr std::size_t steam_vapor_enthalpy = 2U;
constexpr std::size_t steam_liquid_enthalpy = 3U;
constexpr std::size_t drain_pressure = 4U;
constexpr std::size_t feedwater_inlet_pressure = 5U;
constexpr std::size_t feedwater_inlet_void_fraction = 6U;
constexpr std::size_t feedwater_inlet_vapor_enthalpy = 7U;
constexpr std::size_t feedwater_inlet_liquid_enthalpy = 8U;
constexpr std::size_t feedwater_outlet_pressure = 9U;
constexpr std::size_t steam_flow = 10U;
constexpr std::size_t drain_flow = 11U;
constexpr std::size_t feedwater_inlet_flow = 12U;
constexpr std::size_t feedwater_outlet_flow = 13U;

enum class EndpointOrdinal : std::size_t {
    extraction_steam_in = 0U,
    drain_out = 1U,
    feedwater_in = 2U,
    feedwater_out = 3U,
};

std::size_t endpoint_projection_index(
    const EndpointOrdinal endpoint,
    const std::size_t equation) {
    return static_cast<std::size_t>(endpoint) * endpoint_width + equation;
}

std::size_t local_projection_index(const std::size_t equation) {
    return endpoint_count * endpoint_width + equation;
}

void validate_endpoint(
    const TwoPhaseFluidEndpoint& endpoint,
    const solver::FluidPhaseCapability required_phase) {
    if (endpoint.component_id.empty() ||
        endpoint.fluid_medium != solver::FluidMedium::water_steam ||
        !solver::fluid_phase_is_supported(
            endpoint.fluid_phase_capability, required_phase)) {
        throw std::invalid_argument(
            "closed-feedwater-heater endpoint is not compatible water/steam");
    }
    if (endpoint.kind == TwoPhaseFluidEndpointKind::equation_block &&
        endpoint.port_id.empty()) {
        throw std::invalid_argument(
            "closed-feedwater-heater equipment endpoint requires a port id");
    }
}

bool same_endpoint(
    const TwoPhaseFluidEndpoint& left,
    const TwoPhaseFluidEndpoint& right) {
    return left.component_id == right.component_id &&
        left.port_id == right.port_id;
}

void validate_parameters(const ClosedFeedwaterHeaterParameters& p) {
    validate_endpoint(
        p.extraction_steam_in, solver::FluidPhaseCapability::vapor);
    validate_endpoint(p.drain_out, solver::FluidPhaseCapability::liquid);
    validate_endpoint(p.feedwater_in, solver::FluidPhaseCapability::liquid);
    validate_endpoint(p.feedwater_out, solver::FluidPhaseCapability::liquid);
    const std::array<const TwoPhaseFluidEndpoint*, endpoint_count> endpoints{
        &p.extraction_steam_in, &p.drain_out,
        &p.feedwater_in, &p.feedwater_out};
    for (std::size_t left = 0U; left < endpoints.size(); ++left) {
        for (std::size_t right = left + 1U; right < endpoints.size(); ++right) {
            if (same_endpoint(*endpoints[left], *endpoints[right])) {
                throw std::invalid_argument(
                    "closed-feedwater-heater endpoints must be distinct");
            }
        }
    }
    if (!std::isfinite(p.design_extraction_steam_mass_flow_kg_s) ||
        p.design_extraction_steam_mass_flow_kg_s <= 0.0 ||
        !std::isfinite(p.design_feedwater_mass_flow_kg_s) ||
        p.design_feedwater_mass_flow_kg_s <= 0.0 ||
        !std::isfinite(p.design_steam_side_pressure_drop_pa) ||
        p.design_steam_side_pressure_drop_pa <= 0.0 ||
        !std::isfinite(p.design_feedwater_pressure_drop_pa) ||
        p.design_feedwater_pressure_drop_pa <= 0.0 ||
        !std::isfinite(p.design_extraction_steam_temperature_k) ||
        p.design_extraction_steam_temperature_k <= 273.15 ||
        !std::isfinite(p.condensation_effectiveness) ||
        p.condensation_effectiveness <= 0.0 ||
        p.condensation_effectiveness > 1.0 ||
        !std::isfinite(p.drain_subcooling_k) || p.drain_subcooling_k < 0.0 ||
        !std::isfinite(p.minimum_extraction_steam_quality) ||
        // The inlet can include flashed upstream heater drains. Both energy
        // paths use mixture enthalpy (the dynamic path also limits heat by
        // available vapor), so x=0.5 is not a physical or algebraic boundary.
        // Keep the user-selected operating limit; do not silently lower it.
        p.minimum_extraction_steam_quality < 0.0 ||
        p.minimum_extraction_steam_quality > 1.0 ||
        !std::isfinite(p.maximum_drain_vapor_mass_fraction) ||
        p.maximum_drain_vapor_mass_fraction < 0.0 ||
        p.maximum_drain_vapor_mass_fraction > 0.25 ||
        !std::isfinite(p.minimum_feedwater_liquid_mass_fraction) ||
        p.minimum_feedwater_liquid_mass_fraction < 0.9 ||
        p.minimum_feedwater_liquid_mass_fraction > 1.0 ||
        !std::isfinite(p.minimum_terminal_temperature_difference_k) ||
        p.minimum_terminal_temperature_difference_k < 0.0 ||
        !std::isfinite(p.maximum_feedwater_outlet_temperature_k) ||
        p.maximum_feedwater_outlet_temperature_k <= 273.15 ||
        !std::isfinite(p.maximum_extraction_steam_mass_flow_kg_s) ||
        p.maximum_extraction_steam_mass_flow_kg_s <
            p.design_extraction_steam_mass_flow_kg_s ||
        !std::isfinite(p.maximum_feedwater_mass_flow_kg_s) ||
        p.maximum_feedwater_mass_flow_kg_s < p.design_feedwater_mass_flow_kg_s ||
        p.drain_mass_flow_device_value !=
            p.extraction_steam_mass_flow_device_value + 1U ||
        p.feedwater_inlet_mass_flow_device_value !=
            p.extraction_steam_mass_flow_device_value + 2U ||
        p.feedwater_outlet_mass_flow_device_value !=
            p.extraction_steam_mass_flow_device_value + 3U) {
        throw std::invalid_argument(
            "closed-feedwater-heater parameters are outside their domain");
    }
    if (p.model == ClosedFeedwaterHeaterModel::dynamic_shell &&
        (!std::isfinite(p.shell_total_volume_m3) ||
         p.shell_total_volume_m3 <= 0.0 ||
         !std::isfinite(p.shell_cross_section_area_m2) ||
         p.shell_cross_section_area_m2 <= 0.0 ||
         !std::isfinite(p.minimum_drain_level_m) ||
         !std::isfinite(p.maximum_drain_level_m) ||
         !std::isfinite(p.nominal_drain_level_m) ||
         p.minimum_drain_level_m < 0.0 ||
         !(p.minimum_drain_level_m < p.nominal_drain_level_m) ||
         !(p.nominal_drain_level_m < p.maximum_drain_level_m) ||
         p.shell_cross_section_area_m2 * p.maximum_drain_level_m >=
             p.shell_total_volume_m3 ||
         !std::isfinite(p.minimum_shell_pressure_pa) ||
         !std::isfinite(p.maximum_shell_pressure_pa) ||
         !std::isfinite(p.nominal_shell_pressure_pa) ||
         p.minimum_shell_pressure_pa <
             thermo::first_release_minimum_pressure_pa ||
         p.maximum_shell_pressure_pa >
             thermo::first_release_maximum_pressure_pa ||
         !(p.minimum_shell_pressure_pa < p.nominal_shell_pressure_pa) ||
         !(p.nominal_shell_pressure_pa < p.maximum_shell_pressure_pa) ||
         !std::isfinite(p.design_drain_mass_flow_kg_s) ||
         p.design_drain_mass_flow_kg_s <= 0.0 ||
         !std::isfinite(p.design_drain_pressure_drop_pa) ||
         p.design_drain_pressure_drop_pa <= 0.0 ||
         !std::isfinite(p.maximum_drain_mass_flow_kg_s) ||
         p.maximum_drain_mass_flow_kg_s < p.design_drain_mass_flow_kg_s ||
         !std::isfinite(p.default_drain_valve_opening) ||
         p.default_drain_valve_opening < 0.0 ||
         p.default_drain_valve_opening > 1.0)) {
        throw std::invalid_argument(
            "dynamic closed-feedwater-heater shell parameters are outside "
            "their physical domain");
    }
}

std::array<std::size_t, endpoint_width> endpoint_rows(
    const TwoPhaseFluidEndpoint& endpoint,
    const solver::DofLayout& layout) {
    std::array<std::size_t, endpoint_width> rows{};
    for (std::size_t index = 0U; index < rows.size(); ++index) {
        rows[index] = endpoint.kind == TwoPhaseFluidEndpointKind::network_node
            ? layout.node_row(
                  endpoint.node_index,
                  static_cast<solver::NodeEquation>(index))
            : layout.device_row(endpoint.device_equation_indices[index]);
    }
    return rows;
}

std::size_t endpoint_column(
    const TwoPhaseFluidEndpoint& endpoint,
    const solver::DofLayout& layout,
    const std::size_t coordinate) {
    return endpoint.kind == TwoPhaseFluidEndpointKind::network_node
        ? layout.node_dof(
              endpoint.node_index,
              static_cast<solver::NodeVariable>(coordinate))
        : layout.device_dof(endpoint.device_value_indices[coordinate]);
}

struct MixtureState {
    thermo::PhaseState vapor;
    thermo::PhaseState liquid;
    double vapor_mass_fraction{};
    double liquid_mass_fraction{};
    double enthalpy_j_kg{};
    double temperature_k{};
};

MixtureState evaluate_mixture(
    const core::NodeState& state,
    const thermo::PhasePropertyBackend& properties) {
    const auto vapor = properties.evaluate({
        thermo::Phase::vapor,
        state.pressure_pa,
        state.vapor_enthalpy_j_kg,
    });
    const auto liquid = properties.evaluate({
        thermo::Phase::liquid,
        state.pressure_pa,
        state.liquid_enthalpy_j_kg,
    });
    const double vapor_inventory = state.void_fraction * vapor.density_kg_m3;
    const double liquid_inventory =
        (1.0 - state.void_fraction) * liquid.density_kg_m3;
    const double total_inventory = vapor_inventory + liquid_inventory;
    if (!std::isfinite(total_inventory) || total_inventory <= 0.0) {
        throw std::out_of_range(
            "closed-feedwater-heater phase inventory is invalid");
    }
    const double quality = vapor_inventory / total_inventory;
    return {
        .vapor = vapor,
        .liquid = liquid,
        .vapor_mass_fraction = quality,
        .liquid_mass_fraction = 1.0 - quality,
        .enthalpy_j_kg = quality * state.vapor_enthalpy_j_kg +
            (1.0 - quality) * state.liquid_enthalpy_j_kg,
        .temperature_k = quality * vapor.temperature_k +
            (1.0 - quality) * liquid.temperature_k,
    };
}

struct OutletSplit {
    double vapor_mass_fraction{};
    double liquid_mass_fraction{};
    double temperature_k{};
    double vapor_enthalpy_j_kg{};
    double liquid_enthalpy_j_kg{};
};

OutletSplit evaluate_outlet_split(
    const double pressure_pa,
    const double enthalpy_j_kg,
    const thermo::PhasePropertyBackend& properties) {
    const auto saturation = properties.evaluate_saturation(pressure_pa);
    if (enthalpy_j_kg <= saturation.liquid_enthalpy_j_kg) {
        const auto liquid = properties.evaluate({
            thermo::Phase::liquid, pressure_pa, enthalpy_j_kg});
        return {
            .vapor_mass_fraction = 0.0,
            .liquid_mass_fraction = 1.0,
            .temperature_k = liquid.temperature_k,
            .vapor_enthalpy_j_kg = saturation.vapor_enthalpy_j_kg,
            .liquid_enthalpy_j_kg = enthalpy_j_kg,
        };
    }
    if (enthalpy_j_kg >= saturation.vapor_enthalpy_j_kg) {
        const auto vapor = properties.evaluate({
            thermo::Phase::vapor, pressure_pa, enthalpy_j_kg});
        return {
            .vapor_mass_fraction = 1.0,
            .liquid_mass_fraction = 0.0,
            .temperature_k = vapor.temperature_k,
            .vapor_enthalpy_j_kg = enthalpy_j_kg,
            .liquid_enthalpy_j_kg = saturation.liquid_enthalpy_j_kg,
        };
    }
    const double quality =
        (enthalpy_j_kg - saturation.liquid_enthalpy_j_kg) /
        (saturation.vapor_enthalpy_j_kg - saturation.liquid_enthalpy_j_kg);
    return {
        .vapor_mass_fraction = quality,
        .liquid_mass_fraction = 1.0 - quality,
        .temperature_k = saturation.temperature_k,
        .vapor_enthalpy_j_kg = saturation.vapor_enthalpy_j_kg,
        .liquid_enthalpy_j_kg = saturation.liquid_enthalpy_j_kg,
    };
}

struct EvaluationProjection {
    ClosedFeedwaterHeaterEvaluation value;
    std::array<double, projection_count> residuals{};
};

EvaluationProjection evaluate_projection(
    const ClosedFeedwaterHeaterParameters& p,
    const core::ModelState& candidate,
    const thermo::PhasePropertyBackend& properties) {
    if (candidate.device_values.size() <=
        p.feedwater_outlet_mass_flow_device_value) {
        throw std::invalid_argument(
            "closed-feedwater-heater state has the wrong shape");
    }
    const core::NodeState steam =
        two_phase_fluid_endpoint_state(p.extraction_steam_in, candidate);
    const core::NodeState drain =
        two_phase_fluid_endpoint_state(p.drain_out, candidate);
    const core::NodeState feedwater_in =
        two_phase_fluid_endpoint_state(p.feedwater_in, candidate);
    const core::NodeState feedwater_out =
        two_phase_fluid_endpoint_state(p.feedwater_out, candidate);
    if (!(steam.pressure_pa > drain.pressure_pa) ||
        !(feedwater_in.pressure_pa > feedwater_out.pressure_pa)) {
        throw std::out_of_range(
            "closed-feedwater-heater requires forward positive pressure drops");
    }

    const MixtureState steam_state = evaluate_mixture(steam, properties);
    const MixtureState feedwater_state =
        evaluate_mixture(feedwater_in, properties);
    if (steam_state.vapor_mass_fraction <
            p.minimum_extraction_steam_quality ||
        feedwater_state.liquid_mass_fraction <
            p.minimum_feedwater_liquid_mass_fraction) {
        throw std::out_of_range(
            "closed-feedwater-heater inlet phase state is outside its limit");
    }

    const double steam_flow_value = candidate.device_values[
        p.extraction_steam_mass_flow_device_value];
    const double drain_flow_value = candidate.device_values[
        p.drain_mass_flow_device_value];
    const double feedwater_inlet_flow_value = candidate.device_values[
        p.feedwater_inlet_mass_flow_device_value];
    const double feedwater_outlet_flow_value = candidate.device_values[
        p.feedwater_outlet_mass_flow_device_value];
    if (!(feedwater_outlet_flow_value > 1.0e-9)) {
        throw std::out_of_range(
            "closed-feedwater-heater feedwater flow must remain positive");
    }

    const double steam_capacity =
        p.design_extraction_steam_mass_flow_kg_s * std::sqrt(
            (steam.pressure_pa - drain.pressure_pa) /
                p.design_steam_side_pressure_drop_pa *
            p.design_extraction_steam_temperature_k /
                steam_state.vapor.temperature_k);
    const double feedwater_capacity = p.design_feedwater_mass_flow_kg_s *
        std::sqrt(
            (feedwater_in.pressure_pa - feedwater_out.pressure_pa) /
            p.design_feedwater_pressure_drop_pa);
    if (!std::isfinite(steam_capacity) ||
        !std::isfinite(feedwater_capacity) ||
        steam_capacity > p.maximum_extraction_steam_mass_flow_kg_s ||
        feedwater_capacity > p.maximum_feedwater_mass_flow_kg_s) {
        throw std::out_of_range(
            "closed-feedwater-heater pressure capacity exceeds its limit");
    }

    const auto drain_saturation =
        properties.evaluate_saturation(drain.pressure_pa);
    const auto drain_saturated_liquid = properties.evaluate({
        thermo::Phase::liquid,
        drain.pressure_pa,
        drain_saturation.liquid_enthalpy_j_kg,
    });
    const double subcooling_enthalpy =
        drain_saturated_liquid.specific_heat_cp_j_kg_k *
        p.drain_subcooling_k;
    const double fully_condensed_drain_enthalpy =
        drain_saturation.liquid_enthalpy_j_kg - subcooling_enthalpy;
    const double drain_enthalpy = steam_state.enthalpy_j_kg -
        p.condensation_effectiveness *
            (steam_state.enthalpy_j_kg - fully_condensed_drain_enthalpy);
    const OutletSplit drain_split = evaluate_outlet_split(
        drain.pressure_pa, drain_enthalpy, properties);
    const double heat_transfer = steam_flow_value *
        (steam_state.enthalpy_j_kg - drain_enthalpy);
    const double feedwater_outlet_enthalpy =
        feedwater_state.enthalpy_j_kg +
        heat_transfer / feedwater_outlet_flow_value;
    const OutletSplit feedwater_outlet_split = evaluate_outlet_split(
        feedwater_out.pressure_pa,
        feedwater_outlet_enthalpy,
        properties);
    const auto steam_saturation =
        properties.evaluate_saturation(steam.pressure_pa);
    const double terminal_difference = steam_saturation.temperature_k -
        feedwater_outlet_split.temperature_k;
    if (drain_split.vapor_mass_fraction >
            p.maximum_drain_vapor_mass_fraction ||
        feedwater_outlet_split.liquid_mass_fraction <
            p.minimum_feedwater_liquid_mass_fraction ||
        feedwater_outlet_split.temperature_k >
            p.maximum_feedwater_outlet_temperature_k ||
        terminal_difference < p.minimum_terminal_temperature_difference_k) {
        throw std::out_of_range(
            "closed-feedwater-heater outlet state is outside its limit");
    }

    EvaluationProjection result;
    auto& residuals = result.residuals;
    const auto set_stream = [&residuals](
        const EndpointOrdinal endpoint,
        const double sign,
        const double flow,
        const double quality,
        const double vapor_h,
        const double liquid_h) {
        residuals[endpoint_projection_index(endpoint, 0U)] =
            sign * flow * quality;
        residuals[endpoint_projection_index(endpoint, 1U)] =
            sign * flow * (1.0 - quality);
        residuals[endpoint_projection_index(endpoint, 2U)] =
            sign * flow * quality * vapor_h;
        residuals[endpoint_projection_index(endpoint, 3U)] =
            sign * flow * (1.0 - quality) * liquid_h;
    };
    set_stream(
        EndpointOrdinal::extraction_steam_in,
        1.0,
        steam_flow_value,
        steam_state.vapor_mass_fraction,
        steam.vapor_enthalpy_j_kg,
        steam.liquid_enthalpy_j_kg);
    set_stream(
        EndpointOrdinal::drain_out,
        -1.0,
        drain_flow_value,
        drain_split.vapor_mass_fraction,
        drain_split.vapor_enthalpy_j_kg,
        drain_split.liquid_enthalpy_j_kg);
    set_stream(
        EndpointOrdinal::feedwater_in,
        1.0,
        feedwater_inlet_flow_value,
        feedwater_state.vapor_mass_fraction,
        feedwater_in.vapor_enthalpy_j_kg,
        feedwater_in.liquid_enthalpy_j_kg);
    set_stream(
        EndpointOrdinal::feedwater_out,
        -1.0,
        feedwater_outlet_flow_value,
        feedwater_outlet_split.vapor_mass_fraction,
        feedwater_outlet_split.vapor_enthalpy_j_kg,
        feedwater_outlet_split.liquid_enthalpy_j_kg);

    const double steam_capacity_residual =
        steam_flow_value - steam_capacity;
    const double steam_mass_residual =
        steam_flow_value - drain_flow_value;
    const double feedwater_capacity_residual =
        feedwater_inlet_flow_value - feedwater_capacity;
    const double feedwater_mass_residual =
        feedwater_inlet_flow_value - feedwater_outlet_flow_value;
    residuals[local_projection_index(0U)] = steam_capacity_residual;
    residuals[local_projection_index(1U)] = steam_mass_residual;
    residuals[local_projection_index(2U)] = feedwater_capacity_residual;
    residuals[local_projection_index(3U)] = feedwater_mass_residual;

    const double total_mass_residual =
        steam_flow_value + feedwater_inlet_flow_value -
        drain_flow_value - feedwater_outlet_flow_value;
    const double total_energy_residual =
        steam_flow_value * steam_state.enthalpy_j_kg +
        feedwater_inlet_flow_value * feedwater_state.enthalpy_j_kg -
        drain_flow_value * drain_enthalpy -
        feedwater_outlet_flow_value * feedwater_outlet_enthalpy;
    result.value = {
        .extraction_steam_mass_flow_kg_s = steam_flow_value,
        .extraction_steam_vapor_mass_fraction =
            steam_state.vapor_mass_fraction,
        .extraction_steam_temperature_k = steam_state.temperature_k,
        .drain_mass_flow_kg_s = drain_flow_value,
        .drain_enthalpy_j_kg = drain_enthalpy,
        .drain_temperature_k = drain_split.temperature_k,
        .drain_vapor_mass_fraction = drain_split.vapor_mass_fraction,
        .feedwater_inlet_mass_flow_kg_s = feedwater_inlet_flow_value,
        .feedwater_outlet_mass_flow_kg_s = feedwater_outlet_flow_value,
        .feedwater_inlet_enthalpy_j_kg = feedwater_state.enthalpy_j_kg,
        .feedwater_outlet_enthalpy_j_kg = feedwater_outlet_enthalpy,
        .feedwater_inlet_temperature_k = feedwater_state.temperature_k,
        .feedwater_outlet_temperature_k =
            feedwater_outlet_split.temperature_k,
        .feedwater_outlet_liquid_mass_fraction =
            feedwater_outlet_split.liquid_mass_fraction,
        .heat_transfer_w = heat_transfer,
        .terminal_temperature_difference_k = terminal_difference,
        .steam_capacity_mass_flow_kg_s = steam_capacity,
        .feedwater_capacity_mass_flow_kg_s = feedwater_capacity,
        .steam_capacity_residual_kg_s = steam_capacity_residual,
        .steam_mass_balance_residual_kg_s = steam_mass_residual,
        .feedwater_capacity_residual_kg_s = feedwater_capacity_residual,
        .feedwater_mass_balance_residual_kg_s = feedwater_mass_residual,
        .total_mass_balance_residual_kg_s = total_mass_residual,
        .total_energy_balance_residual_w = total_energy_residual,
    };
    return result;
}

double coordinate_value(
    const ClosedFeedwaterHeaterParameters& p,
    const core::ModelState& state,
    const std::size_t coordinate) {
    const auto component = [&](const TwoPhaseFluidEndpoint& endpoint,
                               const std::size_t index) {
        const core::NodeState value =
            two_phase_fluid_endpoint_state(endpoint, state);
        if (index == 0U) return value.pressure_pa;
        if (index == 1U) return value.void_fraction;
        if (index == 2U) return value.vapor_enthalpy_j_kg;
        return value.liquid_enthalpy_j_kg;
    };
    if (coordinate <= steam_liquid_enthalpy) {
        return component(p.extraction_steam_in, coordinate);
    }
    if (coordinate == drain_pressure) {
        return component(p.drain_out, 0U);
    }
    if (coordinate >= feedwater_inlet_pressure &&
        coordinate <= feedwater_inlet_liquid_enthalpy) {
        return component(p.feedwater_in, coordinate - feedwater_inlet_pressure);
    }
    if (coordinate == feedwater_outlet_pressure) {
        return component(p.feedwater_out, 0U);
    }
    return state.device_values[
        p.extraction_steam_mass_flow_device_value + (coordinate - steam_flow)];
}

void perturb_endpoint(
    const TwoPhaseFluidEndpoint& endpoint,
    core::ModelState& state,
    const std::size_t coordinate,
    const double delta) {
    if (endpoint.kind == TwoPhaseFluidEndpointKind::network_node) {
        auto& value = state.nodes[endpoint.node_index];
        if (coordinate == 0U) value.pressure_pa += delta;
        else if (coordinate == 1U) value.void_fraction += delta;
        else if (coordinate == 2U) value.vapor_enthalpy_j_kg += delta;
        else value.liquid_enthalpy_j_kg += delta;
        return;
    }
    state.device_values[endpoint.device_value_indices[coordinate]] += delta;
}

void perturb_coordinate(
    const ClosedFeedwaterHeaterParameters& p,
    core::ModelState& state,
    const std::size_t coordinate,
    const double delta) {
    if (coordinate <= steam_liquid_enthalpy) {
        perturb_endpoint(p.extraction_steam_in, state, coordinate, delta);
    } else if (coordinate == drain_pressure) {
        perturb_endpoint(p.drain_out, state, 0U, delta);
    } else if (coordinate >= feedwater_inlet_pressure &&
               coordinate <= feedwater_inlet_liquid_enthalpy) {
        perturb_endpoint(
            p.feedwater_in,
            state,
            coordinate - feedwater_inlet_pressure,
            delta);
    } else if (coordinate == feedwater_outlet_pressure) {
        perturb_endpoint(p.feedwater_out, state, 0U, delta);
    } else {
        state.device_values[
            p.extraction_steam_mass_flow_device_value +
            (coordinate - steam_flow)] += delta;
    }
}

double perturbation_step(
    const ClosedFeedwaterHeaterParameters& p,
    const core::ModelState& state,
    const std::size_t coordinate) {
    const double value = coordinate_value(p, state, coordinate);
    if (coordinate == steam_void_fraction ||
        coordinate == feedwater_inlet_void_fraction) {
        return 1.0e-7;
    }
    if (coordinate == steam_pressure || coordinate == drain_pressure ||
        coordinate == feedwater_inlet_pressure ||
        coordinate == feedwater_outlet_pressure) {
        return std::max(1.0, std::abs(value) * 1.0e-7);
    }
    if (coordinate == steam_vapor_enthalpy ||
        coordinate == steam_liquid_enthalpy ||
        coordinate == feedwater_inlet_vapor_enthalpy ||
        coordinate == feedwater_inlet_liquid_enthalpy) {
        return std::max(0.01, std::abs(value) * 1.0e-8);
    }
    return std::max(1.0e-8, std::abs(value) * 1.0e-7);
}

std::optional<EvaluationProjection> try_evaluate_projection(
    const ClosedFeedwaterHeaterParameters& p,
    const core::ModelState& state,
    const thermo::PhasePropertyBackend& properties) noexcept {
    try {
        return evaluate_projection(p, state, properties);
    } catch (...) {
        return std::nullopt;
    }
}

constexpr std::size_t dynamic_shell_pressure_offset = 4U;
constexpr std::size_t dynamic_drain_level_offset = 5U;
constexpr std::size_t dynamic_shell_liquid_enthalpy_offset = 6U;
constexpr std::size_t dynamic_shell_vapor_enthalpy_offset = 7U;

struct DynamicShellStoredState {
    double pressure_pa{};
    double drain_level_m{};
    double liquid_enthalpy_j_kg{};
    double vapor_enthalpy_j_kg{};
    double liquid_volume_m3{};
    double vapor_volume_m3{};
    thermo::PhaseState liquid;
    thermo::PhaseState vapor;
    double liquid_mass_kg{};
    double vapor_mass_kg{};
    double total_mass_kg{};
    double liquid_internal_energy_j{};
    double vapor_internal_energy_j{};
    double total_internal_energy_j{};
};

double dynamic_value_at(
    const ClosedFeedwaterHeaterParameters& p,
    const core::ModelState& state,
    const std::size_t offset) {
    const std::size_t index =
        p.extraction_steam_mass_flow_device_value + offset;
    if (index >= state.device_values.size()) {
        throw std::invalid_argument(
            "dynamic closed-feedwater-heater state has the wrong shape");
    }
    return state.device_values[index];
}

DynamicShellStoredState dynamic_shell_state(
    const ClosedFeedwaterHeaterParameters& p,
    const core::ModelState& state,
    const thermo::PhasePropertyBackend& properties) {
    DynamicShellStoredState result;
    result.pressure_pa = dynamic_value_at(
        p, state, dynamic_shell_pressure_offset);
    result.drain_level_m = dynamic_value_at(
        p, state, dynamic_drain_level_offset);
    result.liquid_enthalpy_j_kg = dynamic_value_at(
        p, state, dynamic_shell_liquid_enthalpy_offset);
    result.vapor_enthalpy_j_kg = dynamic_value_at(
        p, state, dynamic_shell_vapor_enthalpy_offset);
    if (!std::isfinite(result.pressure_pa) ||
        !std::isfinite(result.drain_level_m) ||
        !std::isfinite(result.liquid_enthalpy_j_kg) ||
        !std::isfinite(result.vapor_enthalpy_j_kg)) {
        throw std::invalid_argument(
            "dynamic closed-feedwater-heater shell state is not finite");
    }
    result.liquid_volume_m3 =
        p.shell_cross_section_area_m2 * result.drain_level_m;
    result.vapor_volume_m3 =
        p.shell_total_volume_m3 - result.liquid_volume_m3;
    if (!(result.liquid_volume_m3 > 0.0) ||
        !(result.vapor_volume_m3 > 0.0)) {
        throw std::out_of_range(
            "dynamic closed-feedwater-heater shell volumes are invalid");
    }
    result.liquid = properties.evaluate({
        thermo::Phase::liquid,
        result.pressure_pa,
        result.liquid_enthalpy_j_kg,
    });
    result.vapor = properties.evaluate({
        thermo::Phase::vapor,
        result.pressure_pa,
        result.vapor_enthalpy_j_kg,
    });
    result.liquid_mass_kg =
        result.liquid.density_kg_m3 * result.liquid_volume_m3;
    result.vapor_mass_kg =
        result.vapor.density_kg_m3 * result.vapor_volume_m3;
    result.total_mass_kg = result.liquid_mass_kg + result.vapor_mass_kg;
    result.liquid_internal_energy_j = result.liquid_mass_kg *
        result.liquid.specific_internal_energy_j_kg;
    result.vapor_internal_energy_j = result.vapor_mass_kg *
        result.vapor.specific_internal_energy_j_kg;
    result.total_internal_energy_j =
        result.liquid_internal_energy_j + result.vapor_internal_energy_j;
    return result;
}

struct DynamicEvaluationProjection {
    ClosedFeedwaterHeaterEvaluation value;
    std::array<double, dynamic_projection_count> residuals{};
};

struct RetainedDynamicStepEvaluation {
    DynamicShellStoredState old;
    DynamicShellStoredState now;
    DynamicEvaluationProjection default_input_projection;
};

bool retained_shell_state_matches(
    const ClosedFeedwaterHeaterParameters& p,
    const core::ModelState& state,
    const DynamicShellStoredState& retained) noexcept {
    try {
        return dynamic_value_at(p, state, dynamic_shell_pressure_offset) ==
                retained.pressure_pa &&
            dynamic_value_at(p, state, dynamic_drain_level_offset) ==
                retained.drain_level_m &&
            dynamic_value_at(
                p, state, dynamic_shell_liquid_enthalpy_offset) ==
                retained.liquid_enthalpy_j_kg &&
            dynamic_value_at(
                p, state, dynamic_shell_vapor_enthalpy_offset) ==
                retained.vapor_enthalpy_j_kg;
    } catch (...) {
        return false;
    }
}

DynamicEvaluationProjection evaluate_dynamic_projection_with_shell_states(
    const ClosedFeedwaterHeaterParameters& p,
    const DynamicShellStoredState& old,
    const DynamicShellStoredState& now,
    const core::ModelState& candidate,
    const double step_s,
    const double drain_valve_opening,
    const thermo::PhasePropertyBackend& properties) {
    if (!std::isfinite(step_s) || step_s <= 0.0 ||
        !std::isfinite(drain_valve_opening) ||
        drain_valve_opening < 0.0 || drain_valve_opening > 1.0) {
        throw std::invalid_argument(
            "dynamic closed-feedwater-heater step or input is invalid");
    }
    const core::NodeState steam =
        two_phase_fluid_endpoint_state(p.extraction_steam_in, candidate);
    const core::NodeState drain =
        two_phase_fluid_endpoint_state(p.drain_out, candidate);
    const core::NodeState feedwater_in =
        two_phase_fluid_endpoint_state(p.feedwater_in, candidate);
    const core::NodeState feedwater_out =
        two_phase_fluid_endpoint_state(p.feedwater_out, candidate);
    if (!(steam.pressure_pa > now.pressure_pa) ||
        !(now.pressure_pa > drain.pressure_pa) ||
        !(feedwater_in.pressure_pa > feedwater_out.pressure_pa)) {
        throw std::out_of_range(
            "dynamic closed-feedwater-heater requires forward positive "
            "pressure drops");
    }

    const MixtureState steam_state = evaluate_mixture(steam, properties);
    const MixtureState feedwater_state =
        evaluate_mixture(feedwater_in, properties);
    if (steam_state.vapor_mass_fraction <
            p.minimum_extraction_steam_quality ||
        feedwater_state.liquid_mass_fraction <
            p.minimum_feedwater_liquid_mass_fraction) {
        throw std::out_of_range(
            "dynamic closed-feedwater-heater inlet phase state is outside "
            "its limit");
    }

    const double steam_flow_value = dynamic_value_at(p, candidate, 0U);
    const double drain_flow_value = dynamic_value_at(p, candidate, 1U);
    const double feedwater_inlet_flow_value =
        dynamic_value_at(p, candidate, 2U);
    const double feedwater_outlet_flow_value =
        dynamic_value_at(p, candidate, 3U);
    if (steam_flow_value < 0.0 ||
        steam_flow_value > p.maximum_extraction_steam_mass_flow_kg_s ||
        drain_flow_value < 0.0 ||
        drain_flow_value > p.maximum_drain_mass_flow_kg_s ||
        feedwater_inlet_flow_value < 0.0 ||
        feedwater_inlet_flow_value > p.maximum_feedwater_mass_flow_kg_s ||
        feedwater_outlet_flow_value > p.maximum_feedwater_mass_flow_kg_s) {
        throw std::out_of_range(
            "dynamic closed-feedwater-heater actual flow exceeds its limit");
    }
    if (!(feedwater_outlet_flow_value > 1.0e-9)) {
        throw std::out_of_range(
            "dynamic closed-feedwater-heater feedwater flow must remain "
            "positive");
    }

    const double steam_capacity =
        p.design_extraction_steam_mass_flow_kg_s * std::sqrt(
            (steam.pressure_pa - now.pressure_pa) /
                p.design_steam_side_pressure_drop_pa *
            p.design_extraction_steam_temperature_k /
                steam_state.vapor.temperature_k);
    const double drain_capacity = drain_valve_opening *
        p.design_drain_mass_flow_kg_s * std::sqrt(
            (now.pressure_pa - drain.pressure_pa) /
            p.design_drain_pressure_drop_pa);
    const double feedwater_capacity = p.design_feedwater_mass_flow_kg_s *
        std::sqrt(
            (feedwater_in.pressure_pa - feedwater_out.pressure_pa) /
            p.design_feedwater_pressure_drop_pa);
    // Capacity is the RHS of a pressure/flow equation, not the candidate's
    // actual flow. Rejecting it at a default valve opening prevents Newton
    // from evaluating valid controlled states (and rejects them before the
    // scenario can apply its smaller opening). Actual flow limits above and
    // the unmodified capacity residual still reject out-of-range solutions.
    if (!std::isfinite(steam_capacity) || !std::isfinite(drain_capacity) ||
        !std::isfinite(feedwater_capacity)) {
        throw std::out_of_range(
            "dynamic closed-feedwater-heater pressure capacity is not finite");
    }

    const auto saturation = properties.evaluate_saturation(now.pressure_pa);
    const auto saturated_liquid = properties.evaluate({
        thermo::Phase::liquid, now.pressure_pa, saturation.liquid_enthalpy_j_kg});
    // Condensate is formed at the shell saturation/subcooling reference,
    // then mixes with the stored liquid. Using the *current pool enthalpy*
    // here makes its energy equation redundant for a dry-steam inlet and
    // prevents cold liquid from warming as steam condenses. This lumped
    // closure reuses the declared drain subcooling (no new tuning constant).
    const double condensate_formation_enthalpy = saturation.liquid_enthalpy_j_kg -
        saturated_liquid.specific_heat_cp_j_kg_k * p.drain_subcooling_k;
    const double latent_heat_j_kg =
        now.vapor_enthalpy_j_kg - condensate_formation_enthalpy;
    if (!(condensate_formation_enthalpy > 0.0) || !(latent_heat_j_kg > 0.0)) {
        throw std::out_of_range("dynamic closed-feedwater-heater condensate formation enthalpy is invalid");
    }
    const double reference_capacity_w_k =
        p.design_feedwater_mass_flow_kg_s * 4200.0;
    const double effectiveness =
        std::min(0.999, p.condensation_effectiveness);
    const double conductance_w_k =
        -std::log(1.0 - effectiveness) * reference_capacity_w_k;
    const double temperature_head_k = std::max(
        0.0, saturation.temperature_k - feedwater_state.temperature_k);
    const double raw_heat_transfer_w =
        conductance_w_k * temperature_head_k;
    const double feedwater_capacity_w_k = feedwater_outlet_flow_value *
        std::max(100.0, feedwater_state.liquid.specific_heat_cp_j_kg_k);
    const double terminal_limit_w = feedwater_capacity_w_k * std::max(
        0.0,
        saturation.temperature_k -
            p.minimum_terminal_temperature_difference_k -
            feedwater_state.temperature_k);
    const double outlet_temperature_limit_w = feedwater_capacity_w_k *
        std::max(
            0.0,
            p.maximum_feedwater_outlet_temperature_k -
                feedwater_state.temperature_k);
    const double steam_flow_limit_w = std::max(
        0.0,
        steam_flow_value * steam_state.vapor_mass_fraction *
            latent_heat_j_kg);
    const double heat_transfer = std::clamp(
        std::min({raw_heat_transfer_w, terminal_limit_w,
                  outlet_temperature_limit_w, steam_flow_limit_w}),
        0.0,
        steam_flow_limit_w);
    const double condensation_mass_flow =
        heat_transfer / latent_heat_j_kg;
    const double feedwater_outlet_enthalpy =
        feedwater_state.enthalpy_j_kg +
        heat_transfer / feedwater_outlet_flow_value;
    const OutletSplit feedwater_outlet_split = evaluate_outlet_split(
        feedwater_out.pressure_pa,
        feedwater_outlet_enthalpy,
        properties);
    const OutletSplit drain_split = evaluate_outlet_split(
        drain.pressure_pa, now.liquid_enthalpy_j_kg, properties);
    const double terminal_difference = saturation.temperature_k -
        feedwater_outlet_split.temperature_k;
    if (drain_split.vapor_mass_fraction >
            p.maximum_drain_vapor_mass_fraction ||
        feedwater_outlet_split.liquid_mass_fraction <
            p.minimum_feedwater_liquid_mass_fraction ||
        feedwater_outlet_split.temperature_k >
            p.maximum_feedwater_outlet_temperature_k + 1.0e-6 ||
        terminal_difference + 1.0e-6 <
            p.minimum_terminal_temperature_difference_k) {
        throw std::out_of_range(
            "dynamic closed-feedwater-heater outlet state is outside its "
            "limit");
    }

    DynamicEvaluationProjection result;
    auto& residuals = result.residuals;
    const auto set_stream = [&residuals](
        const EndpointOrdinal endpoint,
        const double sign,
        const double flow,
        const double quality,
        const double vapor_h,
        const double liquid_h) {
        residuals[endpoint_projection_index(endpoint, 0U)] =
            sign * flow * quality;
        residuals[endpoint_projection_index(endpoint, 1U)] =
            sign * flow * (1.0 - quality);
        residuals[endpoint_projection_index(endpoint, 2U)] =
            sign * flow * quality * vapor_h;
        residuals[endpoint_projection_index(endpoint, 3U)] =
            sign * flow * (1.0 - quality) * liquid_h;
    };
    set_stream(
        EndpointOrdinal::extraction_steam_in, 1.0, steam_flow_value,
        steam_state.vapor_mass_fraction, steam.vapor_enthalpy_j_kg,
        steam.liquid_enthalpy_j_kg);
    set_stream(
        EndpointOrdinal::drain_out, -1.0, drain_flow_value,
        drain_split.vapor_mass_fraction, drain_split.vapor_enthalpy_j_kg,
        drain_split.liquid_enthalpy_j_kg);
    set_stream(
        EndpointOrdinal::feedwater_in, 1.0, feedwater_inlet_flow_value,
        feedwater_state.vapor_mass_fraction,
        feedwater_in.vapor_enthalpy_j_kg,
        feedwater_in.liquid_enthalpy_j_kg);
    set_stream(
        EndpointOrdinal::feedwater_out, -1.0, feedwater_outlet_flow_value,
        feedwater_outlet_split.vapor_mass_fraction,
        feedwater_outlet_split.vapor_enthalpy_j_kg,
        feedwater_outlet_split.liquid_enthalpy_j_kg);

    const double inverse_step = 1.0 / step_s;
    const double vapor_mass_storage_rate =
        (now.vapor_mass_kg - old.vapor_mass_kg) * inverse_step;
    const double liquid_mass_storage_rate =
        (now.liquid_mass_kg - old.liquid_mass_kg) * inverse_step;
    const double vapor_energy_storage_rate =
        (now.vapor_internal_energy_j - old.vapor_internal_energy_j) *
        inverse_step;
    const double liquid_energy_storage_rate =
        (now.liquid_internal_energy_j - old.liquid_internal_energy_j) *
        inverse_step;
    residuals[local_projection_index(0U)] =
        steam_flow_value - steam_capacity;
    residuals[local_projection_index(1U)] =
        drain_flow_value - drain_capacity;
    residuals[local_projection_index(2U)] =
        feedwater_inlet_flow_value - feedwater_capacity;
    residuals[local_projection_index(3U)] =
        feedwater_inlet_flow_value - feedwater_outlet_flow_value;
    residuals[local_projection_index(4U)] =
        vapor_mass_storage_rate -
        steam_flow_value * steam_state.vapor_mass_fraction +
        condensation_mass_flow;
    residuals[local_projection_index(5U)] =
        liquid_mass_storage_rate -
        steam_flow_value * steam_state.liquid_mass_fraction -
        condensation_mass_flow + drain_flow_value;
    residuals[local_projection_index(6U)] =
        vapor_energy_storage_rate -
        steam_flow_value * steam_state.vapor_mass_fraction *
            steam.vapor_enthalpy_j_kg +
        condensation_mass_flow * now.vapor_enthalpy_j_kg;
    residuals[local_projection_index(7U)] =
        liquid_energy_storage_rate -
        steam_flow_value * steam_state.liquid_mass_fraction *
            steam.liquid_enthalpy_j_kg -
        condensation_mass_flow * condensate_formation_enthalpy +
        drain_flow_value * now.liquid_enthalpy_j_kg;

    const double total_mass_storage_rate =
        vapor_mass_storage_rate + liquid_mass_storage_rate;
    const double total_energy_storage_rate =
        vapor_energy_storage_rate + liquid_energy_storage_rate;
    result.value = {
        .extraction_steam_mass_flow_kg_s = steam_flow_value,
        .extraction_steam_vapor_mass_fraction =
            steam_state.vapor_mass_fraction,
        .extraction_steam_temperature_k = steam_state.temperature_k,
        .drain_mass_flow_kg_s = drain_flow_value,
        .drain_enthalpy_j_kg = now.liquid_enthalpy_j_kg,
        .drain_temperature_k = drain_split.temperature_k,
        .drain_vapor_mass_fraction = drain_split.vapor_mass_fraction,
        .feedwater_inlet_mass_flow_kg_s = feedwater_inlet_flow_value,
        .feedwater_outlet_mass_flow_kg_s = feedwater_outlet_flow_value,
        .feedwater_inlet_enthalpy_j_kg = feedwater_state.enthalpy_j_kg,
        .feedwater_outlet_enthalpy_j_kg = feedwater_outlet_enthalpy,
        .feedwater_inlet_temperature_k = feedwater_state.temperature_k,
        .feedwater_outlet_temperature_k =
            feedwater_outlet_split.temperature_k,
        .feedwater_outlet_liquid_mass_fraction =
            feedwater_outlet_split.liquid_mass_fraction,
        .heat_transfer_w = heat_transfer,
        .terminal_temperature_difference_k = terminal_difference,
        .steam_capacity_mass_flow_kg_s = steam_capacity,
        .feedwater_capacity_mass_flow_kg_s = feedwater_capacity,
        .steam_capacity_residual_kg_s = steam_flow_value - steam_capacity,
        .steam_mass_balance_residual_kg_s =
            total_mass_storage_rate - steam_flow_value + drain_flow_value,
        .feedwater_capacity_residual_kg_s =
            feedwater_inlet_flow_value - feedwater_capacity,
        .feedwater_mass_balance_residual_kg_s =
            feedwater_inlet_flow_value - feedwater_outlet_flow_value,
        .total_mass_balance_residual_kg_s =
            total_mass_storage_rate - steam_flow_value + drain_flow_value,
        .total_energy_balance_residual_w =
            total_energy_storage_rate + heat_transfer -
            steam_flow_value * steam_state.enthalpy_j_kg +
            drain_flow_value * now.liquid_enthalpy_j_kg,
        .dynamic_shell_enabled = true,
        .shell_pressure_pa = now.pressure_pa,
        .shell_saturation_temperature_k = saturation.temperature_k,
        .drain_liquid_level_m = now.drain_level_m,
        .drain_liquid_level_fraction =
            (now.drain_level_m - p.minimum_drain_level_m) /
            (p.maximum_drain_level_m - p.minimum_drain_level_m),
        .shell_liquid_mass_kg = now.liquid_mass_kg,
        .shell_vapor_mass_kg = now.vapor_mass_kg,
        .shell_total_fluid_mass_kg = now.total_mass_kg,
        .shell_total_internal_energy_j = now.total_internal_energy_j,
        .shell_total_mass_storage_rate_kg_s = total_mass_storage_rate,
        .shell_total_energy_storage_rate_w = total_energy_storage_rate,
        .shell_liquid_enthalpy_j_kg = now.liquid_enthalpy_j_kg,
        .shell_vapor_enthalpy_j_kg = now.vapor_enthalpy_j_kg,
        .condensation_mass_flow_kg_s = condensation_mass_flow,
        .drain_valve_opening = drain_valve_opening,
        .drain_capacity_mass_flow_kg_s = drain_capacity,
    };
    return result;
}

DynamicEvaluationProjection evaluate_dynamic_projection_with_old_state(
    const ClosedFeedwaterHeaterParameters& p,
    const DynamicShellStoredState& old,
    const core::ModelState& candidate,
    const double step_s,
    const double drain_valve_opening,
    const thermo::PhasePropertyBackend& properties) {
    const DynamicShellStoredState now =
        dynamic_shell_state(p, candidate, properties);
    return evaluate_dynamic_projection_with_shell_states(
        p, old, now, candidate, step_s, drain_valve_opening, properties);
}

DynamicEvaluationProjection evaluate_dynamic_projection(
    const ClosedFeedwaterHeaterParameters& p,
    const core::ModelState& previous,
    const core::ModelState& candidate,
    const double step_s,
    const double drain_valve_opening,
    const thermo::PhasePropertyBackend& properties) {
    const DynamicShellStoredState old =
        dynamic_shell_state(p, previous, properties);
    return evaluate_dynamic_projection_with_old_state(
        p, old, candidate, step_s, drain_valve_opening, properties);
}

double dynamic_coordinate_value(
    const ClosedFeedwaterHeaterParameters& p,
    const core::ModelState& state,
    const std::size_t coordinate) {
    if (coordinate < steam_flow) {
        return coordinate_value(p, state, coordinate);
    }
    return dynamic_value_at(p, state, coordinate - steam_flow);
}

void perturb_dynamic_coordinate(
    const ClosedFeedwaterHeaterParameters& p,
    core::ModelState& state,
    const std::size_t coordinate,
    const double delta) {
    if (coordinate < steam_flow) {
        perturb_coordinate(p, state, coordinate, delta);
        return;
    }
    state.device_values[
        p.extraction_steam_mass_flow_device_value +
        (coordinate - steam_flow)] += delta;
}

double dynamic_perturbation_step(
    const ClosedFeedwaterHeaterParameters& p,
    const core::ModelState& state,
    const std::size_t coordinate) {
    if (coordinate < steam_flow) {
        return perturbation_step(p, state, coordinate);
    }
    const double value = dynamic_coordinate_value(p, state, coordinate);
    if (coordinate == steam_flow + dynamic_shell_pressure_offset) {
        return std::max(1.0, std::abs(value) * 1.0e-7);
    }
    if (coordinate == steam_flow + dynamic_drain_level_offset) {
        return std::max(1.0e-7, std::abs(value) * 1.0e-7);
    }
    if (coordinate == steam_flow + dynamic_shell_liquid_enthalpy_offset ||
        coordinate == steam_flow + dynamic_shell_vapor_enthalpy_offset) {
        return std::max(0.01, std::abs(value) * 1.0e-8);
    }
    return std::max(1.0e-8, std::abs(value) * 1.0e-7);
}

std::optional<DynamicEvaluationProjection> try_evaluate_dynamic_projection(
    const ClosedFeedwaterHeaterParameters& p,
    const core::ModelState& previous,
    const core::ModelState& candidate,
    const double step_s,
    const double drain_valve_opening,
    const thermo::PhasePropertyBackend& properties) noexcept {
    try {
        return evaluate_dynamic_projection(
            p, previous, candidate, step_s, drain_valve_opening, properties);
    } catch (...) {
        return std::nullopt;
    }
}

std::optional<DynamicEvaluationProjection>
try_evaluate_dynamic_projection_with_old_state(
    const ClosedFeedwaterHeaterParameters& p,
    const DynamicShellStoredState& old,
    const core::ModelState& candidate,
    const double step_s,
    const double drain_valve_opening,
    const thermo::PhasePropertyBackend& properties) noexcept {
    try {
        return evaluate_dynamic_projection_with_old_state(
            p, old, candidate, step_s, drain_valve_opening, properties);
    } catch (...) {
        return std::nullopt;
    }
}

std::optional<DynamicEvaluationProjection>
try_evaluate_dynamic_projection_with_shell_states(
    const ClosedFeedwaterHeaterParameters& p,
    const DynamicShellStoredState& old,
    const DynamicShellStoredState& now,
    const core::ModelState& candidate,
    const double step_s,
    const double drain_valve_opening,
    const thermo::PhasePropertyBackend& properties) noexcept {
    try {
        return evaluate_dynamic_projection_with_shell_states(
            p, old, now, candidate, step_s, drain_valve_opening, properties);
    } catch (...) {
        return std::nullopt;
    }
}

class CompiledDynamicClosedFeedwaterHeaterBlock final
    : public solver::CompiledEquationBlock {
public:
    CompiledDynamicClosedFeedwaterHeaterBlock(
        ClosedFeedwaterHeaterParameters parameters,
        solver::EquationBlockDescriptor descriptor,
        const solver::EquationBlockLocation location,
        const solver::CscPattern& pattern)
        : parameters_(std::move(parameters)),
          descriptor_(std::move(descriptor)),
          location_(location),
          properties_(parameters_.extraction_steam_in.phase_property_backend !=
                  nullptr
              ? parameters_.extraction_steam_in.phase_property_backend
              : thermo::default_water_steam_phase_property_backend()) {
        if (parameters_.extraction_steam_mass_flow_device_value !=
            location_.device_value_begin) {
            throw std::logic_error(
                "dynamic closed-feedwater-heater coordinates are misaligned");
        }
        endpoint_rows_ = {
            endpoint_rows(parameters_.extraction_steam_in, pattern.layout()),
            endpoint_rows(parameters_.drain_out, pattern.layout()),
            endpoint_rows(parameters_.feedwater_in, pattern.layout()),
            endpoint_rows(parameters_.feedwater_out, pattern.layout()),
        };
        columns_ = {
            endpoint_column(parameters_.extraction_steam_in, pattern.layout(), 0U),
            endpoint_column(parameters_.extraction_steam_in, pattern.layout(), 1U),
            endpoint_column(parameters_.extraction_steam_in, pattern.layout(), 2U),
            endpoint_column(parameters_.extraction_steam_in, pattern.layout(), 3U),
            endpoint_column(parameters_.drain_out, pattern.layout(), 0U),
            endpoint_column(parameters_.feedwater_in, pattern.layout(), 0U),
            endpoint_column(parameters_.feedwater_in, pattern.layout(), 1U),
            endpoint_column(parameters_.feedwater_in, pattern.layout(), 2U),
            endpoint_column(parameters_.feedwater_in, pattern.layout(), 3U),
            endpoint_column(parameters_.feedwater_out, pattern.layout(), 0U),
            location_.global_variable_begin,
            location_.global_variable_begin + 1U,
            location_.global_variable_begin + 2U,
            location_.global_variable_begin + 3U,
            location_.global_variable_begin + 4U,
            location_.global_variable_begin + 5U,
            location_.global_variable_begin + 6U,
            location_.global_variable_begin + 7U,
        };
        for (std::size_t row = 0U; row < dynamic_projection_count; ++row) {
            const std::size_t global_row = row < endpoint_count * endpoint_width
                ? endpoint_rows_[row / endpoint_width][row % endpoint_width]
                : location_.global_equation_begin +
                    (row - endpoint_count * endpoint_width);
            rows_[row] = global_row;
            for (std::size_t column = 0U;
                 column < dynamic_derivative_count; ++column) {
                slots_[row][column] = required_slot(
                    pattern, global_row, columns_[column]);
            }
        }
    }

    [[nodiscard]] const solver::EquationBlockDescriptor& descriptor()
        const noexcept override { return descriptor_; }
    [[nodiscard]] solver::EquationBlockLocation location()
        const noexcept override { return location_; }

    void initialize_inputs(
        const core::ModelState& initial,
        const std::span<double> inputs) const override {
        if (inputs.size() != 1U ||
            parameters_.extraction_steam_mass_flow_device_value +
                    dynamic_local_equation_count >
                initial.device_values.size()) {
            throw std::invalid_argument(
                "dynamic closed-feedwater-heater initial shape is invalid");
        }
        inputs[0] = parameters_.default_drain_valve_opening;
        if (!state_is_valid_for_step(initial, initial, 0.02)) {
            throw std::out_of_range(
                "dynamic closed-feedwater-heater initial state is invalid: "+validation_detail_);
        }
    }

    [[nodiscard]] bool input_is_valid(
        const std::size_t input_index,
        const double value) const noexcept override {
        return input_index == 0U && std::isfinite(value) &&
            value >= 0.0 && value <= 1.0;
    }

    void update_scales(
        const core::ModelState&,
        const double step_s,
        const std::span<double> row_scales,
        const std::span<double> column_scales) const override {
        if (!std::isfinite(step_s) || step_s <= 0.0 ||
            row_scales.size() <
                location_.global_equation_begin +
                    dynamic_local_equation_count ||
            column_scales.size() <
                location_.global_variable_begin +
                    dynamic_local_equation_count) {
            throw std::invalid_argument(
                "dynamic closed-feedwater-heater scale context is invalid");
        }
        const double shell_flow_scale = std::max(
            parameters_.maximum_extraction_steam_mass_flow_kg_s,
            parameters_.maximum_drain_mass_flow_kg_s);
        const double power_scale = shell_flow_scale * 3.0e6;
        const std::array<double, dynamic_local_equation_count> rows{
            parameters_.maximum_extraction_steam_mass_flow_kg_s,
            parameters_.maximum_drain_mass_flow_kg_s,
            parameters_.maximum_feedwater_mass_flow_kg_s,
            parameters_.maximum_feedwater_mass_flow_kg_s,
            shell_flow_scale,
            shell_flow_scale,
            power_scale,
            power_scale,
        };
        const std::array<double, dynamic_local_equation_count> columns{
            parameters_.maximum_extraction_steam_mass_flow_kg_s,
            parameters_.maximum_drain_mass_flow_kg_s,
            parameters_.maximum_feedwater_mass_flow_kg_s,
            parameters_.maximum_feedwater_mass_flow_kg_s,
            parameters_.nominal_shell_pressure_pa,
            parameters_.nominal_drain_level_m,
            1.0e6,
            3.0e6,
        };
        for (std::size_t index = 0U;
             index < dynamic_local_equation_count; ++index) {
            row_scales[location_.global_equation_begin + index] = rows[index];
            column_scales[location_.global_variable_begin + index] =
                columns[index];
        }
    }

    void accumulate_flow_local_loss(
        const core::ModelState&,
        const std::span<double>) const override {}

    void assemble(
        const solver::EquationBlockAssemblyContext& context,
        solver::SparseSystem& system) const override {
        if (context.inputs.size() != 1U ||
            !input_is_valid(0U, context.inputs[0])) {
            throw std::invalid_argument(
                "dynamic closed-feedwater-heater input is invalid");
        }
        DynamicShellStoredState old;
        DynamicShellStoredState now;
        if (validated_step_evaluation_.has_value() &&
            retained_shell_state_matches(
                parameters_, context.previous,
                validated_step_evaluation_->old) &&
            retained_shell_state_matches(
                parameters_, context.candidate,
                validated_step_evaluation_->now)) {
            old = std::move(validated_step_evaluation_->old);
            now = std::move(validated_step_evaluation_->now);
            validated_step_evaluation_.reset();
        } else {
            validated_step_evaluation_.reset();
            old = dynamic_shell_state(
                parameters_, context.previous, *properties_);
            now = dynamic_shell_state(
                parameters_, context.candidate, *properties_);
        }
        // Candidate validation may use the state-only overload, where the
        // candidate is also supplied as the previous state.  Reusing that
        // projection here would remove the physical storage derivatives from
        // the actual time step.  Reuse only the property-rich shell states
        // after matching both sides of the step, and always rebuild the
        // input-dependent residual projection for the assembly context.
        const DynamicEvaluationProjection baseline =
            evaluate_dynamic_projection_with_shell_states(
                parameters_, old, now, context.candidate, context.step_s,
                context.inputs[0], *properties_);
        for (std::size_t row = 0U; row < dynamic_projection_count; ++row) {
            system.add_residual(rows_[row], baseline.residuals[row]);
        }
        for (std::size_t column = 0U;
             column < dynamic_derivative_count; ++column) {
            std::array<double, dynamic_projection_count>
                exact_flow_derivatives{};
            bool has_exact_flow_derivative = false;
            const auto copy_stream_derivative = [&](
                const EndpointOrdinal endpoint,
                const double flow) {
                if (!(std::abs(flow) > 1.0e-12)) return false;
                for (std::size_t item = 0U; item < endpoint_width; ++item) {
                    const std::size_t row =
                        endpoint_projection_index(endpoint, item);
                    exact_flow_derivatives[row] =
                        baseline.residuals[row] / flow;
                }
                return true;
            };
            if (column == steam_flow + 1U) {
                const double flow = baseline.value.drain_mass_flow_kg_s;
                has_exact_flow_derivative = copy_stream_derivative(
                    EndpointOrdinal::drain_out, flow);
                if (has_exact_flow_derivative) {
                    exact_flow_derivatives[local_projection_index(1U)] = 1.0;
                    exact_flow_derivatives[local_projection_index(5U)] = 1.0;
                    exact_flow_derivatives[local_projection_index(7U)] =
                        baseline.value.drain_enthalpy_j_kg;
                }
            } else if (column == steam_flow + 2U) {
                const double flow =
                    baseline.value.feedwater_inlet_mass_flow_kg_s;
                has_exact_flow_derivative = copy_stream_derivative(
                    EndpointOrdinal::feedwater_in, flow);
                if (has_exact_flow_derivative) {
                    exact_flow_derivatives[local_projection_index(2U)] = 1.0;
                    exact_flow_derivatives[local_projection_index(3U)] = 1.0;
                }
            }
            if (has_exact_flow_derivative) {
                for (std::size_t row = 0U;
                     row < dynamic_projection_count; ++row) {
                    system.add_jacobian(
                        slots_[row][column], exact_flow_derivatives[row]);
                }
                continue;
            }
            const double step = dynamic_perturbation_step(
                parameters_, context.candidate, column);
            core::ModelState plus = context.candidate;
            perturb_dynamic_coordinate(parameters_, plus, column, step);
            const bool shell_state_is_unchanged =
                column < steam_flow + dynamic_shell_pressure_offset;
            const auto plus_value = shell_state_is_unchanged
                ? try_evaluate_dynamic_projection_with_shell_states(
                    parameters_, old, now, plus, context.step_s,
                    context.inputs[0], *properties_)
                : try_evaluate_dynamic_projection_with_old_state(
                    parameters_, old, plus, context.step_s,
                    context.inputs[0], *properties_);
            std::optional<DynamicEvaluationProjection> minus_value;
            if (!plus_value.has_value()) {
                core::ModelState minus = context.candidate;
                perturb_dynamic_coordinate(parameters_, minus, column, -step);
                minus_value = shell_state_is_unchanged
                    ? try_evaluate_dynamic_projection_with_shell_states(
                        parameters_, old, now, minus, context.step_s,
                        context.inputs[0], *properties_)
                    : try_evaluate_dynamic_projection_with_old_state(
                        parameters_, old, minus, context.step_s,
                        context.inputs[0], *properties_);
            }
            if (!plus_value.has_value() && !minus_value.has_value()) {
                throw std::out_of_range(
                    "dynamic closed-feedwater-heater Jacobian perturbation "
                    "left its domain");
            }
            for (std::size_t row = 0U; row < dynamic_projection_count; ++row) {
                const double derivative = plus_value.has_value()
                    ? (plus_value->residuals[row] -
                       baseline.residuals[row]) / step
                    : (baseline.residuals[row] -
                       minus_value->residuals[row]) / step;
                system.add_jacobian(slots_[row][column], derivative);
            }
        }
    }

    [[nodiscard]] bool state_is_valid(
        const core::ModelState& candidate) const noexcept override {
        return state_is_valid_for_step(candidate, candidate, 0.02);
    }

    [[nodiscard]] bool state_is_valid_for_step(
        const core::ModelState& previous,
        const core::ModelState& candidate,
        const double step_s) const noexcept override {
        discard_step_validation_cache();
        validation_detail_.clear();
        try {
            RetainedDynamicStepEvaluation retained;
            retained.old = dynamic_shell_state(
                parameters_, previous, *properties_);
            retained.now = dynamic_shell_state(
                parameters_, candidate, *properties_);
            retained.default_input_projection =
                evaluate_dynamic_projection_with_shell_states(
                    parameters_, retained.old, retained.now, candidate, step_s,
                    parameters_.default_drain_valve_opening, *properties_);
            const auto& result = retained.default_input_projection.value;
            const bool valid =
                result.extraction_steam_mass_flow_kg_s >= 0.0 &&
                result.extraction_steam_mass_flow_kg_s <=
                    parameters_.maximum_extraction_steam_mass_flow_kg_s &&
                result.drain_mass_flow_kg_s >= 0.0 &&
                result.drain_mass_flow_kg_s <=
                    parameters_.maximum_drain_mass_flow_kg_s &&
                result.feedwater_inlet_mass_flow_kg_s >= 0.0 &&
                result.feedwater_inlet_mass_flow_kg_s <=
                    parameters_.maximum_feedwater_mass_flow_kg_s &&
                result.feedwater_outlet_mass_flow_kg_s >= 0.0 &&
                result.feedwater_outlet_mass_flow_kg_s <=
                    parameters_.maximum_feedwater_mass_flow_kg_s &&
                result.shell_pressure_pa >=
                    parameters_.minimum_shell_pressure_pa &&
                result.shell_pressure_pa <=
                    parameters_.maximum_shell_pressure_pa &&
                result.drain_liquid_level_m >=
                    parameters_.minimum_drain_level_m &&
                result.drain_liquid_level_m <=
                    parameters_.maximum_drain_level_m;
            if (valid) {
                validated_step_evaluation_ = std::move(retained);
            } else {
                validation_detail_="actual flow, shell pressure or liquid level is outside its declared range";
            }
            return valid;
        } catch (const std::exception& error) {
            try { validation_detail_=error.what(); } catch (...) {}
            return false;
        } catch (...) {
            return false;
        }
    }

    [[nodiscard]] std::string state_validation_detail(
        const core::ModelState&) const override { return validation_detail_; }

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
                "dynamic closed-feedwater-heater sparse entry was not "
                "declared");
        }
        return *slot;
    }

    ClosedFeedwaterHeaterParameters parameters_;
    solver::EquationBlockDescriptor descriptor_;
    solver::EquationBlockLocation location_;
    std::array<std::array<std::size_t, endpoint_width>, endpoint_count>
        endpoint_rows_{};
    std::array<std::size_t, dynamic_projection_count> rows_{};
    std::array<std::size_t, dynamic_derivative_count> columns_{};
    std::array<
        std::array<std::size_t, dynamic_derivative_count>,
        dynamic_projection_count> slots_{};
    std::shared_ptr<const thermo::PhasePropertyBackend> properties_;
    mutable std::optional<RetainedDynamicStepEvaluation>
        validated_step_evaluation_;
    mutable std::string validation_detail_;
};

class CompiledClosedFeedwaterHeaterBlock final
    : public solver::CompiledEquationBlock {
public:
    CompiledClosedFeedwaterHeaterBlock(
        ClosedFeedwaterHeaterParameters parameters,
        solver::EquationBlockDescriptor descriptor,
        const solver::EquationBlockLocation location,
        const solver::CscPattern& pattern)
        : parameters_(std::move(parameters)),
          descriptor_(std::move(descriptor)),
          location_(location),
          properties_(parameters_.extraction_steam_in.phase_property_backend != nullptr
                  ? parameters_.extraction_steam_in.phase_property_backend
                  : thermo::default_water_steam_phase_property_backend()) {
        if (parameters_.extraction_steam_mass_flow_device_value !=
            location_.device_value_begin) {
            throw std::logic_error(
                "closed-feedwater-heater coordinates are misaligned");
        }
        endpoint_rows_ = {
            endpoint_rows(parameters_.extraction_steam_in, pattern.layout()),
            endpoint_rows(parameters_.drain_out, pattern.layout()),
            endpoint_rows(parameters_.feedwater_in, pattern.layout()),
            endpoint_rows(parameters_.feedwater_out, pattern.layout()),
        };
        columns_ = {
            endpoint_column(parameters_.extraction_steam_in, pattern.layout(), 0U),
            endpoint_column(parameters_.extraction_steam_in, pattern.layout(), 1U),
            endpoint_column(parameters_.extraction_steam_in, pattern.layout(), 2U),
            endpoint_column(parameters_.extraction_steam_in, pattern.layout(), 3U),
            endpoint_column(parameters_.drain_out, pattern.layout(), 0U),
            endpoint_column(parameters_.feedwater_in, pattern.layout(), 0U),
            endpoint_column(parameters_.feedwater_in, pattern.layout(), 1U),
            endpoint_column(parameters_.feedwater_in, pattern.layout(), 2U),
            endpoint_column(parameters_.feedwater_in, pattern.layout(), 3U),
            endpoint_column(parameters_.feedwater_out, pattern.layout(), 0U),
            location_.global_variable_begin,
            location_.global_variable_begin + 1U,
            location_.global_variable_begin + 2U,
            location_.global_variable_begin + 3U,
        };
        for (std::size_t row = 0U; row < projection_count; ++row) {
            const std::size_t global_row = row < endpoint_count * endpoint_width
                ? endpoint_rows_[row / endpoint_width][row % endpoint_width]
                : location_.global_equation_begin +
                    (row - endpoint_count * endpoint_width);
            rows_[row] = global_row;
            for (std::size_t column = 0U; column < derivative_count; ++column) {
                slots_[row][column] = required_slot(
                    pattern, global_row, columns_[column]);
            }
        }
    }

    [[nodiscard]] const solver::EquationBlockDescriptor& descriptor()
        const noexcept override { return descriptor_; }
    [[nodiscard]] solver::EquationBlockLocation location()
        const noexcept override { return location_; }

    void initialize_inputs(
        const core::ModelState& initial,
        const std::span<double> inputs) const override {
        if (initial.device_values.size() <=
                parameters_.feedwater_outlet_mass_flow_device_value ||
            !inputs.empty()) {
            throw std::invalid_argument(
                "closed-feedwater-heater initial shape is invalid");
        }
    }

    [[nodiscard]] bool input_is_valid(
        const std::size_t,
        const double) const noexcept override { return false; }

    void update_scales(
        const core::ModelState& previous,
        const double step_s,
        const std::span<double> row_scales,
        const std::span<double> column_scales) const override {
        if (!std::isfinite(step_s) || step_s <= 0.0 ||
            previous.device_values.size() <=
                parameters_.feedwater_outlet_mass_flow_device_value ||
            row_scales.size() <
                location_.global_equation_begin + local_equation_count ||
            column_scales.size() <
                location_.global_variable_begin + local_equation_count) {
            throw std::invalid_argument(
                "closed-feedwater-heater scale context is invalid");
        }
        for (std::size_t index = 0U; index < 2U; ++index) {
            row_scales[location_.global_equation_begin + index] =
                parameters_.maximum_extraction_steam_mass_flow_kg_s;
            column_scales[location_.global_variable_begin + index] =
                parameters_.maximum_extraction_steam_mass_flow_kg_s;
        }
        for (std::size_t index = 2U; index < local_equation_count; ++index) {
            row_scales[location_.global_equation_begin + index] =
                parameters_.maximum_feedwater_mass_flow_kg_s;
            column_scales[location_.global_variable_begin + index] =
                parameters_.maximum_feedwater_mass_flow_kg_s;
        }
    }

    void accumulate_flow_local_loss(
        const core::ModelState&,
        const std::span<double>) const override {}

    void assemble(
        const solver::EquationBlockAssemblyContext& context,
        solver::SparseSystem& system) const override {
        if (!context.inputs.empty()) {
            throw std::invalid_argument(
                "closed-feedwater-heater received unexpected inputs");
        }
        const EvaluationProjection baseline = evaluate_projection(
            parameters_, context.candidate, *properties_);
        for (std::size_t row = 0U; row < projection_count; ++row) {
            system.add_residual(rows_[row], baseline.residuals[row]);
        }
        for (std::size_t column = 0U; column < derivative_count; ++column) {
            const double step =
                perturbation_step(parameters_, context.candidate, column);
            core::ModelState plus = context.candidate;
            core::ModelState minus = context.candidate;
            perturb_coordinate(parameters_, plus, column, step);
            perturb_coordinate(parameters_, minus, column, -step);
            const auto plus_value = try_evaluate_projection(
                parameters_, plus, *properties_);
            const auto minus_value = try_evaluate_projection(
                parameters_, minus, *properties_);
            if (!plus_value.has_value() && !minus_value.has_value()) {
                throw std::out_of_range(
                    "closed-feedwater-heater Jacobian perturbation left its domain");
            }
            for (std::size_t row = 0U; row < projection_count; ++row) {
                const double derivative = plus_value.has_value() &&
                        minus_value.has_value()
                    ? (plus_value->residuals[row] -
                       minus_value->residuals[row]) / (2.0 * step)
                    : plus_value.has_value()
                        ? (plus_value->residuals[row] -
                           baseline.residuals[row]) / step
                        : (baseline.residuals[row] -
                           minus_value->residuals[row]) / step;
                system.add_jacobian(slots_[row][column], derivative);
            }
        }
    }

    [[nodiscard]] bool state_is_valid(
        const core::ModelState& candidate) const noexcept override {
        if (candidate.device_values.size() <=
            parameters_.feedwater_outlet_mass_flow_device_value) {
            return false;
        }
        const std::array<double, local_equation_count> flows{
            candidate.device_values[
                parameters_.extraction_steam_mass_flow_device_value],
            candidate.device_values[parameters_.drain_mass_flow_device_value],
            candidate.device_values[
                parameters_.feedwater_inlet_mass_flow_device_value],
            candidate.device_values[
                parameters_.feedwater_outlet_mass_flow_device_value],
        };
        for (std::size_t index = 0U; index < flows.size(); ++index) {
            const double maximum = index < 2U
                ? parameters_.maximum_extraction_steam_mass_flow_kg_s
                : parameters_.maximum_feedwater_mass_flow_kg_s;
            if (!std::isfinite(flows[index]) || flows[index] < 0.0 ||
                flows[index] > maximum) {
                return false;
            }
        }
        return try_evaluate_projection(
            parameters_, candidate, *properties_).has_value();
    }

private:
    static std::size_t required_slot(
        const solver::CscPattern& pattern,
        const std::size_t row,
        const std::size_t column) {
        const std::optional<std::size_t> slot = pattern.find_slot(row, column);
        if (!slot.has_value()) {
            throw std::logic_error(
                "closed-feedwater-heater sparse entry was not declared");
        }
        return *slot;
    }

    ClosedFeedwaterHeaterParameters parameters_;
    solver::EquationBlockDescriptor descriptor_;
    solver::EquationBlockLocation location_;
    std::array<std::array<std::size_t, endpoint_width>, endpoint_count>
        endpoint_rows_{};
    std::array<std::size_t, projection_count> rows_{};
    std::array<std::size_t, derivative_count> columns_{};
    std::array<std::array<std::size_t, derivative_count>, projection_count>
        slots_{};
    std::shared_ptr<const thermo::PhasePropertyBackend> properties_;
};

}  // namespace

ClosedFeedwaterHeaterEvaluation evaluate_closed_feedwater_heater(
    const ClosedFeedwaterHeaterParameters& parameters,
    const core::ModelState& candidate) {
    validate_parameters(parameters);
    const auto properties =
        parameters.extraction_steam_in.phase_property_backend != nullptr
        ? parameters.extraction_steam_in.phase_property_backend
        : thermo::default_water_steam_phase_property_backend();
    if (parameters.model == ClosedFeedwaterHeaterModel::dynamic_shell) {
        return evaluate_dynamic_projection(
            parameters, candidate, candidate, 0.02,
            parameters.default_drain_valve_opening, *properties).value;
    }
    return evaluate_projection(parameters, candidate, *properties).value;
}

ClosedFeedwaterHeaterEvaluation evaluate_closed_feedwater_heater(
    const ClosedFeedwaterHeaterParameters& parameters,
    const core::ModelState& previous,
    const core::ModelState& candidate,
    const double step_s,
    const double drain_valve_opening) {
    validate_parameters(parameters);
    const auto properties =
        parameters.extraction_steam_in.phase_property_backend != nullptr
        ? parameters.extraction_steam_in.phase_property_backend
        : thermo::default_water_steam_phase_property_backend();
    if (parameters.model == ClosedFeedwaterHeaterModel::dynamic_shell) {
        return evaluate_dynamic_projection(
            parameters, previous, candidate, step_s,
            drain_valve_opening, *properties).value;
    }
    return evaluate_projection(parameters, candidate, *properties).value;
}

ClosedFeedwaterHeaterEquationBlockDefinition::
    ClosedFeedwaterHeaterEquationBlockDefinition(
        ClosedFeedwaterHeaterParameters parameters)
    : parameters_(std::move(parameters)),
      descriptor_{
          .type_id = "closed_feedwater_heater_v1",
          .variables = {
              {.id = "extraction_steam_mass_flow_kg_s",
               .kind = solver::EquationVariableKind::algebraic,
               .nominal_scale =
                   parameters_.design_extraction_steam_mass_flow_kg_s,
               .minimum = 0.0,
               .maximum =
                   parameters_.maximum_extraction_steam_mass_flow_kg_s,
               .snapshot_required = true,
               .unit = "kg/s"},
              {.id = "drain_mass_flow_kg_s",
               .kind = solver::EquationVariableKind::algebraic,
               .nominal_scale =
                   parameters_.design_extraction_steam_mass_flow_kg_s,
               .minimum = 0.0,
               .maximum =
                   parameters_.maximum_extraction_steam_mass_flow_kg_s,
               .snapshot_required = true,
               .unit = "kg/s"},
              {.id = "feedwater_inlet_mass_flow_kg_s",
               .kind = solver::EquationVariableKind::algebraic,
               .nominal_scale = parameters_.design_feedwater_mass_flow_kg_s,
               .minimum = 0.0,
               .maximum = parameters_.maximum_feedwater_mass_flow_kg_s,
               .snapshot_required = true,
               .unit = "kg/s"},
              {.id = "feedwater_outlet_mass_flow_kg_s",
               .kind = solver::EquationVariableKind::algebraic,
               .nominal_scale = parameters_.design_feedwater_mass_flow_kg_s,
               .minimum = 0.0,
               .maximum = parameters_.maximum_feedwater_mass_flow_kg_s,
               .snapshot_required = true,
               .unit = "kg/s"},
          },
          .equation_count = local_equation_count,
      } {
    validate_parameters(parameters_);
    descriptor_.equation_ids = {
        "steam_side_pressure_capacity",
        "steam_side_mass_balance",
        "feedwater_side_pressure_capacity",
        "feedwater_side_mass_balance",
    };
    if (parameters_.model == ClosedFeedwaterHeaterModel::dynamic_shell) {
        descriptor_.variables.push_back({
            .id = "shell_pressure_pa",
            .kind = solver::EquationVariableKind::differential,
            .nominal_scale = parameters_.nominal_shell_pressure_pa,
            .minimum = parameters_.minimum_shell_pressure_pa,
            .maximum = parameters_.maximum_shell_pressure_pa,
            .snapshot_required = true,
            .unit = "Pa",
            .steady_state_storage_equation = 4U,
        });
        descriptor_.variables.push_back({
            .id = "drain_liquid_level_m",
            .kind = solver::EquationVariableKind::differential,
            .nominal_scale = parameters_.nominal_drain_level_m,
            .minimum = parameters_.minimum_drain_level_m,
            .maximum = parameters_.maximum_drain_level_m,
            .snapshot_required = true,
            .unit = "m",
            .steady_state_storage_equation = 5U,
        });
        descriptor_.variables.push_back({
            .id = "shell_liquid_enthalpy_j_kg",
            .kind = solver::EquationVariableKind::differential,
            .nominal_scale = 1.0e6,
            .minimum = 1.0,
            .maximum = 4.0e6,
            .snapshot_required = true,
            .unit = "J/kg",
            .steady_state_storage_equation = 7U,
        });
        descriptor_.variables.push_back({
            .id = "shell_vapor_enthalpy_j_kg",
            .kind = solver::EquationVariableKind::differential,
            .nominal_scale = 3.0e6,
            .minimum = 1.0,
            .maximum = 5.0e6,
            .snapshot_required = true,
            .unit = "J/kg",
            .steady_state_storage_equation = 6U,
        });
        descriptor_.equation_count = dynamic_local_equation_count;
        descriptor_.equation_ids = {
            "steam_side_pressure_capacity",
            "drain_valve_pressure_capacity",
            "feedwater_side_pressure_capacity",
            "feedwater_side_mass_balance",
            "shell_vapor_mass_balance",
            "shell_liquid_mass_balance",
            "shell_vapor_energy_balance",
            "shell_liquid_energy_balance",
        };
        descriptor_.inputs = {{
            .id = "drain_valve_opening_command",
            .nominal_scale = 1.0,
            .minimum = 0.0,
            .maximum = 1.0,
            .default_value = parameters_.default_drain_valve_opening,
            .unit = "1",
        }};
        descriptor_.control_measurements = {
            {.id = "drain_liquid_level_fraction",
             .minimum = 0.0,
             .maximum = 1.0,
             .unit = "1"},
            {.id = "feedwater_outlet_temperature_k",
             .minimum = 273.15,
             .maximum = parameters_.maximum_feedwater_outlet_temperature_k,
             .unit = "K"},
        };
    }
    solver::EquationBlockInternalSolvePartition partition;
    partition.variable_indices.resize(descriptor_.variables.size());
    partition.equation_indices.resize(descriptor_.equation_count);
    std::iota(
        partition.variable_indices.begin(),
        partition.variable_indices.end(),
        0U);
    std::iota(
        partition.equation_indices.begin(),
        partition.equation_indices.end(),
        0U);
    descriptor_.internal_solve_partition = std::move(partition);
}

double ClosedFeedwaterHeaterEquationBlockDefinition::control_measurement(
    const std::size_t measurement_index,
    const core::ModelState& committed) const {
    if (parameters_.model != ClosedFeedwaterHeaterModel::dynamic_shell ||
        measurement_index >= descriptor_.control_measurements.size()) {
        throw std::out_of_range(
            "closed-feedwater-heater measurement index is invalid");
    }
    const auto value = evaluate_closed_feedwater_heater(
        parameters_, committed, committed, 0.02,
        parameters_.default_drain_valve_opening);
    if (measurement_index == 0U) return value.drain_liquid_level_fraction;
    return measurement_index == 0U
        ? value.drain_liquid_level_fraction
        : value.feedwater_outlet_temperature_k;
}

const solver::EquationBlockDescriptor&
ClosedFeedwaterHeaterEquationBlockDefinition::descriptor()
    const noexcept {
    return descriptor_;
}

void ClosedFeedwaterHeaterEquationBlockDefinition::append_sparsity(
    const solver::EquationBlockLocation location,
    const solver::DofLayout& layout,
    std::vector<solver::SparseEntry>& entries) const {
    const std::array<std::array<std::size_t, endpoint_width>, endpoint_count>
        rows{
            endpoint_rows(parameters_.extraction_steam_in, layout),
            endpoint_rows(parameters_.drain_out, layout),
            endpoint_rows(parameters_.feedwater_in, layout),
            endpoint_rows(parameters_.feedwater_out, layout),
        };
    const std::array<std::size_t, dynamic_derivative_count> dynamic_columns{
        endpoint_column(parameters_.extraction_steam_in, layout, 0U),
        endpoint_column(parameters_.extraction_steam_in, layout, 1U),
        endpoint_column(parameters_.extraction_steam_in, layout, 2U),
        endpoint_column(parameters_.extraction_steam_in, layout, 3U),
        endpoint_column(parameters_.drain_out, layout, 0U),
        endpoint_column(parameters_.feedwater_in, layout, 0U),
        endpoint_column(parameters_.feedwater_in, layout, 1U),
        endpoint_column(parameters_.feedwater_in, layout, 2U),
        endpoint_column(parameters_.feedwater_in, layout, 3U),
        endpoint_column(parameters_.feedwater_out, layout, 0U),
        location.global_variable_begin,
        location.global_variable_begin + 1U,
        location.global_variable_begin + 2U,
        location.global_variable_begin + 3U,
        location.global_variable_begin + 4U,
        location.global_variable_begin + 5U,
        location.global_variable_begin + 6U,
        location.global_variable_begin + 7U,
    };
    const std::span<const std::size_t> columns{
        dynamic_columns.data(),
        parameters_.model == ClosedFeedwaterHeaterModel::dynamic_shell
            ? dynamic_derivative_count
            : derivative_count};
    for (const auto& endpoint_row : rows) {
        for (const std::size_t row : endpoint_row) {
            for (const std::size_t column : columns) {
                entries.push_back({.row = row, .column = column});
            }
        }
    }
    const std::size_t equation_count =
        parameters_.model == ClosedFeedwaterHeaterModel::dynamic_shell
        ? dynamic_local_equation_count
        : local_equation_count;
    for (std::size_t equation = 0U; equation < equation_count;
         ++equation) {
        for (const std::size_t column : columns) {
            entries.push_back({
                .row = location.global_equation_begin + equation,
                .column = column,
            });
        }
    }
}

std::unique_ptr<solver::CompiledEquationBlock>
ClosedFeedwaterHeaterEquationBlockDefinition::compile(
    const solver::EquationBlockLocation location,
    const solver::CscPattern& pattern) const {
    if (parameters_.model == ClosedFeedwaterHeaterModel::dynamic_shell) {
        return std::make_unique<CompiledDynamicClosedFeedwaterHeaterBlock>(
            parameters_, descriptor_, location, pattern);
    }
    return std::make_unique<CompiledClosedFeedwaterHeaterBlock>(
        parameters_, descriptor_, location, pattern);
}

std::shared_ptr<const solver::EquationBlockDefinition>
make_closed_feedwater_heater_equation_block(
    ClosedFeedwaterHeaterParameters parameters) {
    return std::make_shared<ClosedFeedwaterHeaterEquationBlockDefinition>(
        std::move(parameters));
}

}  // namespace pts::devices
