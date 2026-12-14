#include "pts/devices/moisture_separator_reheater.hpp"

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
constexpr std::size_t endpoint_count = 5U;
constexpr std::size_t local_equation_count = 5U;
constexpr std::size_t projection_count =
    endpoint_count * endpoint_width + local_equation_count;
constexpr std::size_t derivative_count = 15U;

constexpr std::size_t wet_pressure = 0U;
constexpr std::size_t wet_void_fraction = 1U;
constexpr std::size_t wet_vapor_enthalpy = 2U;
constexpr std::size_t wet_liquid_enthalpy = 3U;
constexpr std::size_t reheated_pressure = 4U;
constexpr std::size_t heating_pressure = 5U;
constexpr std::size_t heating_void_fraction = 6U;
constexpr std::size_t heating_vapor_enthalpy = 7U;
constexpr std::size_t heating_liquid_enthalpy = 8U;
constexpr std::size_t heating_drain_pressure = 9U;
constexpr std::size_t main_inlet_flow = 10U;
constexpr std::size_t separator_drain_flow = 11U;
constexpr std::size_t reheated_outlet_flow = 12U;
constexpr std::size_t heating_inlet_flow = 13U;
constexpr std::size_t heating_drain_flow = 14U;

enum class EndpointOrdinal : std::size_t {
    wet_steam_in = 0U,
    reheated_steam_out = 1U,
    separator_drain_out = 2U,
    heating_steam_in = 3U,
    heating_drain_out = 4U,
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
            "moisture-separator-reheater endpoint is not compatible water/steam");
    }
    if (endpoint.kind == TwoPhaseFluidEndpointKind::equation_block &&
        endpoint.port_id.empty()) {
        throw std::invalid_argument(
            "moisture-separator-reheater equipment endpoint requires a port id");
    }
}

void validate_parameters(const MoistureSeparatorReheaterParameters& p) {
    validate_endpoint(p.wet_steam_in, solver::FluidPhaseCapability::liquid_vapor);
    validate_endpoint(
        p.reheated_steam_out, solver::FluidPhaseCapability::liquid_vapor);
    validate_endpoint(
        p.separator_drain_out, solver::FluidPhaseCapability::liquid);
    validate_endpoint(p.heating_steam_in, solver::FluidPhaseCapability::vapor);
    validate_endpoint(p.heating_drain_out, solver::FluidPhaseCapability::liquid);

    const std::array<const TwoPhaseFluidEndpoint*, endpoint_count> endpoints{
        &p.wet_steam_in,
        &p.reheated_steam_out,
        &p.separator_drain_out,
        &p.heating_steam_in,
        &p.heating_drain_out,
    };
    for (std::size_t left = 0U; left < endpoints.size(); ++left) {
        for (std::size_t right = left + 1U; right < endpoints.size(); ++right) {
            if (endpoints[left]->component_id == endpoints[right]->component_id &&
                endpoints[left]->port_id == endpoints[right]->port_id) {
                throw std::invalid_argument(
                    "moisture-separator-reheater endpoints must be distinct");
            }
        }
    }

    if (!std::isfinite(p.design_main_steam_mass_flow_kg_s) ||
        p.design_main_steam_mass_flow_kg_s <= 0.0 ||
        !std::isfinite(p.design_main_steam_pressure_drop_pa) ||
        p.design_main_steam_pressure_drop_pa <= 0.0 ||
        !std::isfinite(p.design_wet_steam_temperature_k) ||
        p.design_wet_steam_temperature_k <= 273.15 ||
        !std::isfinite(p.separation_efficiency) ||
        p.separation_efficiency < 0.0 || p.separation_efficiency > 1.0 ||
        !std::isfinite(p.design_heating_steam_mass_flow_kg_s) ||
        p.design_heating_steam_mass_flow_kg_s <= 0.0 ||
        !std::isfinite(p.design_heating_steam_pressure_drop_pa) ||
        p.design_heating_steam_pressure_drop_pa <= 0.0 ||
        !std::isfinite(p.design_heating_steam_temperature_k) ||
        p.design_heating_steam_temperature_k <= 273.15 ||
        !std::isfinite(p.reheat_effectiveness) ||
        p.reheat_effectiveness < 0.0 || p.reheat_effectiveness > 1.0 ||
        !std::isfinite(p.minimum_wet_steam_inlet_quality) ||
        p.minimum_wet_steam_inlet_quality < 0.0 ||
        p.minimum_wet_steam_inlet_quality > 1.0 ||
        !std::isfinite(p.minimum_reheated_steam_quality) ||
        p.minimum_reheated_steam_quality < 0.0 ||
        p.minimum_reheated_steam_quality > 1.0 ||
        !std::isfinite(p.maximum_main_steam_mass_flow_kg_s) ||
        p.maximum_main_steam_mass_flow_kg_s <
            p.design_main_steam_mass_flow_kg_s ||
        !std::isfinite(p.maximum_heating_steam_mass_flow_kg_s) ||
        p.maximum_heating_steam_mass_flow_kg_s <
            p.design_heating_steam_mass_flow_kg_s ||
        !std::isfinite(p.maximum_reheated_steam_temperature_k) ||
        p.maximum_reheated_steam_temperature_k <= 273.15 ||
        p.separated_drain_mass_flow_device_value !=
            p.main_inlet_mass_flow_device_value + 1U ||
        p.reheated_outlet_mass_flow_device_value !=
            p.main_inlet_mass_flow_device_value + 2U ||
        p.heating_inlet_mass_flow_device_value !=
            p.main_inlet_mass_flow_device_value + 3U ||
        p.heating_drain_mass_flow_device_value !=
            p.main_inlet_mass_flow_device_value + 4U) {
        throw std::invalid_argument(
            "moisture-separator-reheater parameters are outside their domain");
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
    double enthalpy_j_kg{};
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
    const double vapor_inventory =
        state.void_fraction * vapor.density_kg_m3;
    const double liquid_inventory =
        (1.0 - state.void_fraction) * liquid.density_kg_m3;
    const double total_inventory = vapor_inventory + liquid_inventory;
    if (!std::isfinite(total_inventory) || total_inventory <= 0.0) {
        throw std::out_of_range(
            "moisture-separator-reheater inlet phase inventory is invalid");
    }
    const double quality = vapor_inventory / total_inventory;
    return {
        .vapor = vapor,
        .liquid = liquid,
        .vapor_mass_fraction = quality,
        .enthalpy_j_kg = quality * state.vapor_enthalpy_j_kg +
            (1.0 - quality) * state.liquid_enthalpy_j_kg,
    };
}

struct OutletSplit {
    double vapor_mass_fraction{};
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
            .temperature_k = vapor.temperature_k,
            .vapor_enthalpy_j_kg = enthalpy_j_kg,
            .liquid_enthalpy_j_kg = saturation.liquid_enthalpy_j_kg,
        };
    }
    const double quality =
        (enthalpy_j_kg - saturation.liquid_enthalpy_j_kg) /
        (saturation.vapor_enthalpy_j_kg -
         saturation.liquid_enthalpy_j_kg);
    return {
        .vapor_mass_fraction = quality,
        .temperature_k = saturation.temperature_k,
        .vapor_enthalpy_j_kg = saturation.vapor_enthalpy_j_kg,
        .liquid_enthalpy_j_kg = saturation.liquid_enthalpy_j_kg,
    };
}

struct EvaluationProjection {
    MoistureSeparatorReheaterEvaluation value;
    std::array<double, projection_count> residuals{};
};

EvaluationProjection evaluate_projection(
    const MoistureSeparatorReheaterParameters& p,
    const core::ModelState& candidate,
    const thermo::PhasePropertyBackend& properties) {
    if (candidate.device_values.size() <=
        p.heating_drain_mass_flow_device_value) {
        throw std::invalid_argument(
            "moisture-separator-reheater state has the wrong shape");
    }
    const core::NodeState wet =
        two_phase_fluid_endpoint_state(p.wet_steam_in, candidate);
    const core::NodeState reheated =
        two_phase_fluid_endpoint_state(p.reheated_steam_out, candidate);
    const core::NodeState heating =
        two_phase_fluid_endpoint_state(p.heating_steam_in, candidate);
    const core::NodeState heating_drain =
        two_phase_fluid_endpoint_state(p.heating_drain_out, candidate);
    if (!(wet.pressure_pa > reheated.pressure_pa) ||
        !(heating.pressure_pa > heating_drain.pressure_pa)) {
        throw std::out_of_range(
            "moisture-separator-reheater requires forward positive pressure drops");
    }

    const MixtureState wet_mixture = evaluate_mixture(wet, properties);
    const MixtureState heating_mixture = evaluate_mixture(heating, properties);
    if (wet_mixture.vapor_mass_fraction <
        p.minimum_wet_steam_inlet_quality) {
        throw std::out_of_range(
            "moisture-separator-reheater wet-steam quality is below its limit");
    }

    const double wet_flow_value =
        candidate.device_values[p.main_inlet_mass_flow_device_value];
    const double separated_flow_value =
        candidate.device_values[p.separated_drain_mass_flow_device_value];
    const double reheated_flow_value =
        candidate.device_values[p.reheated_outlet_mass_flow_device_value];
    const double heating_flow_value =
        candidate.device_values[p.heating_inlet_mass_flow_device_value];
    const double heating_drain_flow_value =
        candidate.device_values[p.heating_drain_mass_flow_device_value];
    if (!(reheated_flow_value > 1.0e-9)) {
        throw std::out_of_range(
            "moisture-separator-reheater reheated flow must remain positive");
    }

    const double main_capacity = p.design_main_steam_mass_flow_kg_s *
        std::sqrt(
            (wet.pressure_pa - reheated.pressure_pa) /
                p.design_main_steam_pressure_drop_pa *
            p.design_wet_steam_temperature_k /
                wet_mixture.vapor.temperature_k);
    const double heating_capacity = p.design_heating_steam_mass_flow_kg_s *
        std::sqrt(
            (heating.pressure_pa - heating_drain.pressure_pa) /
                p.design_heating_steam_pressure_drop_pa *
            p.design_heating_steam_temperature_k /
                heating_mixture.vapor.temperature_k);
    if (!std::isfinite(main_capacity) || !std::isfinite(heating_capacity) ||
        main_capacity > p.maximum_main_steam_mass_flow_kg_s ||
        heating_capacity > p.maximum_heating_steam_mass_flow_kg_s) {
        throw std::out_of_range(
            "moisture-separator-reheater pressure capacity exceeds its limit");
    }

    const double separator_target = p.separation_efficiency * wet_flow_value *
        (1.0 - wet_mixture.vapor_mass_fraction);
    const auto heating_drain_saturation =
        properties.evaluate_saturation(heating_drain.pressure_pa);
    const double heating_drain_enthalpy =
        heating_mixture.enthalpy_j_kg - p.reheat_effectiveness *
            (heating_mixture.enthalpy_j_kg -
             heating_drain_saturation.liquid_enthalpy_j_kg);
    const double reheat_heat = heating_flow_value *
        (heating_mixture.enthalpy_j_kg - heating_drain_enthalpy);
    const double reheated_enthalpy =
        (wet_flow_value * wet_mixture.enthalpy_j_kg -
         separated_flow_value * wet.liquid_enthalpy_j_kg + reheat_heat) /
        reheated_flow_value;
    const OutletSplit reheated_split = evaluate_outlet_split(
        reheated.pressure_pa, reheated_enthalpy, properties);
    const OutletSplit heating_drain_split = evaluate_outlet_split(
        heating_drain.pressure_pa, heating_drain_enthalpy, properties);
    if (reheated_split.vapor_mass_fraction <
            p.minimum_reheated_steam_quality ||
        reheated_split.temperature_k >
            p.maximum_reheated_steam_temperature_k) {
        throw std::out_of_range(
            "moisture-separator-reheater outlet state is outside its limit");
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
        EndpointOrdinal::wet_steam_in,
        1.0,
        wet_flow_value,
        wet_mixture.vapor_mass_fraction,
        wet.vapor_enthalpy_j_kg,
        wet.liquid_enthalpy_j_kg);
    set_stream(
        EndpointOrdinal::reheated_steam_out,
        -1.0,
        reheated_flow_value,
        reheated_split.vapor_mass_fraction,
        reheated_split.vapor_enthalpy_j_kg,
        reheated_split.liquid_enthalpy_j_kg);
    set_stream(
        EndpointOrdinal::separator_drain_out,
        -1.0,
        separated_flow_value,
        0.0,
        wet.vapor_enthalpy_j_kg,
        wet.liquid_enthalpy_j_kg);
    set_stream(
        EndpointOrdinal::heating_steam_in,
        1.0,
        heating_flow_value,
        heating_mixture.vapor_mass_fraction,
        heating.vapor_enthalpy_j_kg,
        heating.liquid_enthalpy_j_kg);
    set_stream(
        EndpointOrdinal::heating_drain_out,
        -1.0,
        heating_drain_flow_value,
        heating_drain_split.vapor_mass_fraction,
        heating_drain_split.vapor_enthalpy_j_kg,
        heating_drain_split.liquid_enthalpy_j_kg);

    residuals[local_projection_index(0U)] = wet_flow_value - main_capacity;
    residuals[local_projection_index(1U)] =
        separated_flow_value - separator_target;
    residuals[local_projection_index(2U)] =
        reheated_flow_value - wet_flow_value + separated_flow_value;
    residuals[local_projection_index(3U)] =
        heating_flow_value - heating_capacity;
    residuals[local_projection_index(4U)] =
        heating_drain_flow_value - heating_flow_value;

    const double total_mass_balance =
        wet_flow_value + heating_flow_value - reheated_flow_value -
        separated_flow_value - heating_drain_flow_value;
    const double total_energy_balance =
        wet_flow_value * wet_mixture.enthalpy_j_kg +
        heating_flow_value * heating_mixture.enthalpy_j_kg -
        reheated_flow_value * reheated_enthalpy -
        separated_flow_value * wet.liquid_enthalpy_j_kg -
        heating_drain_flow_value * heating_drain_enthalpy;
    result.value = {
        .wet_steam_inlet_mass_flow_kg_s = wet_flow_value,
        .wet_steam_inlet_vapor_mass_fraction =
            wet_mixture.vapor_mass_fraction,
        .separated_drain_mass_flow_kg_s = separated_flow_value,
        .separated_inlet_liquid_fraction =
            1.0 - wet_mixture.vapor_mass_fraction,
        .reheated_steam_mass_flow_kg_s = reheated_flow_value,
        .reheated_steam_enthalpy_j_kg = reheated_enthalpy,
        .reheated_steam_temperature_k = reheated_split.temperature_k,
        .reheated_steam_vapor_mass_fraction =
            reheated_split.vapor_mass_fraction,
        .heating_steam_mass_flow_kg_s = heating_flow_value,
        .heating_steam_inlet_vapor_mass_fraction =
            heating_mixture.vapor_mass_fraction,
        .heating_drain_mass_flow_kg_s = heating_drain_flow_value,
        .heating_drain_enthalpy_j_kg = heating_drain_enthalpy,
        .heating_drain_vapor_mass_fraction =
            heating_drain_split.vapor_mass_fraction,
        .reheat_heat_transfer_w = reheat_heat,
        .main_steam_capacity_mass_flow_kg_s = main_capacity,
        .heating_steam_capacity_mass_flow_kg_s = heating_capacity,
        .main_steam_capacity_residual_kg_s = residuals[local_projection_index(0U)],
        .separator_residual_kg_s = residuals[local_projection_index(1U)],
        .main_steam_mass_balance_residual_kg_s =
            residuals[local_projection_index(2U)],
        .heating_steam_capacity_residual_kg_s =
            residuals[local_projection_index(3U)],
        .heating_steam_mass_balance_residual_kg_s =
            residuals[local_projection_index(4U)],
        .total_mass_balance_residual_kg_s = total_mass_balance,
        .total_energy_balance_residual_w = total_energy_balance,
    };
    return result;
}

const TwoPhaseFluidEndpoint& endpoint_for_coordinate(
    const MoistureSeparatorReheaterParameters& p,
    const std::size_t coordinate) {
    if (coordinate <= wet_liquid_enthalpy) {
        return p.wet_steam_in;
    }
    if (coordinate == reheated_pressure) {
        return p.reheated_steam_out;
    }
    if (coordinate >= heating_pressure &&
        coordinate <= heating_liquid_enthalpy) {
        return p.heating_steam_in;
    }
    return p.heating_drain_out;
}

std::size_t endpoint_local_coordinate(const std::size_t coordinate) {
    if (coordinate <= wet_liquid_enthalpy) {
        return coordinate;
    }
    if (coordinate == reheated_pressure ||
        coordinate == heating_drain_pressure) {
        return 0U;
    }
    return coordinate - heating_pressure;
}

void perturb_coordinate(
    const MoistureSeparatorReheaterParameters& p,
    core::ModelState& state,
    const std::size_t coordinate,
    const double delta) {
    if (coordinate >= main_inlet_flow) {
        state.device_values[
            p.main_inlet_mass_flow_device_value +
            (coordinate - main_inlet_flow)] += delta;
        return;
    }
    const auto& endpoint = endpoint_for_coordinate(p, coordinate);
    const std::size_t local = endpoint_local_coordinate(coordinate);
    if (endpoint.kind == TwoPhaseFluidEndpointKind::network_node) {
        auto& node = state.nodes.at(endpoint.node_index);
        switch (local) {
        case 0U:
            node.pressure_pa += delta;
            break;
        case 1U:
            node.void_fraction += delta;
            break;
        case 2U:
            node.vapor_enthalpy_j_kg += delta;
            break;
        case 3U:
            node.liquid_enthalpy_j_kg += delta;
            break;
        default:
            throw std::logic_error(
                "moisture-separator-reheater coordinate is invalid");
        }
    } else {
        state.device_values.at(endpoint.device_value_indices[local]) += delta;
    }
}

double coordinate_value(
    const MoistureSeparatorReheaterParameters& p,
    const core::ModelState& state,
    const std::size_t coordinate) {
    if (coordinate >= main_inlet_flow) {
        return state.device_values.at(
            p.main_inlet_mass_flow_device_value +
            (coordinate - main_inlet_flow));
    }
    const auto& endpoint = endpoint_for_coordinate(p, coordinate);
    const std::size_t local = endpoint_local_coordinate(coordinate);
    const core::NodeState endpoint_state =
        two_phase_fluid_endpoint_state(endpoint, state);
    switch (local) {
    case 0U:
        return endpoint_state.pressure_pa;
    case 1U:
        return endpoint_state.void_fraction;
    case 2U:
        return endpoint_state.vapor_enthalpy_j_kg;
    case 3U:
        return endpoint_state.liquid_enthalpy_j_kg;
    default:
        throw std::logic_error(
            "moisture-separator-reheater coordinate is invalid");
    }
}

double perturbation_step(
    const MoistureSeparatorReheaterParameters& p,
    const core::ModelState& state,
    const std::size_t coordinate) {
    const double value = coordinate_value(p, state, coordinate);
    if (coordinate == wet_void_fraction ||
        coordinate == heating_void_fraction) {
        return 1.0e-6;
    }
    if (coordinate == wet_pressure || coordinate == reheated_pressure ||
        coordinate == heating_pressure ||
        coordinate == heating_drain_pressure) {
        return std::max(1.0, std::abs(value) * 1.0e-7);
    }
    if (coordinate == wet_vapor_enthalpy ||
        coordinate == wet_liquid_enthalpy ||
        coordinate == heating_vapor_enthalpy ||
        coordinate == heating_liquid_enthalpy) {
        return std::max(0.01, std::abs(value) * 1.0e-8);
    }
    return std::max(1.0e-8, std::abs(value) * 1.0e-7);
}

std::optional<EvaluationProjection> try_evaluate_projection(
    const MoistureSeparatorReheaterParameters& p,
    const core::ModelState& state,
    const thermo::PhasePropertyBackend& properties) noexcept {
    try {
        return evaluate_projection(p, state, properties);
    } catch (...) {
        return std::nullopt;
    }
}

class CompiledMoistureSeparatorReheaterBlock final
    : public solver::CompiledEquationBlock {
public:
    CompiledMoistureSeparatorReheaterBlock(
        MoistureSeparatorReheaterParameters parameters,
        solver::EquationBlockDescriptor descriptor,
        const solver::EquationBlockLocation location,
        const solver::CscPattern& pattern)
        : parameters_(std::move(parameters)),
          descriptor_(std::move(descriptor)),
          location_(location),
          properties_(parameters_.wet_steam_in.phase_property_backend != nullptr
                  ? parameters_.wet_steam_in.phase_property_backend
                  : thermo::default_water_steam_phase_property_backend()) {
        if (parameters_.main_inlet_mass_flow_device_value !=
            location_.device_value_begin) {
            throw std::logic_error(
                "moisture-separator-reheater coordinates are misaligned");
        }
        endpoint_rows_ = {
            endpoint_rows(parameters_.wet_steam_in, pattern.layout()),
            endpoint_rows(parameters_.reheated_steam_out, pattern.layout()),
            endpoint_rows(parameters_.separator_drain_out, pattern.layout()),
            endpoint_rows(parameters_.heating_steam_in, pattern.layout()),
            endpoint_rows(parameters_.heating_drain_out, pattern.layout()),
        };
        columns_ = {
            endpoint_column(parameters_.wet_steam_in, pattern.layout(), 0U),
            endpoint_column(parameters_.wet_steam_in, pattern.layout(), 1U),
            endpoint_column(parameters_.wet_steam_in, pattern.layout(), 2U),
            endpoint_column(parameters_.wet_steam_in, pattern.layout(), 3U),
            endpoint_column(parameters_.reheated_steam_out, pattern.layout(), 0U),
            endpoint_column(parameters_.heating_steam_in, pattern.layout(), 0U),
            endpoint_column(parameters_.heating_steam_in, pattern.layout(), 1U),
            endpoint_column(parameters_.heating_steam_in, pattern.layout(), 2U),
            endpoint_column(parameters_.heating_steam_in, pattern.layout(), 3U),
            endpoint_column(parameters_.heating_drain_out, pattern.layout(), 0U),
            location_.global_variable_begin,
            location_.global_variable_begin + 1U,
            location_.global_variable_begin + 2U,
            location_.global_variable_begin + 3U,
            location_.global_variable_begin + 4U,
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
        const noexcept override {
        return descriptor_;
    }

    [[nodiscard]] solver::EquationBlockLocation location()
        const noexcept override {
        return location_;
    }

    void initialize_inputs(
        const core::ModelState& initial,
        const std::span<double> inputs) const override {
        if (initial.device_values.size() <=
                parameters_.heating_drain_mass_flow_device_value ||
            !inputs.empty()) {
            throw std::invalid_argument(
                "moisture-separator-reheater initial shape is invalid");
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
            previous.device_values.size() <=
                parameters_.heating_drain_mass_flow_device_value ||
            row_scales.size() < location_.global_equation_begin +
                local_equation_count ||
            column_scales.size() < location_.global_variable_begin +
                local_equation_count) {
            throw std::invalid_argument(
                "moisture-separator-reheater scale context is invalid");
        }
        for (std::size_t index = 0U; index < 3U; ++index) {
            row_scales[location_.global_equation_begin + index] =
                parameters_.maximum_main_steam_mass_flow_kg_s;
            column_scales[location_.global_variable_begin + index] =
                parameters_.maximum_main_steam_mass_flow_kg_s;
        }
        for (std::size_t index = 3U; index < local_equation_count; ++index) {
            row_scales[location_.global_equation_begin + index] =
                parameters_.maximum_heating_steam_mass_flow_kg_s;
            column_scales[location_.global_variable_begin + index] =
                parameters_.maximum_heating_steam_mass_flow_kg_s;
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
                "moisture-separator-reheater received unexpected inputs");
        }
        EvaluationProjection baseline;
        if (validated_step_evaluation_.has_value()) {
            baseline = std::move(*validated_step_evaluation_);
            validated_step_evaluation_.reset();
        } else {
            baseline = evaluate_projection(
                parameters_, context.candidate, *properties_);
        }
        for (std::size_t row = 0U; row < projection_count; ++row) {
            system.add_residual(rows_[row], baseline.residuals[row]);
        }
        for (std::size_t column = 0U; column < derivative_count; ++column) {
            const double step =
                perturbation_step(parameters_, context.candidate, column);
            core::ModelState plus = context.candidate;
            perturb_coordinate(parameters_, plus, column, step);
            const auto plus_value = try_evaluate_projection(
                parameters_, plus, *properties_);
            std::optional<EvaluationProjection> minus_value;
            if (!plus_value.has_value()) {
                core::ModelState minus = context.candidate;
                perturb_coordinate(parameters_, minus, column, -step);
                minus_value = try_evaluate_projection(
                    parameters_, minus, *properties_);
                if (!minus_value.has_value()) {
                    throw std::out_of_range(
                        "moisture-separator-reheater Jacobian perturbation left its domain");
                }
            }
            for (std::size_t row = 0U; row < projection_count; ++row) {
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
        if (candidate.device_values.size() <=
            parameters_.heating_drain_mass_flow_device_value) {
            return false;
        }
        const std::array<double, local_equation_count> flows{
            candidate.device_values[
                parameters_.main_inlet_mass_flow_device_value],
            candidate.device_values[
                parameters_.separated_drain_mass_flow_device_value],
            candidate.device_values[
                parameters_.reheated_outlet_mass_flow_device_value],
            candidate.device_values[
                parameters_.heating_inlet_mass_flow_device_value],
            candidate.device_values[
                parameters_.heating_drain_mass_flow_device_value],
        };
        for (std::size_t index = 0U; index < flows.size(); ++index) {
            const double maximum = index < 3U
                ? parameters_.maximum_main_steam_mass_flow_kg_s
                : parameters_.maximum_heating_steam_mass_flow_kg_s;
            if (!std::isfinite(flows[index]) || flows[index] < 0.0 ||
                flows[index] > maximum) {
                return false;
            }
        }
        return try_evaluate_projection(
            parameters_, candidate, *properties_).has_value();
    }

    [[nodiscard]] bool state_is_valid_for_step(
        const core::ModelState&,
        const core::ModelState& candidate,
        const double) const noexcept override {
        discard_step_validation_cache();
        if (candidate.device_values.size() <=
            parameters_.heating_drain_mass_flow_device_value) {
            return false;
        }
        const std::array<double, local_equation_count> flows{
            candidate.device_values[
                parameters_.main_inlet_mass_flow_device_value],
            candidate.device_values[
                parameters_.separated_drain_mass_flow_device_value],
            candidate.device_values[
                parameters_.reheated_outlet_mass_flow_device_value],
            candidate.device_values[
                parameters_.heating_inlet_mass_flow_device_value],
            candidate.device_values[
                parameters_.heating_drain_mass_flow_device_value],
        };
        for (std::size_t index = 0U; index < flows.size(); ++index) {
            const double maximum = index < 3U
                ? parameters_.maximum_main_steam_mass_flow_kg_s
                : parameters_.maximum_heating_steam_mass_flow_kg_s;
            if (!std::isfinite(flows[index]) || flows[index] < 0.0 ||
                flows[index] > maximum) {
                return false;
            }
        }
        auto value = try_evaluate_projection(
            parameters_, candidate, *properties_);
        if (!value.has_value()) return false;
        validated_step_evaluation_ = std::move(*value);
        return true;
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
                "moisture-separator-reheater sparse entry was not declared");
        }
        return *slot;
    }

    MoistureSeparatorReheaterParameters parameters_;
    solver::EquationBlockDescriptor descriptor_;
    solver::EquationBlockLocation location_;
    std::array<std::array<std::size_t, endpoint_width>, endpoint_count>
        endpoint_rows_{};
    std::array<std::size_t, projection_count> rows_{};
    std::array<std::size_t, derivative_count> columns_{};
    std::array<std::array<std::size_t, derivative_count>, projection_count>
        slots_{};
    std::shared_ptr<const thermo::PhasePropertyBackend> properties_;
    mutable std::optional<EvaluationProjection> validated_step_evaluation_;
};

}  // namespace

MoistureSeparatorReheaterEvaluation evaluate_moisture_separator_reheater(
    const MoistureSeparatorReheaterParameters& parameters,
    const core::ModelState& candidate) {
    validate_parameters(parameters);
    const auto properties =
        parameters.wet_steam_in.phase_property_backend != nullptr
        ? parameters.wet_steam_in.phase_property_backend
        : thermo::default_water_steam_phase_property_backend();
    return evaluate_projection(parameters, candidate, *properties).value;
}

MoistureSeparatorReheaterEquationBlockDefinition::
    MoistureSeparatorReheaterEquationBlockDefinition(
        MoistureSeparatorReheaterParameters parameters)
    : parameters_(std::move(parameters)),
      descriptor_{
          .type_id = "moisture_separator_reheater_v1",
          .variables = {
              {.id = "wet_steam_inlet_mass_flow_kg_s",
               .kind = solver::EquationVariableKind::algebraic,
               .nominal_scale = parameters_.design_main_steam_mass_flow_kg_s,
               .minimum = 0.0,
               .maximum = parameters_.maximum_main_steam_mass_flow_kg_s,
               .snapshot_required = true,
               .unit = "kg/s"},
              {.id = "separated_drain_mass_flow_kg_s",
               .kind = solver::EquationVariableKind::algebraic,
               .nominal_scale = parameters_.design_main_steam_mass_flow_kg_s,
               .minimum = 0.0,
               .maximum = parameters_.maximum_main_steam_mass_flow_kg_s,
               .snapshot_required = true,
               .unit = "kg/s"},
              {.id = "reheated_steam_mass_flow_kg_s",
               .kind = solver::EquationVariableKind::algebraic,
               .nominal_scale = parameters_.design_main_steam_mass_flow_kg_s,
               .minimum = 0.0,
               .maximum = parameters_.maximum_main_steam_mass_flow_kg_s,
               .snapshot_required = true,
               .unit = "kg/s"},
              {.id = "heating_steam_mass_flow_kg_s",
               .kind = solver::EquationVariableKind::algebraic,
               .nominal_scale = parameters_.design_heating_steam_mass_flow_kg_s,
               .minimum = 0.0,
               .maximum = parameters_.maximum_heating_steam_mass_flow_kg_s,
               .snapshot_required = true,
               .unit = "kg/s"},
              {.id = "heating_drain_mass_flow_kg_s",
               .kind = solver::EquationVariableKind::algebraic,
               .nominal_scale = parameters_.design_heating_steam_mass_flow_kg_s,
               .minimum = 0.0,
               .maximum = parameters_.maximum_heating_steam_mass_flow_kg_s,
               .snapshot_required = true,
               .unit = "kg/s"},
          },
          .equation_count = local_equation_count,
      } {
    validate_parameters(parameters_);
    descriptor_.equation_ids = {
        "main_steam_pressure_capacity",
        "moisture_separation",
        "main_steam_mass_balance",
        "heating_steam_pressure_capacity",
        "heating_steam_mass_balance",
    };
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

const solver::EquationBlockDescriptor&
MoistureSeparatorReheaterEquationBlockDefinition::descriptor()
    const noexcept {
    return descriptor_;
}

void MoistureSeparatorReheaterEquationBlockDefinition::append_sparsity(
    const solver::EquationBlockLocation location,
    const solver::DofLayout& layout,
    std::vector<solver::SparseEntry>& entries) const {
    const std::array<std::array<std::size_t, endpoint_width>, endpoint_count>
        rows{
            endpoint_rows(parameters_.wet_steam_in, layout),
            endpoint_rows(parameters_.reheated_steam_out, layout),
            endpoint_rows(parameters_.separator_drain_out, layout),
            endpoint_rows(parameters_.heating_steam_in, layout),
            endpoint_rows(parameters_.heating_drain_out, layout),
        };
    const std::array<std::size_t, derivative_count> columns{
        endpoint_column(parameters_.wet_steam_in, layout, 0U),
        endpoint_column(parameters_.wet_steam_in, layout, 1U),
        endpoint_column(parameters_.wet_steam_in, layout, 2U),
        endpoint_column(parameters_.wet_steam_in, layout, 3U),
        endpoint_column(parameters_.reheated_steam_out, layout, 0U),
        endpoint_column(parameters_.heating_steam_in, layout, 0U),
        endpoint_column(parameters_.heating_steam_in, layout, 1U),
        endpoint_column(parameters_.heating_steam_in, layout, 2U),
        endpoint_column(parameters_.heating_steam_in, layout, 3U),
        endpoint_column(parameters_.heating_drain_out, layout, 0U),
        location.global_variable_begin,
        location.global_variable_begin + 1U,
        location.global_variable_begin + 2U,
        location.global_variable_begin + 3U,
        location.global_variable_begin + 4U,
    };
    for (const auto& endpoint_row : rows) {
        for (const std::size_t row : endpoint_row) {
            for (const std::size_t column : columns) {
                entries.push_back({.row = row, .column = column});
            }
        }
    }
    for (std::size_t equation = 0U; equation < local_equation_count;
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
MoistureSeparatorReheaterEquationBlockDefinition::compile(
    const solver::EquationBlockLocation location,
    const solver::CscPattern& pattern) const {
    return std::make_unique<CompiledMoistureSeparatorReheaterBlock>(
        parameters_, descriptor_, location, pattern);
}

std::shared_ptr<const solver::EquationBlockDefinition>
make_moisture_separator_reheater_equation_block(
    MoistureSeparatorReheaterParameters parameters) {
    return std::make_shared<MoistureSeparatorReheaterEquationBlockDefinition>(
        std::move(parameters));
}

}  // namespace pts::devices
