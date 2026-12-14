#include "pts/devices/multi_medium_recuperator.hpp"

#include "pts/physics/single_phase_heat_transfer.hpp"

#include <algorithm>
#include <array>
#include <cmath>
#include <limits>
#include <stdexcept>
#include <string>

namespace pts::devices {
namespace {

constexpr std::size_t hot_inlet_pressure = 0U;
constexpr std::size_t hot_inlet_enthalpy = 1U;
constexpr std::size_t hot_outlet_pressure = 2U;
constexpr std::size_t cold_inlet_pressure = 3U;
constexpr std::size_t cold_inlet_enthalpy = 4U;
constexpr std::size_t cold_outlet_pressure = 5U;

constexpr std::size_t hot_flow_coordinate() { return 6U; }
constexpr std::size_t cold_flow_coordinate() { return 7U; }
constexpr std::size_t hot_enthalpy_coordinate(const std::size_t segment) {
    return 8U + segment;
}
constexpr std::size_t cold_enthalpy_coordinate(
    const std::size_t segments,
    const std::size_t segment) {
    return 8U + segments + segment;
}
constexpr std::size_t wall_temperature_coordinate(
    const std::size_t segments,
    const std::size_t segment) {
    return 8U + 2U * segments + segment;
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

void validate_correlation(
    const std::optional<RecuperatorSideCorrelation>& correlation,
    const char* side) {
    if (!correlation.has_value()) return;
    const auto& c = *correlation;
    if (!positive_finite(c.reference_pressure_pa) ||
        !positive_finite(c.reference_temperature_k) ||
        !finite_in_range(
            c.pressure_drop_mass_flow_exponent, 1.0, 3.0) ||
        !finite_in_range(
            c.pressure_drop_temperature_exponent, -3.0, 3.0) ||
        !finite_in_range(
            c.pressure_drop_pressure_exponent, -3.0, 3.0)) {
        throw std::invalid_argument(
            std::string("multi-medium recuperator ") + side +
            " correlation is outside its domain");
    }
    if (c.heat_transfer_model == physics::
            SinglePhaseHeatTransferModel::design_point_power_law &&
        (!finite_in_range(
             c.heat_transfer_mass_flow_exponent, 0.0, 2.0) ||
         !finite_in_range(
             c.heat_transfer_temperature_exponent, -2.0, 2.0) ||
         !finite_in_range(
             c.heat_transfer_pressure_exponent, -2.0, 2.0))) {
        throw std::invalid_argument(
            std::string("multi-medium recuperator ") + side +
            " power-law correlation is outside its domain");
    }
    if (c.heat_transfer_model ==
            physics::SinglePhaseHeatTransferModel::reynolds_prandtl &&
        (!positive_finite(c.flow_area_m2) ||
         !positive_finite(c.hydraulic_diameter_m) ||
         !positive_finite(c.minimum_heat_transfer_multiplier) ||
         !positive_finite(c.maximum_heat_transfer_multiplier) ||
         c.minimum_heat_transfer_multiplier >
             c.maximum_heat_transfer_multiplier)) {
        throw std::invalid_argument(
            std::string("multi-medium recuperator ") + side +
            " Reynolds-Prandtl correlation geometry is outside its domain");
    }
}

struct PowerLawMultiplier {
    double value{1.0};
    double d_flow{};
    double d_temperature{};
    double d_pressure{};
};

PowerLawMultiplier power_law_multiplier(
    const double mass_flow_kg_s,
    const double design_mass_flow_kg_s,
    const double temperature_k,
    const double reference_temperature_k,
    const double pressure_pa,
    const double reference_pressure_pa,
    const double mass_flow_exponent,
    const double temperature_exponent,
    const double pressure_exponent) {
    if (!positive_finite(mass_flow_kg_s) ||
        !positive_finite(design_mass_flow_kg_s) ||
        !positive_finite(temperature_k) ||
        !positive_finite(reference_temperature_k) ||
        !positive_finite(pressure_pa) ||
        !positive_finite(reference_pressure_pa)) {
        throw std::invalid_argument(
            "multi-medium recuperator correlation state is invalid");
    }
    PowerLawMultiplier result;
    result.value =
        std::pow(mass_flow_kg_s / design_mass_flow_kg_s,
                 mass_flow_exponent) *
        std::pow(temperature_k / reference_temperature_k,
                 temperature_exponent) *
        std::pow(pressure_pa / reference_pressure_pa,
                 pressure_exponent);
    if (!positive_finite(result.value)) {
        throw std::invalid_argument(
            "multi-medium recuperator correlation multiplier is invalid");
    }
    result.d_flow = result.value * mass_flow_exponent / mass_flow_kg_s;
    result.d_temperature =
        result.value * temperature_exponent / temperature_k;
    result.d_pressure = result.value * pressure_exponent / pressure_pa;
    return result;
}

struct SegmentHeatEvaluation {
    double heat_w{};
    double conductance_w_k{};
    double d_heat_d_average_pressure{};
    double d_heat_d_inlet_enthalpy{};
    double d_heat_d_outlet_enthalpy{};
    double d_heat_d_mass_flow{};
    double d_heat_d_wall_temperature{};
    double reynolds_number{};
    double prandtl_number{};
    double nusselt_number{};
    double heat_transfer_coefficient_w_m2_k{};
};

struct BulkHeatTransferState {
    double temperature_k{};
    double d_temperature_d_pressure{};
    double d_temperature_d_enthalpy{};
    physics::SinglePhaseTransportState transport;
};

BulkHeatTransferState evaluate_bulk_heat_transfer_state(
    const std::shared_ptr<const thermo::PropertyBackend>& backend,
    const thermo::PressureEnthalpyPoint point,
    const bool transport_required,
    const physics::SinglePhaseTransportState* lagged_transport = nullptr) {
    if (transport_required) {
        if (lagged_transport != nullptr) {
            const auto temperature =
                backend->evaluate_temperature_with_derivatives(point);
            return {
                .temperature_k = temperature.temperature_k,
                .d_temperature_d_pressure =
                    temperature.d_temperature_d_pressure_at_enthalpy,
                .d_temperature_d_enthalpy =
                    temperature.d_temperature_d_enthalpy_at_pressure,
                .transport = *lagged_transport,
            };
        }
        const auto value = backend->evaluate_transport_with_derivatives(point);
        return {
            .temperature_k = value.state.temperature_k,
            .d_temperature_d_pressure =
                value.d_temperature_d_pressure_at_enthalpy,
            .d_temperature_d_enthalpy =
                value.d_temperature_d_enthalpy_at_pressure,
            .transport = {
                .dynamic_viscosity_pa_s =
                    value.state.dynamic_viscosity_pa_s,
                .thermal_conductivity_w_m_k =
                    value.state.thermal_conductivity_w_m_k,
                .specific_heat_cp_j_kg_k =
                    value.state.specific_heat_cp_j_kg_k,
                .d_viscosity_d_pressure_at_enthalpy =
                    value.d_viscosity_d_pressure_at_enthalpy,
                .d_viscosity_d_enthalpy_at_pressure =
                    value.d_viscosity_d_enthalpy_at_pressure,
                .d_conductivity_d_pressure_at_enthalpy =
                    value.d_conductivity_d_pressure_at_enthalpy,
                .d_conductivity_d_enthalpy_at_pressure =
                    value.d_conductivity_d_enthalpy_at_pressure,
                .d_specific_heat_cp_d_pressure_at_enthalpy =
                    value.d_specific_heat_cp_d_pressure_at_enthalpy,
                .d_specific_heat_cp_d_enthalpy_at_pressure =
                    value.d_specific_heat_cp_d_enthalpy_at_pressure,
            },
        };
    }
    const auto value = backend->evaluate_temperature_with_derivatives(point);
    return {
        .temperature_k = value.temperature_k,
        .d_temperature_d_pressure =
            value.d_temperature_d_pressure_at_enthalpy,
        .d_temperature_d_enthalpy =
            value.d_temperature_d_enthalpy_at_pressure,
    };
}

physics::SinglePhaseTransportState transport_state(
    const thermo::PropertyResult& value) {
    if (!positive_finite(value.dynamic_viscosity_pa_s) ||
        !positive_finite(value.thermal_conductivity_w_m_k) ||
        !positive_finite(value.specific_heat_cp_j_kg_k)) {
        throw std::invalid_argument(
            "multi-medium recuperator transport state is invalid");
    }
    return {
        .dynamic_viscosity_pa_s = value.dynamic_viscosity_pa_s,
        .thermal_conductivity_w_m_k = value.thermal_conductivity_w_m_k,
        .specific_heat_cp_j_kg_k = value.specific_heat_cp_j_kg_k,
    };
}

physics::SinglePhaseTransportState reference_transport_state(
    const std::shared_ptr<const thermo::PropertyBackend>& backend,
    const RecuperatorSideCorrelation& correlation,
    const char* side) {
    thermo::PropertyResult value;
    try {
        value = backend->evaluate(thermo::PressureTemperaturePoint{
            correlation.reference_pressure_pa,
            correlation.reference_temperature_k});
    } catch (const std::exception& error) {
        throw std::invalid_argument(
            std::string("multi-medium recuperator ") + side +
            " cannot evaluate reference transport state with backend " +
            std::string(backend->id()) + ": " + error.what());
    }
    if (!positive_finite(value.dynamic_viscosity_pa_s) ||
        !positive_finite(value.thermal_conductivity_w_m_k) ||
        !positive_finite(value.specific_heat_cp_j_kg_k)) {
        throw std::invalid_argument(
            std::string("multi-medium recuperator ") + side +
            " reference transport state is invalid for backend " +
            std::string(backend->id()) + " at pressure_pa=" +
            std::to_string(correlation.reference_pressure_pa) +
            " temperature_k=" +
            std::to_string(correlation.reference_temperature_k) +
            " values={viscosity_pa_s=" +
            std::to_string(value.dynamic_viscosity_pa_s) +
            ",conductivity_w_m_k=" +
            std::to_string(value.thermal_conductivity_w_m_k) +
            ",cp_j_kg_k=" +
            std::to_string(value.specific_heat_cp_j_kg_k) + "}");
    }
    return {
        .dynamic_viscosity_pa_s = value.dynamic_viscosity_pa_s,
        .thermal_conductivity_w_m_k = value.thermal_conductivity_w_m_k,
        .specific_heat_cp_j_kg_k = value.specific_heat_cp_j_kg_k,
    };
}

void validate_backend(
    const std::shared_ptr<const thermo::PropertyBackend>& backend,
    const std::optional<RecuperatorSideCorrelation>& correlation,
    const char* side) {
    if (!backend) {
        throw std::invalid_argument(
            std::string("multi-medium recuperator ") + side +
            " property backend is missing");
    }
    const auto& capabilities = backend->capabilities();
    if (!thermo::supports_property_input_pair(
            capabilities,
            thermo::PropertyInputPair::pressure_specific_enthalpy) ||
        !thermo::supports_property_quantity(
            capabilities,
            thermo::PropertyQuantity::temperature)) {
        throw std::invalid_argument(
            std::string("multi-medium recuperator ") + side +
            " backend must provide pressure-enthalpy temperature states");
    }
    if (correlation.has_value() && correlation->heat_transfer_model ==
            physics::SinglePhaseHeatTransferModel::reynolds_prandtl &&
        (!thermo::supports_property_quantity(
             capabilities, thermo::PropertyQuantity::dynamic_viscosity) ||
         !thermo::supports_property_quantity(
             capabilities, thermo::PropertyQuantity::thermal_conductivity) ||
         !thermo::supports_property_quantity(
             capabilities, thermo::PropertyQuantity::specific_heat_cp))) {
        throw std::invalid_argument(
            std::string("multi-medium recuperator ") + side +
            " Reynolds-Prandtl model requires viscosity, conductivity and "
            "specific heat");
    }
}

void validate_parameters(const MultiMediumRecuperatorParameters& p) {
    if (p.hot_fluid_system_id.empty() || p.cold_fluid_system_id.empty()) {
        throw std::invalid_argument(
            "multi-medium recuperator fluid-system ids must be explicit");
    }
    validate_backend(
        p.hot_property_backend, p.hot_side_correlation, "hot-side");
    validate_backend(
        p.cold_property_backend, p.cold_side_correlation, "cold-side");
    if (p.segment_count == 0U ||
        p.segment_count > maximum_recuperator_segments ||
        !positive_finite(p.hot_side_conductance_w_k) ||
        !positive_finite(p.cold_side_conductance_w_k) ||
        !positive_finite(p.wall_heat_capacity_j_k) ||
        !positive_finite(p.hot_design_mass_flow_kg_s) ||
        !positive_finite(p.cold_design_mass_flow_kg_s) ||
        !positive_finite(p.hot_design_pressure_drop_pa) ||
        !positive_finite(p.cold_design_pressure_drop_pa) ||
        !positive_finite(p.maximum_hot_mass_flow_kg_s) ||
        !positive_finite(p.maximum_cold_mass_flow_kg_s) ||
        p.maximum_hot_mass_flow_kg_s < p.hot_design_mass_flow_kg_s ||
        p.maximum_cold_mass_flow_kg_s < p.cold_design_mass_flow_kg_s ||
        !positive_finite(p.minimum_wall_temperature_k) ||
        !positive_finite(p.maximum_wall_temperature_k) ||
        !positive_finite(p.nominal_wall_temperature_k) ||
        p.minimum_wall_temperature_k >= p.maximum_wall_temperature_k ||
        p.nominal_wall_temperature_k < p.minimum_wall_temperature_k ||
        p.nominal_wall_temperature_k > p.maximum_wall_temperature_k) {
        throw std::invalid_argument(
            "multi-medium recuperator parameters are outside their domain");
    }
    validate_correlation(p.hot_side_correlation, "hot-side");
    validate_correlation(p.cold_side_correlation, "cold-side");
    if (p.heat_transfer_geometry.has_value()) {
        validate_two_side_heat_transfer_geometry(
            *p.heat_transfer_geometry,
            p.hot_side_conductance_w_k,
            p.cold_side_conductance_w_k);
    }
}

void validate_boundary(
    const RecuperatorStreamBoundaryState& boundary,
    const char* side) {
    if (!positive_finite(boundary.inlet_pressure_pa) ||
        !positive_finite(boundary.outlet_pressure_pa) ||
        !std::isfinite(boundary.inlet_specific_enthalpy_j_kg)) {
        throw std::invalid_argument(
            std::string("multi-medium recuperator ") + side +
            " boundary state is invalid");
    }
}

void validate_state(
    const MultiMediumRecuperatorParameters& p,
    const MultiMediumRecuperatorState& state,
    const bool validate_flows) {
    if (validate_flows &&
        (!positive_finite(state.hot_mass_flow_kg_s) ||
         !positive_finite(state.cold_mass_flow_kg_s) ||
         state.hot_mass_flow_kg_s > p.maximum_hot_mass_flow_kg_s ||
         state.cold_mass_flow_kg_s > p.maximum_cold_mass_flow_kg_s)) {
        throw std::invalid_argument(
            "multi-medium recuperator supports positive in-range flow only");
    }
    for (std::size_t segment = 0U; segment < p.segment_count; ++segment) {
        if (!std::isfinite(state.hot_segment_outlet_enthalpy_j_kg[segment]) ||
            !std::isfinite(state.cold_segment_outlet_enthalpy_j_kg[segment]) ||
            !std::isfinite(state.wall_temperature_k[segment]) ||
            state.wall_temperature_k[segment] < p.minimum_wall_temperature_k ||
            state.wall_temperature_k[segment] > p.maximum_wall_temperature_k) {
            throw std::invalid_argument(
                "multi-medium recuperator internal state is outside its domain");
        }
    }
}

void add_jacobian(
    MultiMediumRecuperatorEvaluation& value,
    const std::size_t row,
    const std::size_t column,
    const double derivative) {
    value.jacobian[
        row * maximum_recuperator_coordinates + column] += derivative;
}

}  // namespace

MultiMediumRecuperatorEvaluation evaluate_multi_medium_recuperator(
    const MultiMediumRecuperatorParameters& p,
    const RecuperatorStreamBoundaryState& hot_boundary,
    const RecuperatorStreamBoundaryState& cold_boundary,
    const MultiMediumRecuperatorState& previous,
    const MultiMediumRecuperatorState& candidate,
    const double step_s) {
    return evaluate_multi_medium_recuperator(
        p,
        hot_boundary,
        cold_boundary,
        previous,
        candidate,
        step_s,
        MultiMediumRecuperatorLaggedTransport{});
}

MultiMediumRecuperatorLaggedTransport
make_multi_medium_recuperator_lagged_transport(
    const MultiMediumRecuperatorParameters& p,
    const RecuperatorStreamBoundaryState& hot_boundary,
    const RecuperatorStreamBoundaryState& cold_boundary,
    const MultiMediumRecuperatorState& committed) {
    validate_parameters(p);
    validate_boundary(hot_boundary, "hot-side");
    validate_boundary(cold_boundary, "cold-side");
    validate_state(p, committed, false);

    MultiMediumRecuperatorLaggedTransport result;
    result.hot_side_active = p.hot_side_correlation.has_value() &&
        p.hot_side_correlation->heat_transfer_model ==
            physics::SinglePhaseHeatTransferModel::reynolds_prandtl;
    result.cold_side_active = p.cold_side_correlation.has_value() &&
        p.cold_side_correlation->heat_transfer_model ==
            physics::SinglePhaseHeatTransferModel::reynolds_prandtl;

    if (result.hot_side_active) {
        result.hot_reference = reference_transport_state(
            p.hot_property_backend, *p.hot_side_correlation, "hot-side");
        const double pressure = 0.5 *
            (hot_boundary.inlet_pressure_pa + hot_boundary.outlet_pressure_pa);
        for (std::size_t segment = 0U; segment < p.segment_count; ++segment) {
            const double inlet_enthalpy = segment == 0U
                ? hot_boundary.inlet_specific_enthalpy_j_kg
                : committed.hot_segment_outlet_enthalpy_j_kg[segment - 1U];
            const double outlet_enthalpy =
                committed.hot_segment_outlet_enthalpy_j_kg[segment];
            result.hot_segment[segment] = transport_state(
                p.hot_property_backend->evaluate(
                    thermo::PressureEnthalpyPoint{
                        pressure, 0.5 * (inlet_enthalpy + outlet_enthalpy)}));
        }
    }
    if (result.cold_side_active) {
        result.cold_reference = reference_transport_state(
            p.cold_property_backend, *p.cold_side_correlation, "cold-side");
        const double pressure = 0.5 *
            (cold_boundary.inlet_pressure_pa + cold_boundary.outlet_pressure_pa);
        for (std::size_t segment = 0U; segment < p.segment_count; ++segment) {
            const double inlet_enthalpy = segment == 0U
                ? cold_boundary.inlet_specific_enthalpy_j_kg
                : committed.cold_segment_outlet_enthalpy_j_kg[segment - 1U];
            const double outlet_enthalpy =
                committed.cold_segment_outlet_enthalpy_j_kg[segment];
            result.cold_segment[segment] = transport_state(
                p.cold_property_backend->evaluate(
                    thermo::PressureEnthalpyPoint{
                        pressure, 0.5 * (inlet_enthalpy + outlet_enthalpy)}));
        }
    }
    return result;
}

MultiMediumRecuperatorEvaluation evaluate_multi_medium_recuperator(
    const MultiMediumRecuperatorParameters& p,
    const RecuperatorStreamBoundaryState& hot_boundary,
    const RecuperatorStreamBoundaryState& cold_boundary,
    const MultiMediumRecuperatorState& previous,
    const MultiMediumRecuperatorState& candidate,
    const double step_s,
    const MultiMediumRecuperatorLaggedTransport& lagged_transport) {
    validate_parameters(p);
    validate_boundary(hot_boundary, "hot-side");
    validate_boundary(cold_boundary, "cold-side");
    validate_state(p, previous, false);
    validate_state(p, candidate, true);
    if (!positive_finite(step_s)) {
        throw std::invalid_argument(
            "multi-medium recuperator step must be positive");
    }

    MultiMediumRecuperatorEvaluation value;
    value.segment_count = p.segment_count;
    value.equation_count = 2U + 3U * p.segment_count;
    value.coordinate_count =
        recuperator_external_coordinate_count + value.equation_count;
    value.hot_mass_flow_kg_s = candidate.hot_mass_flow_kg_s;
    value.cold_mass_flow_kg_s = candidate.cold_mass_flow_kg_s;
    value.hot_pressure_drop_pa =
        hot_boundary.inlet_pressure_pa - hot_boundary.outlet_pressure_pa;
    value.cold_pressure_drop_pa =
        cold_boundary.inlet_pressure_pa - cold_boundary.outlet_pressure_pa;
    value.hot_inlet_enthalpy_j_kg =
        hot_boundary.inlet_specific_enthalpy_j_kg;
    value.hot_outlet_enthalpy_j_kg =
        candidate.hot_segment_outlet_enthalpy_j_kg[p.segment_count - 1U];
    value.cold_inlet_enthalpy_j_kg =
        cold_boundary.inlet_specific_enthalpy_j_kg;
    value.cold_outlet_enthalpy_j_kg =
        candidate.cold_segment_outlet_enthalpy_j_kg[p.segment_count - 1U];

    const auto hot_inlet_state =
        p.hot_property_backend->evaluate_temperature_with_derivatives(
            thermo::PressureEnthalpyPoint{
                hot_boundary.inlet_pressure_pa,
                value.hot_inlet_enthalpy_j_kg});
    const auto cold_inlet_state =
        p.cold_property_backend->evaluate_temperature_with_derivatives(
            thermo::PressureEnthalpyPoint{
                cold_boundary.inlet_pressure_pa,
                value.cold_inlet_enthalpy_j_kg});
    value.hot_inlet_temperature_k = hot_inlet_state.temperature_k;
    value.hot_outlet_temperature_k =
        p.hot_property_backend->evaluate_temperature_with_derivatives(
            thermo::PressureEnthalpyPoint{
                hot_boundary.outlet_pressure_pa,
                value.hot_outlet_enthalpy_j_kg}).temperature_k;
    value.cold_inlet_temperature_k = cold_inlet_state.temperature_k;
    value.cold_outlet_temperature_k =
        p.cold_property_backend->evaluate_temperature_with_derivatives(
            thermo::PressureEnthalpyPoint{
                cold_boundary.outlet_pressure_pa,
                value.cold_outlet_enthalpy_j_kg}).temperature_k;

    const double hot_flow = candidate.hot_mass_flow_kg_s;
    const double cold_flow = candidate.cold_mass_flow_kg_s;
    const double hot_average_pressure = 0.5 *
        (hot_boundary.inlet_pressure_pa + hot_boundary.outlet_pressure_pa);
    const double cold_average_pressure = 0.5 *
        (cold_boundary.inlet_pressure_pa + cold_boundary.outlet_pressure_pa);
    const auto pressure_drop_multiplier = [] (
        const std::optional<RecuperatorSideCorrelation>& correlation,
        const double flow,
        const double design_flow,
        const double inlet_temperature,
        const double average_pressure) {
        if (!correlation.has_value()) {
            PowerLawMultiplier result;
            result.value = std::pow(flow / design_flow, 2.0);
            result.d_flow = 2.0 * flow / (design_flow * design_flow);
            return result;
        }
        const auto& c = *correlation;
        return power_law_multiplier(
            flow,
            design_flow,
            inlet_temperature,
            c.reference_temperature_k,
            average_pressure,
            c.reference_pressure_pa,
            c.pressure_drop_mass_flow_exponent,
            c.pressure_drop_temperature_exponent,
            c.pressure_drop_pressure_exponent);
    };
    const PowerLawMultiplier hot_pressure_factor = pressure_drop_multiplier(
        p.hot_side_correlation,
        hot_flow,
        p.hot_design_mass_flow_kg_s,
        value.hot_inlet_temperature_k,
        hot_average_pressure);
    const PowerLawMultiplier cold_pressure_factor = pressure_drop_multiplier(
        p.cold_side_correlation,
        cold_flow,
        p.cold_design_mass_flow_kg_s,
        value.cold_inlet_temperature_k,
        cold_average_pressure);
    value.hot_pressure_drop_correlation_multiplier = hot_pressure_factor.value;
    value.cold_pressure_drop_correlation_multiplier =
        cold_pressure_factor.value;
    value.residuals[0] = value.hot_pressure_drop_pa -
        p.hot_design_pressure_drop_pa * hot_pressure_factor.value;
    value.residuals[1] = value.cold_pressure_drop_pa -
        p.cold_design_pressure_drop_pa * cold_pressure_factor.value;
    add_jacobian(
        value,
        0U,
        hot_inlet_pressure,
        1.0 - p.hot_design_pressure_drop_pa *
            (hot_pressure_factor.d_temperature *
                 hot_inlet_state.d_temperature_d_pressure_at_enthalpy +
             0.5 * hot_pressure_factor.d_pressure));
    add_jacobian(
        value,
        0U,
        hot_inlet_enthalpy,
        -p.hot_design_pressure_drop_pa *
            hot_pressure_factor.d_temperature *
            hot_inlet_state.d_temperature_d_enthalpy_at_pressure);
    add_jacobian(
        value,
        0U,
        hot_outlet_pressure,
        -1.0 - 0.5 * p.hot_design_pressure_drop_pa *
            hot_pressure_factor.d_pressure);
    add_jacobian(
        value,
        0U,
        hot_flow_coordinate(),
        -p.hot_design_pressure_drop_pa * hot_pressure_factor.d_flow);
    add_jacobian(
        value,
        1U,
        cold_inlet_pressure,
        1.0 - p.cold_design_pressure_drop_pa *
            (cold_pressure_factor.d_temperature *
                 cold_inlet_state.d_temperature_d_pressure_at_enthalpy +
             0.5 * cold_pressure_factor.d_pressure));
    add_jacobian(
        value,
        1U,
        cold_inlet_enthalpy,
        -p.cold_design_pressure_drop_pa *
            cold_pressure_factor.d_temperature *
            cold_inlet_state.d_temperature_d_enthalpy_at_pressure);
    add_jacobian(
        value,
        1U,
        cold_outlet_pressure,
        -1.0 - 0.5 * p.cold_design_pressure_drop_pa *
            cold_pressure_factor.d_pressure);
    add_jacobian(
        value,
        1U,
        cold_flow_coordinate(),
        -p.cold_design_pressure_drop_pa * cold_pressure_factor.d_flow);

    const double wall_segment_capacity =
        p.wall_heat_capacity_j_k / static_cast<double>(p.segment_count);
    value.minimum_wall_temperature_k = std::numeric_limits<double>::infinity();
    value.maximum_wall_temperature_k =
        -std::numeric_limits<double>::infinity();

    std::array<BulkHeatTransferState, maximum_recuperator_segments> hot_bulk{};
    std::array<BulkHeatTransferState, maximum_recuperator_segments> cold_bulk{};
    std::array<SegmentHeatEvaluation, maximum_recuperator_segments>
        hot_heat{};
    std::array<SegmentHeatEvaluation, maximum_recuperator_segments>
        cold_heat{};

    const auto segment_heat = [] (
        const std::optional<RecuperatorSideCorrelation>& correlation,
        const double design_conductance_w_k,
        const std::size_t segment_count,
        const TwoSideHeatTransferGeometry* heat_transfer_geometry,
        const bool first_side,
        const double flow,
        const double design_flow,
        const double average_pressure,
        const BulkHeatTransferState& bulk,
        const physics::SinglePhaseTransportState* reference_transport,
        const double wall_temperature,
        const double bulk_temperature_sign) {
        double multiplier = 1.0;
        double d_multiplier_d_flow = 0.0;
        double d_multiplier_d_pressure = 0.0;
        double d_multiplier_d_enthalpy = 0.0;
        SegmentHeatEvaluation result;
        if (correlation.has_value()) {
            const auto& c = *correlation;
            if (c.heat_transfer_model == physics::
                    SinglePhaseHeatTransferModel::reynolds_prandtl) {
                if (reference_transport == nullptr) {
                    throw std::logic_error(
                        "Reynolds-Prandtl reference transport is missing");
                }
                const auto physical = physics::
                    evaluate_single_phase_forced_convection(
                        {
                            .design_mass_flow_kg_s = design_flow,
                            .flow_area_m2 = c.flow_area_m2,
                            .hydraulic_diameter_m = c.hydraulic_diameter_m,
                            .minimum_multiplier =
                                c.minimum_heat_transfer_multiplier,
                            .maximum_multiplier =
                                c.maximum_heat_transfer_multiplier,
                        },
                        flow,
                        bulk.transport,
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
                const PowerLawMultiplier factor = power_law_multiplier(
                    flow,
                    design_flow,
                    bulk.temperature_k,
                    c.reference_temperature_k,
                    average_pressure,
                    c.reference_pressure_pa,
                    c.heat_transfer_mass_flow_exponent,
                    c.heat_transfer_temperature_exponent,
                    c.heat_transfer_pressure_exponent);
                multiplier = factor.value;
                d_multiplier_d_flow = factor.d_flow;
                d_multiplier_d_pressure = factor.d_pressure +
                    factor.d_temperature * bulk.d_temperature_d_pressure;
                d_multiplier_d_enthalpy = factor.d_temperature *
                    bulk.d_temperature_d_enthalpy;
            }
        }
        const double base_segment_conductance_w_k =
            design_conductance_w_k / static_cast<double>(segment_count);
        double d_conductance_d_multiplier_w_k =
            base_segment_conductance_w_k;
        if (heat_transfer_geometry != nullptr) {
            const HeatTransferSurfaceEvaluation surface =
                evaluate_heat_transfer_surface(
                    design_conductance_w_k,
                    segment_count,
                    multiplier,
                    first_side
                        ? heat_transfer_geometry->first_side_area_m2
                        : heat_transfer_geometry->second_side_area_m2,
                    first_side
                        ? heat_transfer_geometry->
                              first_side_fouling_resistance_m2_k_w
                        : heat_transfer_geometry->
                              second_side_fouling_resistance_m2_k_w,
                    0.5 * heat_transfer_geometry->
                        wall_thermal_resistance_k_w);
            result.conductance_w_k =
                surface.effective_segment_conductance_w_k;
            result.heat_transfer_coefficient_w_m2_k =
                surface.film_heat_transfer_coefficient_w_m2_k;
            d_conductance_d_multiplier_w_k =
                surface.d_conductance_d_multiplier_w_k;
        } else {
            result.conductance_w_k =
                base_segment_conductance_w_k * multiplier;
        }
        const double temperature_difference = bulk_temperature_sign *
            (bulk.temperature_k - wall_temperature);
        result.heat_w = result.conductance_w_k * temperature_difference;
        const double d_conductance_d_pressure =
            d_conductance_d_multiplier_w_k * d_multiplier_d_pressure;
        const double d_conductance_d_enthalpy =
            d_conductance_d_multiplier_w_k * d_multiplier_d_enthalpy;
        result.d_heat_d_average_pressure =
            d_conductance_d_pressure * temperature_difference +
            bulk_temperature_sign * result.conductance_w_k *
                bulk.d_temperature_d_pressure;
        result.d_heat_d_inlet_enthalpy = 0.5 *
            (d_conductance_d_enthalpy * temperature_difference +
             bulk_temperature_sign * result.conductance_w_k *
                 bulk.d_temperature_d_enthalpy);
        result.d_heat_d_outlet_enthalpy =
            result.d_heat_d_inlet_enthalpy;
        result.d_heat_d_mass_flow = d_conductance_d_multiplier_w_k *
            d_multiplier_d_flow * temperature_difference;
        result.d_heat_d_wall_temperature =
            -bulk_temperature_sign * result.conductance_w_k;
        return result;
    };

    const bool hot_transport_required = p.hot_side_correlation.has_value() &&
        p.hot_side_correlation->heat_transfer_model ==
            physics::SinglePhaseHeatTransferModel::reynolds_prandtl;
    const bool cold_transport_required = p.cold_side_correlation.has_value() &&
        p.cold_side_correlation->heat_transfer_model ==
            physics::SinglePhaseHeatTransferModel::reynolds_prandtl;
    std::optional<physics::SinglePhaseTransportState> hot_reference_transport;
    std::optional<physics::SinglePhaseTransportState> cold_reference_transport;
    if (hot_transport_required) {
        hot_reference_transport = lagged_transport.hot_side_active
            ? lagged_transport.hot_reference
            : reference_transport_state(
                  p.hot_property_backend,
                  *p.hot_side_correlation,
                  "hot-side");
    }
    if (cold_transport_required) {
        cold_reference_transport = lagged_transport.cold_side_active
            ? lagged_transport.cold_reference
            : reference_transport_state(
                  p.cold_property_backend,
                  *p.cold_side_correlation,
                  "cold-side");
    }

    for (std::size_t segment = 0U; segment < p.segment_count; ++segment) {
        const double enthalpy_in = segment == 0U
            ? hot_boundary.inlet_specific_enthalpy_j_kg
            : candidate.hot_segment_outlet_enthalpy_j_kg[segment - 1U];
        const double enthalpy_out =
            candidate.hot_segment_outlet_enthalpy_j_kg[segment];
        hot_bulk[segment] = evaluate_bulk_heat_transfer_state(
            p.hot_property_backend,
            thermo::PressureEnthalpyPoint{
                hot_average_pressure,
                0.5 * (enthalpy_in + enthalpy_out)},
            hot_transport_required,
            lagged_transport.hot_side_active
                ? &lagged_transport.hot_segment[segment]
                : nullptr);
        const double wall_temperature = candidate.wall_temperature_k[segment];
        hot_heat[segment] = segment_heat(
            p.hot_side_correlation,
            p.hot_side_conductance_w_k,
            p.segment_count,
            p.heat_transfer_geometry.has_value()
                ? &*p.heat_transfer_geometry
                : nullptr,
            true,
            hot_flow,
            p.hot_design_mass_flow_kg_s,
            hot_average_pressure,
            hot_bulk[segment],
            hot_reference_transport.has_value()
                ? &*hot_reference_transport
                : nullptr,
            wall_temperature,
            1.0);
        value.hot_segment_heat_w[segment] = hot_heat[segment].heat_w;
        value.hot_effective_conductance_w_k +=
            hot_heat[segment].conductance_w_k;
        value.hot_average_heat_transfer_coefficient_w_m2_k +=
            hot_heat[segment].heat_transfer_coefficient_w_m2_k /
            static_cast<double>(p.segment_count);
        value.hot_average_reynolds_number +=
            hot_heat[segment].reynolds_number /
            static_cast<double>(p.segment_count);
        value.hot_average_prandtl_number +=
            hot_heat[segment].prandtl_number /
            static_cast<double>(p.segment_count);
        value.hot_average_nusselt_number +=
            hot_heat[segment].nusselt_number /
            static_cast<double>(p.segment_count);
        const std::size_t row = 2U + segment;
        value.residuals[row] = hot_flow * (enthalpy_in - enthalpy_out) -
            value.hot_segment_heat_w[segment];
        const std::size_t inlet_coordinate = segment == 0U
            ? hot_inlet_enthalpy
            : hot_enthalpy_coordinate(segment - 1U);
        const std::size_t outlet_coordinate = hot_enthalpy_coordinate(segment);
        add_jacobian(
            value, row, hot_inlet_pressure,
            -0.5 * hot_heat[segment].d_heat_d_average_pressure);
        add_jacobian(
            value, row, hot_outlet_pressure,
            -0.5 * hot_heat[segment].d_heat_d_average_pressure);
        add_jacobian(
            value, row, inlet_coordinate,
            hot_flow - hot_heat[segment].d_heat_d_inlet_enthalpy);
        add_jacobian(
            value, row, outlet_coordinate,
            -hot_flow - hot_heat[segment].d_heat_d_outlet_enthalpy);
        add_jacobian(
            value, row, hot_flow_coordinate(),
            enthalpy_in - enthalpy_out -
                hot_heat[segment].d_heat_d_mass_flow);
        add_jacobian(
            value,
            row,
            wall_temperature_coordinate(p.segment_count, segment),
            -hot_heat[segment].d_heat_d_wall_temperature);
    }

    for (std::size_t flow_segment = 0U;
         flow_segment < p.segment_count;
         ++flow_segment) {
        const std::size_t wall_segment =
            p.flow_arrangement == RecuperatorFlowArrangement::co_current
            ? flow_segment
            : p.segment_count - 1U - flow_segment;
        const double enthalpy_in = flow_segment == 0U
            ? cold_boundary.inlet_specific_enthalpy_j_kg
            : candidate.cold_segment_outlet_enthalpy_j_kg[flow_segment - 1U];
        const double enthalpy_out =
            candidate.cold_segment_outlet_enthalpy_j_kg[flow_segment];
        cold_bulk[flow_segment] = evaluate_bulk_heat_transfer_state(
            p.cold_property_backend,
            thermo::PressureEnthalpyPoint{
                cold_average_pressure,
                0.5 * (enthalpy_in + enthalpy_out)},
            cold_transport_required,
            lagged_transport.cold_side_active
                ? &lagged_transport.cold_segment[flow_segment]
                : nullptr);
        const double wall_temperature = candidate.wall_temperature_k[wall_segment];
        cold_heat[flow_segment] = segment_heat(
            p.cold_side_correlation,
            p.cold_side_conductance_w_k,
            p.segment_count,
            p.heat_transfer_geometry.has_value()
                ? &*p.heat_transfer_geometry
                : nullptr,
            false,
            cold_flow,
            p.cold_design_mass_flow_kg_s,
            cold_average_pressure,
            cold_bulk[flow_segment],
            cold_reference_transport.has_value()
                ? &*cold_reference_transport
                : nullptr,
            wall_temperature,
            -1.0);
        value.cold_segment_heat_w[wall_segment] =
            cold_heat[flow_segment].heat_w;
        value.cold_effective_conductance_w_k +=
            cold_heat[flow_segment].conductance_w_k;
        value.cold_average_heat_transfer_coefficient_w_m2_k +=
            cold_heat[flow_segment].heat_transfer_coefficient_w_m2_k /
            static_cast<double>(p.segment_count);
        value.overall_effective_conductance_w_k +=
            segment_overall_conductance_w_k(
                hot_heat[wall_segment].conductance_w_k,
                cold_heat[flow_segment].conductance_w_k);
        value.cold_average_reynolds_number +=
            cold_heat[flow_segment].reynolds_number /
            static_cast<double>(p.segment_count);
        value.cold_average_prandtl_number +=
            cold_heat[flow_segment].prandtl_number /
            static_cast<double>(p.segment_count);
        value.cold_average_nusselt_number +=
            cold_heat[flow_segment].nusselt_number /
            static_cast<double>(p.segment_count);
        const std::size_t row = 2U + p.segment_count + flow_segment;
        value.residuals[row] = cold_flow * (enthalpy_out - enthalpy_in) -
            value.cold_segment_heat_w[wall_segment];
        const std::size_t inlet_coordinate = flow_segment == 0U
            ? cold_inlet_enthalpy
            : cold_enthalpy_coordinate(p.segment_count, flow_segment - 1U);
        const std::size_t outlet_coordinate =
            cold_enthalpy_coordinate(p.segment_count, flow_segment);
        add_jacobian(
            value,
            row,
            cold_inlet_pressure,
            -0.5 * cold_heat[flow_segment].d_heat_d_average_pressure);
        add_jacobian(
            value,
            row,
            cold_outlet_pressure,
            -0.5 * cold_heat[flow_segment].d_heat_d_average_pressure);
        add_jacobian(
            value, row, inlet_coordinate,
            -cold_flow -
                cold_heat[flow_segment].d_heat_d_inlet_enthalpy);
        add_jacobian(
            value, row, outlet_coordinate,
            cold_flow -
                cold_heat[flow_segment].d_heat_d_outlet_enthalpy);
        add_jacobian(
            value,
            row,
            cold_flow_coordinate(),
            enthalpy_out - enthalpy_in -
                cold_heat[flow_segment].d_heat_d_mass_flow);
        add_jacobian(
            value,
            row,
            wall_temperature_coordinate(p.segment_count, wall_segment),
            -cold_heat[flow_segment].d_heat_d_wall_temperature);
    }

    for (std::size_t wall_segment = 0U;
         wall_segment < p.segment_count;
         ++wall_segment) {
        const std::size_t cold_flow_segment =
            p.flow_arrangement == RecuperatorFlowArrangement::co_current
            ? wall_segment
            : p.segment_count - 1U - wall_segment;
        const double wall_temperature = candidate.wall_temperature_k[wall_segment];
        const double previous_wall_temperature =
            previous.wall_temperature_k[wall_segment];
        const std::size_t row = 2U + 2U * p.segment_count + wall_segment;
        value.residuals[row] = wall_segment_capacity *
            (wall_temperature - previous_wall_temperature) / step_s -
            value.hot_segment_heat_w[wall_segment] +
            value.cold_segment_heat_w[wall_segment];

        const std::size_t hot_inlet_coordinate = wall_segment == 0U
            ? hot_inlet_enthalpy
            : hot_enthalpy_coordinate(wall_segment - 1U);
        const std::size_t hot_outlet_coordinate =
            hot_enthalpy_coordinate(wall_segment);
        add_jacobian(
            value,
            row,
            hot_inlet_pressure,
            -0.5 * hot_heat[wall_segment].d_heat_d_average_pressure);
        add_jacobian(
            value,
            row,
            hot_outlet_pressure,
            -0.5 * hot_heat[wall_segment].d_heat_d_average_pressure);
        add_jacobian(
            value,
            row,
            hot_inlet_coordinate,
            -hot_heat[wall_segment].d_heat_d_inlet_enthalpy);
        add_jacobian(
            value,
            row,
            hot_outlet_coordinate,
            -hot_heat[wall_segment].d_heat_d_outlet_enthalpy);
        add_jacobian(
            value,
            row,
            hot_flow_coordinate(),
            -hot_heat[wall_segment].d_heat_d_mass_flow);

        const std::size_t cold_inlet_coordinate = cold_flow_segment == 0U
            ? cold_inlet_enthalpy
            : cold_enthalpy_coordinate(
                  p.segment_count, cold_flow_segment - 1U);
        const std::size_t cold_outlet_coordinate =
            cold_enthalpy_coordinate(p.segment_count, cold_flow_segment);
        add_jacobian(
            value,
            row,
            cold_inlet_pressure,
            0.5 * cold_heat[cold_flow_segment]
                .d_heat_d_average_pressure);
        add_jacobian(
            value,
            row,
            cold_outlet_pressure,
            0.5 * cold_heat[cold_flow_segment]
                .d_heat_d_average_pressure);
        add_jacobian(
            value,
            row,
            cold_inlet_coordinate,
            cold_heat[cold_flow_segment].d_heat_d_inlet_enthalpy);
        add_jacobian(
            value,
            row,
            cold_outlet_coordinate,
            cold_heat[cold_flow_segment].d_heat_d_outlet_enthalpy);
        add_jacobian(
            value,
            row,
            cold_flow_coordinate(),
            cold_heat[cold_flow_segment].d_heat_d_mass_flow);
        add_jacobian(
            value,
            row,
            wall_temperature_coordinate(p.segment_count, wall_segment),
            wall_segment_capacity / step_s +
                -hot_heat[wall_segment].d_heat_d_wall_temperature +
                cold_heat[cold_flow_segment].d_heat_d_wall_temperature);

        value.wall_energy_storage_rate_w += wall_segment_capacity *
            (wall_temperature - previous_wall_temperature) / step_s;
        value.minimum_wall_temperature_k = std::min(
            value.minimum_wall_temperature_k, wall_temperature);
        value.maximum_wall_temperature_k = std::max(
            value.maximum_wall_temperature_k, wall_temperature);
    }

    value.hot_side_heat_transfer_w = hot_flow *
        (value.hot_inlet_enthalpy_j_kg - value.hot_outlet_enthalpy_j_kg);
    value.cold_side_heat_transfer_w = cold_flow *
        (value.cold_outlet_enthalpy_j_kg - value.cold_inlet_enthalpy_j_kg);
    value.heat_balance_residual_w = value.hot_side_heat_transfer_w -
        value.cold_side_heat_transfer_w - value.wall_energy_storage_rate_w;
    return value;
}

}  // namespace pts::devices
