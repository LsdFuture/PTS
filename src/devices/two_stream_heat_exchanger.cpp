#include "pts/devices/two_stream_heat_exchanger.hpp"

#include "pts/physics/single_phase_heat_transfer.hpp"
#include "pts/thermo/seuif97_backend.hpp"
#include "pts/thermo/phase_property_access.hpp"

#include <algorithm>
#include <array>
#include <cmath>
#include <limits>
#include <optional>
#include <stdexcept>
#include <string>
#include <utility>

namespace pts::devices {
namespace {

constexpr std::size_t hot_inlet_pressure = 0U;
constexpr std::size_t hot_inlet_enthalpy = 1U;
constexpr std::size_t hot_outlet_pressure = 2U;
constexpr std::size_t cold_inlet_pressure = 3U;
constexpr std::size_t cold_inlet_enthalpy = 4U;
constexpr std::size_t cold_outlet_pressure = 5U;

std::size_t hot_flow_coordinate() { return 6U; }
std::size_t cold_flow_coordinate() { return 7U; }
std::size_t hot_enthalpy_coordinate(const std::size_t segment) {
    return 8U + segment;
}
std::size_t cold_enthalpy_coordinate(
    const std::size_t segments, const std::size_t segment) {
    return 8U + segments + segment;
}
std::size_t wall_temperature_coordinate(
    const std::size_t segments, const std::size_t segment) {
    return 8U + 2U * segments + segment;
}

std::size_t hot_flow_value(const TwoStreamHeatExchangerParameters& p) {
    return p.first_device_value;
}
std::size_t cold_flow_value(const TwoStreamHeatExchangerParameters& p) {
    return p.first_device_value + 1U;
}
std::size_t hot_enthalpy_value(
    const TwoStreamHeatExchangerParameters& p, const std::size_t segment) {
    return p.first_device_value + 2U + segment;
}
std::size_t cold_enthalpy_value(
    const TwoStreamHeatExchangerParameters& p, const std::size_t segment) {
    return p.first_device_value + 2U + p.segment_count + segment;
}
std::size_t wall_temperature_value(
    const TwoStreamHeatExchangerParameters& p, const std::size_t segment) {
    return p.first_device_value + 2U + 2U * p.segment_count + segment;
}

bool same_endpoint(
    const TwoPhaseFluidEndpoint& left,
    const TwoPhaseFluidEndpoint& right) {
    return left.component_id == right.component_id && left.port_id == right.port_id;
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

void validate_side_correlation(
    const std::optional<HeatExchangerSideCorrelation>& correlation) {
    if (!correlation.has_value()) {
        return;
    }
    const auto& value = *correlation;
    if (!positive_finite(value.reference_pressure_pa) ||
        !positive_finite(value.reference_temperature_k) ||
        !finite_in_range(
            value.pressure_drop_mass_flow_exponent, 1.0, 3.0) ||
        !finite_in_range(
            value.pressure_drop_temperature_exponent, -3.0, 3.0) ||
        !finite_in_range(
            value.pressure_drop_pressure_exponent, -3.0, 3.0)) {
        throw std::invalid_argument(
            "two-stream heat-exchanger side correlation is invalid");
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
            "two-stream heat-exchanger power-law correlation is invalid");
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
            "two-stream heat-exchanger Reynolds-Prandtl geometry is invalid");
    }
}

void validate_endpoint(const TwoPhaseFluidEndpoint& endpoint) {
    if (endpoint.component_id.empty() ||
        endpoint.fluid_medium != solver::FluidMedium::water_steam ||
        !solver::fluid_phase_is_supported(
            endpoint.fluid_phase_capability,
            solver::FluidPhaseCapability::liquid)) {
        throw std::invalid_argument(
            "two-stream heat-exchanger endpoint is not water/steam liquid-capable");
    }
}

void validate_parameters(const TwoStreamHeatExchangerParameters& p) {
    const std::array<const TwoPhaseFluidEndpoint*, 4U> endpoints{
        &p.hot_inlet, &p.hot_outlet, &p.cold_inlet, &p.cold_outlet};
    for (const auto* endpoint : endpoints) {
        validate_endpoint(*endpoint);
    }
    for (std::size_t left = 0U; left < endpoints.size(); ++left) {
        for (std::size_t right = left + 1U; right < endpoints.size(); ++right) {
            if (same_endpoint(*endpoints[left], *endpoints[right])) {
                throw std::invalid_argument(
                    "two-stream heat-exchanger endpoints must be distinct");
            }
        }
    }
    if (p.segment_count == 0U ||
        p.segment_count > maximum_heat_exchanger_segments ||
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
        !std::isfinite(p.minimum_liquid_mass_fraction) ||
        p.minimum_liquid_mass_fraction < 0.9 ||
        p.minimum_liquid_mass_fraction > 1.0 ||
        !std::isfinite(p.minimum_wall_temperature_k) ||
        !std::isfinite(p.maximum_wall_temperature_k) ||
        !std::isfinite(p.nominal_wall_temperature_k) ||
        p.minimum_wall_temperature_k >= p.maximum_wall_temperature_k ||
        p.nominal_wall_temperature_k < p.minimum_wall_temperature_k ||
        p.nominal_wall_temperature_k > p.maximum_wall_temperature_k) {
        throw std::invalid_argument(
            "two-stream heat-exchanger parameters are outside their domain");
    }
    validate_side_correlation(p.hot_side_correlation);
    validate_side_correlation(p.cold_side_correlation);
    if (p.heat_transfer_geometry.has_value()) {
        validate_two_side_heat_transfer_geometry(
            *p.heat_transfer_geometry,
            p.hot_side_conductance_w_k,
            p.cold_side_conductance_w_k);
    }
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

physics::SinglePhaseTransportState transport_state(
    const thermo::PhaseState& state) {
    return {
        .dynamic_viscosity_pa_s = state.dynamic_viscosity_pa_s,
        .thermal_conductivity_w_m_k = state.thermal_conductivity_w_m_k,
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
        .thermal_conductivity_w_m_k = state.thermal_conductivity_w_m_k,
        .specific_heat_cp_j_kg_k = state.specific_heat_cp_j_kg_k,
    };
}

void apply_transport_derivatives(
    thermo::PhaseState& target,
    const TwoPhaseFluidEndpoint& endpoint,
    const double pressure_pa,
    const double enthalpy_j_kg) {
    const auto backend = endpoint.property_backend != nullptr
        ? endpoint.property_backend
        : std::make_shared<thermo::Seuif97Backend>();
    const auto value = backend->evaluate_transport_with_derivatives(
        thermo::PressureEnthalpyPoint{pressure_pa, enthalpy_j_kg});
    target.temperature_k = value.state.temperature_k;
    target.dynamic_viscosity_pa_s = value.state.dynamic_viscosity_pa_s;
    target.thermal_conductivity_w_m_k =
        value.state.thermal_conductivity_w_m_k;
    target.specific_heat_cp_j_kg_k = value.state.specific_heat_cp_j_kg_k;
    target.d_temperature_d_pressure =
        value.d_temperature_d_pressure_at_enthalpy;
    target.d_temperature_d_enthalpy =
        value.d_temperature_d_enthalpy_at_pressure;
    target.d_viscosity_d_pressure =
        value.d_viscosity_d_pressure_at_enthalpy;
    target.d_viscosity_d_enthalpy =
        value.d_viscosity_d_enthalpy_at_pressure;
    target.d_conductivity_d_pressure =
        value.d_conductivity_d_pressure_at_enthalpy;
    target.d_conductivity_d_enthalpy =
        value.d_conductivity_d_enthalpy_at_pressure;
    target.d_specific_heat_cp_d_pressure =
        value.d_specific_heat_cp_d_pressure_at_enthalpy;
    target.d_specific_heat_cp_d_enthalpy =
        value.d_specific_heat_cp_d_enthalpy_at_pressure;
}

SegmentHeatEvaluation evaluate_segment_heat(
    const std::optional<HeatExchangerSideCorrelation>& correlation,
    const double design_conductance_w_k,
    const std::size_t segment_count,
    const TwoSideHeatTransferGeometry* heat_transfer_geometry,
    const bool first_side,
    const double mass_flow_kg_s,
    const double design_mass_flow_kg_s,
    const double average_pressure_pa,
    const thermo::PhaseState& bulk,
    const physics::SinglePhaseTransportState* reference_transport,
    const double wall_temperature_k,
    const double bulk_temperature_sign) {
    double multiplier = 1.0;
    double d_multiplier_d_flow = 0.0;
    double d_multiplier_d_pressure = 0.0;
    double d_multiplier_d_enthalpy = 0.0;
    SegmentHeatEvaluation result;
    if (correlation.has_value()) {
        const auto& value = *correlation;
        if (value.heat_transfer_model ==
            physics::SinglePhaseHeatTransferModel::reynolds_prandtl) {
            if (reference_transport == nullptr) {
                throw std::logic_error(
                    "two-stream reference transport is missing");
            }
            const auto physical =
                physics::evaluate_single_phase_forced_convection(
                    {
                        .design_mass_flow_kg_s = design_mass_flow_kg_s,
                        .flow_area_m2 = value.flow_area_m2,
                        .hydraulic_diameter_m = value.hydraulic_diameter_m,
                        .minimum_multiplier =
                            value.minimum_heat_transfer_multiplier,
                        .maximum_multiplier =
                            value.maximum_heat_transfer_multiplier,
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
                    mass_flow_kg_s / design_mass_flow_kg_s,
                    value.heat_transfer_mass_flow_exponent) *
                std::pow(
                    bulk.temperature_k / value.reference_temperature_k,
                    value.heat_transfer_temperature_exponent) *
                std::pow(
                    average_pressure_pa / value.reference_pressure_pa,
                    value.heat_transfer_pressure_exponent);
            d_multiplier_d_flow = multiplier *
                value.heat_transfer_mass_flow_exponent / mass_flow_kg_s;
            const double d_multiplier_d_temperature = multiplier *
                value.heat_transfer_temperature_exponent /
                bulk.temperature_k;
            d_multiplier_d_pressure = multiplier *
                    value.heat_transfer_pressure_exponent /
                    average_pressure_pa +
                d_multiplier_d_temperature *
                    bulk.d_temperature_d_pressure;
            d_multiplier_d_enthalpy = d_multiplier_d_temperature *
                bulk.d_temperature_d_enthalpy;
        }
    }
    const double base_segment_conductance_w_k =
        design_conductance_w_k / static_cast<double>(segment_count);
    double d_conductance_d_multiplier_w_k =
        base_segment_conductance_w_k;
    if (heat_transfer_geometry != nullptr) {
        const double area_m2 = first_side
            ? heat_transfer_geometry->first_side_area_m2
            : heat_transfer_geometry->second_side_area_m2;
        const double fouling_resistance_m2_k_w = first_side
            ? heat_transfer_geometry->first_side_fouling_resistance_m2_k_w
            : heat_transfer_geometry->second_side_fouling_resistance_m2_k_w;
        const HeatTransferSurfaceEvaluation surface =
            evaluate_heat_transfer_surface(
                design_conductance_w_k,
                segment_count,
                multiplier,
                area_m2,
                fouling_resistance_m2_k_w,
                0.5 * heat_transfer_geometry->wall_thermal_resistance_k_w);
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
        (bulk.temperature_k - wall_temperature_k);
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
}

std::array<std::size_t, 4U> endpoint_rows(
    const TwoPhaseFluidEndpoint& endpoint,
    const solver::DofLayout& layout) {
    std::array<std::size_t, 4U> rows{};
    for (std::size_t index = 0U; index < rows.size(); ++index) {
        rows[index] = endpoint.kind == TwoPhaseFluidEndpointKind::network_node
            ? layout.node_row(endpoint.node_index, static_cast<solver::NodeEquation>(index))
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

std::size_t endpoint_liquid_enthalpy_column(
    const TwoPhaseFluidEndpoint& endpoint,
    const solver::DofLayout& layout) {
    return endpoint.kind == TwoPhaseFluidEndpointKind::network_node
        ? layout.node_dof(endpoint.node_index, solver::NodeVariable::liquid_enthalpy)
        : layout.device_dof(endpoint.device_value_indices[3]);
}

double liquid_mass_fraction(
    const core::NodeState& state,
    const thermo::PhasePropertyBackend& properties) {
    const double vapor_density = properties.evaluate({
        thermo::Phase::vapor, state.pressure_pa,
        state.vapor_enthalpy_j_kg}).density_kg_m3;
    const double liquid_density = properties.evaluate({
        thermo::Phase::liquid, state.pressure_pa,
        state.liquid_enthalpy_j_kg}).density_kg_m3;
    const double vapor_inventory = state.void_fraction * vapor_density;
    const double liquid_inventory =
        (1.0 - state.void_fraction) * liquid_density;
    return liquid_inventory / (vapor_inventory + liquid_inventory);
}

void add_jacobian(
    TwoStreamHeatExchangerEvaluation& value,
    const std::size_t row,
    const std::size_t column,
    const double derivative) {
    value.jacobian[
        row * maximum_heat_exchanger_coordinates + column] += derivative;
}

class CompiledTwoStreamHeatExchangerBlock final
    : public solver::CompiledEquationBlock {
public:
    CompiledTwoStreamHeatExchangerBlock(
        TwoStreamHeatExchangerParameters parameters,
        solver::EquationBlockDescriptor descriptor,
        const solver::EquationBlockLocation location,
        const solver::CscPattern& pattern)
        : parameters_(std::move(parameters)),
          descriptor_(std::move(descriptor)),
          location_(location),
          hot_inlet_rows_(endpoint_rows(parameters_.hot_inlet, pattern.layout())),
          hot_outlet_rows_(endpoint_rows(parameters_.hot_outlet, pattern.layout())),
          cold_inlet_rows_(endpoint_rows(parameters_.cold_inlet, pattern.layout())),
          cold_outlet_rows_(endpoint_rows(parameters_.cold_outlet, pattern.layout())),
          properties_(parameters_.hot_inlet.phase_property_backend != nullptr
                  ? parameters_.hot_inlet.phase_property_backend
                  : thermo::default_water_steam_phase_property_backend()) {
        if (parameters_.first_device_value != location_.device_value_begin) {
            throw std::logic_error(
                "two-stream heat-exchanger coordinates are misaligned");
        }
        coordinate_count_ = heat_exchanger_external_coordinate_count +
            descriptor_.variables.size();
        equation_count_ = descriptor_.equation_count;
        columns_[hot_inlet_pressure] = endpoint_pressure_column(
            parameters_.hot_inlet, pattern.layout());
        columns_[hot_inlet_enthalpy] = endpoint_liquid_enthalpy_column(
            parameters_.hot_inlet, pattern.layout());
        columns_[hot_outlet_pressure] = endpoint_pressure_column(
            parameters_.hot_outlet, pattern.layout());
        columns_[cold_inlet_pressure] = endpoint_pressure_column(
            parameters_.cold_inlet, pattern.layout());
        columns_[cold_inlet_enthalpy] = endpoint_liquid_enthalpy_column(
            parameters_.cold_inlet, pattern.layout());
        columns_[cold_outlet_pressure] = endpoint_pressure_column(
            parameters_.cold_outlet, pattern.layout());
        for (std::size_t index = heat_exchanger_external_coordinate_count;
             index < coordinate_count_; ++index) {
            columns_[index] = location_.global_variable_begin +
                index - heat_exchanger_external_coordinate_count;
        }
        for (std::size_t row = 0U; row < equation_count_; ++row) {
            for (std::size_t column = 0U; column < coordinate_count_; ++column) {
                local_slots_[row * maximum_heat_exchanger_coordinates + column] =
                    required_slot(
                        pattern, location_.global_equation_begin + row,
                        columns_[column]);
            }
        }
        hot_inlet_mass_slot_ = required_slot(
            pattern, hot_inlet_rows_[1], columns_[hot_flow_coordinate()]);
        hot_outlet_mass_slot_ = required_slot(
            pattern, hot_outlet_rows_[1], columns_[hot_flow_coordinate()]);
        cold_inlet_mass_slot_ = required_slot(
            pattern, cold_inlet_rows_[1], columns_[cold_flow_coordinate()]);
        cold_outlet_mass_slot_ = required_slot(
            pattern, cold_outlet_rows_[1], columns_[cold_flow_coordinate()]);
        hot_inlet_energy_slots_[0] = required_slot(
            pattern, hot_inlet_rows_[3], columns_[hot_inlet_enthalpy]);
        hot_inlet_energy_slots_[1] = required_slot(
            pattern, hot_inlet_rows_[3], columns_[hot_flow_coordinate()]);
        hot_outlet_energy_slots_[0] = required_slot(
            pattern, hot_outlet_rows_[3], columns_[hot_flow_coordinate()]);
        hot_outlet_energy_slots_[1] = required_slot(
            pattern, hot_outlet_rows_[3],
            columns_[hot_enthalpy_coordinate(parameters_.segment_count - 1U)]);
        cold_inlet_energy_slots_[0] = required_slot(
            pattern, cold_inlet_rows_[3], columns_[cold_inlet_enthalpy]);
        cold_inlet_energy_slots_[1] = required_slot(
            pattern, cold_inlet_rows_[3], columns_[cold_flow_coordinate()]);
        cold_outlet_energy_slots_[0] = required_slot(
            pattern, cold_outlet_rows_[3], columns_[cold_flow_coordinate()]);
        cold_outlet_energy_slots_[1] = required_slot(
            pattern, cold_outlet_rows_[3], columns_[cold_enthalpy_coordinate(
                parameters_.segment_count, parameters_.segment_count - 1U)]);
    }

    [[nodiscard]] const solver::EquationBlockDescriptor& descriptor()
        const noexcept override { return descriptor_; }
    [[nodiscard]] solver::EquationBlockLocation location()
        const noexcept override { return location_; }

    void initialize_inputs(
        const core::ModelState& initial,
        const std::span<double> inputs) const override {
        if (!inputs.empty()) {
            throw std::invalid_argument(
                "two-stream heat exchanger does not accept runtime scalar inputs");
        }
        static_cast<void>(evaluate_two_stream_heat_exchanger(
            parameters_, initial, initial, 0.02));
    }

    [[nodiscard]] bool input_is_valid(
        const std::size_t, const double) const noexcept override { return false; }

    void update_scales(
        const core::ModelState& previous,
        const double step_s,
        const std::span<double> row_scales,
        const std::span<double> column_scales) const override {
        if (!std::isfinite(step_s) || step_s <= 0.0 ||
            row_scales.size() < location_.global_equation_begin + equation_count_ ||
            column_scales.size() < location_.global_variable_begin +
                descriptor_.variables.size()) {
            throw std::invalid_argument(
                "two-stream heat-exchanger scale context is invalid");
        }
        const double thermal_power_scale = std::max({
            1.0,
            parameters_.maximum_hot_mass_flow_kg_s * 1.0e6,
            parameters_.maximum_cold_mass_flow_kg_s * 1.0e6,
            parameters_.wall_heat_capacity_j_k *
                parameters_.nominal_wall_temperature_k / step_s});
        row_scales[location_.global_equation_begin] =
            parameters_.hot_design_pressure_drop_pa;
        row_scales[location_.global_equation_begin + 1U] =
            parameters_.cold_design_pressure_drop_pa;
        for (std::size_t row = 2U; row < equation_count_; ++row) {
            row_scales[location_.global_equation_begin + row] =
                thermal_power_scale;
        }
        for (std::size_t index = 0U; index < descriptor_.variables.size(); ++index) {
            column_scales[location_.global_variable_begin + index] =
                descriptor_.variables[index].nominal_scale;
        }
        static_cast<void>(previous);
    }

    void accumulate_flow_local_loss(
        const core::ModelState&, const std::span<double>) const override {}

    void assemble(
        const solver::EquationBlockAssemblyContext& context,
        solver::SparseSystem& system) const override {
        if (!context.inputs.empty()) {
            throw std::invalid_argument(
                "two-stream heat exchanger received unexpected inputs");
        }
        const TwoStreamHeatExchangerEvaluation value =
            evaluate_two_stream_heat_exchanger(
                parameters_, context.previous, context.candidate, context.step_s);
        for (std::size_t row = 0U; row < equation_count_; ++row) {
            system.add_residual(
                location_.global_equation_begin + row, value.residuals[row]);
            for (std::size_t column = 0U; column < coordinate_count_; ++column) {
                system.add_jacobian(
                    local_slots_[row * maximum_heat_exchanger_coordinates + column],
                    value.jacobian[
                        row * maximum_heat_exchanger_coordinates + column]);
            }
        }

        system.add_residual(hot_inlet_rows_[1], value.hot_mass_flow_kg_s);
        system.add_residual(hot_outlet_rows_[1], -value.hot_mass_flow_kg_s);
        system.add_residual(cold_inlet_rows_[1], value.cold_mass_flow_kg_s);
        system.add_residual(cold_outlet_rows_[1], -value.cold_mass_flow_kg_s);
        system.add_jacobian(hot_inlet_mass_slot_, 1.0);
        system.add_jacobian(hot_outlet_mass_slot_, -1.0);
        system.add_jacobian(cold_inlet_mass_slot_, 1.0);
        system.add_jacobian(cold_outlet_mass_slot_, -1.0);

        system.add_residual(
            hot_inlet_rows_[3],
            value.hot_mass_flow_kg_s * value.hot_inlet_enthalpy_j_kg);
        system.add_residual(
            hot_outlet_rows_[3],
            -value.hot_mass_flow_kg_s * value.hot_outlet_enthalpy_j_kg);
        system.add_residual(
            cold_inlet_rows_[3],
            value.cold_mass_flow_kg_s * value.cold_inlet_enthalpy_j_kg);
        system.add_residual(
            cold_outlet_rows_[3],
            -value.cold_mass_flow_kg_s * value.cold_outlet_enthalpy_j_kg);
        system.add_jacobian(
            hot_inlet_energy_slots_[0], value.hot_mass_flow_kg_s);
        system.add_jacobian(
            hot_inlet_energy_slots_[1], value.hot_inlet_enthalpy_j_kg);
        system.add_jacobian(
            hot_outlet_energy_slots_[0], -value.hot_outlet_enthalpy_j_kg);
        system.add_jacobian(
            hot_outlet_energy_slots_[1], -value.hot_mass_flow_kg_s);
        system.add_jacobian(
            cold_inlet_energy_slots_[0], value.cold_mass_flow_kg_s);
        system.add_jacobian(
            cold_inlet_energy_slots_[1], value.cold_inlet_enthalpy_j_kg);
        system.add_jacobian(
            cold_outlet_energy_slots_[0], -value.cold_outlet_enthalpy_j_kg);
        system.add_jacobian(
            cold_outlet_energy_slots_[1], -value.cold_mass_flow_kg_s);
    }

    [[nodiscard]] bool state_is_valid(
        const core::ModelState& candidate) const noexcept override {
        try {
            const std::size_t last = wall_temperature_value(
                parameters_, parameters_.segment_count - 1U);
            if (candidate.device_values.size() <= last) {
                return false;
            }
            const double hot_flow =
                candidate.device_values[hot_flow_value(parameters_)];
            const double cold_flow =
                candidate.device_values[cold_flow_value(parameters_)];
            if (!std::isfinite(hot_flow) || hot_flow <= 0.0 ||
                hot_flow > parameters_.maximum_hot_mass_flow_kg_s ||
                !std::isfinite(cold_flow) || cold_flow <= 0.0 ||
                cold_flow > parameters_.maximum_cold_mass_flow_kg_s) {
                return false;
            }
            const std::array<core::NodeState, 4U> states{
                two_phase_fluid_endpoint_state(parameters_.hot_inlet, candidate),
                two_phase_fluid_endpoint_state(parameters_.hot_outlet, candidate),
                two_phase_fluid_endpoint_state(parameters_.cold_inlet, candidate),
                two_phase_fluid_endpoint_state(parameters_.cold_outlet, candidate)};
            if (states[0].pressure_pa <= states[1].pressure_pa ||
                states[2].pressure_pa <= states[3].pressure_pa) {
                return false;
            }
            for (const auto& state : states) {
                if (liquid_mass_fraction(state, *properties_) <
                    parameters_.minimum_liquid_mass_fraction) {
                    return false;
                }
            }
            const double hot_average_pressure =
                0.5 * (states[0].pressure_pa + states[1].pressure_pa);
            const double cold_average_pressure =
                0.5 * (states[2].pressure_pa + states[3].pressure_pa);
            for (std::size_t segment = 0U;
                 segment < parameters_.segment_count; ++segment) {
                const double hot_enthalpy = candidate.device_values[
                    hot_enthalpy_value(parameters_, segment)];
                const double cold_enthalpy = candidate.device_values[
                    cold_enthalpy_value(parameters_, segment)];
                const double wall_temperature = candidate.device_values[
                    wall_temperature_value(parameters_, segment)];
                if (!std::isfinite(wall_temperature) ||
                    wall_temperature < parameters_.minimum_wall_temperature_k ||
                    wall_temperature > parameters_.maximum_wall_temperature_k) {
                    return false;
                }
                static_cast<void>(properties_->evaluate({
                    thermo::Phase::liquid, hot_average_pressure, hot_enthalpy}));
                static_cast<void>(properties_->evaluate({
                    thermo::Phase::liquid, cold_average_pressure, cold_enthalpy}));
            }
            return true;
        } catch (...) {
            return false;
        }
    }

private:
    static std::size_t required_slot(
        const solver::CscPattern& pattern,
        const std::size_t row,
        const std::size_t column) {
        const std::optional<std::size_t> slot = pattern.find_slot(row, column);
        if (!slot.has_value()) {
            throw std::logic_error(
                "two-stream heat-exchanger sparse entry was not declared");
        }
        return *slot;
    }

    TwoStreamHeatExchangerParameters parameters_;
    solver::EquationBlockDescriptor descriptor_;
    solver::EquationBlockLocation location_;
    std::size_t equation_count_{};
    std::size_t coordinate_count_{};
    std::array<std::size_t, 4U> hot_inlet_rows_{};
    std::array<std::size_t, 4U> hot_outlet_rows_{};
    std::array<std::size_t, 4U> cold_inlet_rows_{};
    std::array<std::size_t, 4U> cold_outlet_rows_{};
    std::array<std::size_t, maximum_heat_exchanger_coordinates> columns_{};
    std::array<std::size_t,
        maximum_heat_exchanger_equations * maximum_heat_exchanger_coordinates>
        local_slots_{};
    std::size_t hot_inlet_mass_slot_{};
    std::size_t hot_outlet_mass_slot_{};
    std::size_t cold_inlet_mass_slot_{};
    std::size_t cold_outlet_mass_slot_{};
    std::array<std::size_t, 2U> hot_inlet_energy_slots_{};
    std::array<std::size_t, 2U> hot_outlet_energy_slots_{};
    std::array<std::size_t, 2U> cold_inlet_energy_slots_{};
    std::array<std::size_t, 2U> cold_outlet_energy_slots_{};
    std::shared_ptr<const thermo::PhasePropertyBackend> properties_;
};

}  // namespace

TwoStreamHeatExchangerEvaluation evaluate_two_stream_heat_exchanger(
    const TwoStreamHeatExchangerParameters& p,
    const core::ModelState& previous,
    const core::ModelState& candidate,
    const double step_s) {
    validate_parameters(p);
    if (!std::isfinite(step_s) || step_s <= 0.0) {
        throw std::invalid_argument(
            "two-stream heat-exchanger step must be positive");
    }
    const std::size_t last_value =
        wall_temperature_value(p, p.segment_count - 1U);
    if (previous.device_values.size() <= last_value ||
        candidate.device_values.size() <= last_value) {
        throw std::invalid_argument(
            "two-stream heat-exchanger state shape is invalid");
    }
    const core::NodeState hot_inlet =
        two_phase_fluid_endpoint_state(p.hot_inlet, candidate);
    const core::NodeState hot_outlet =
        two_phase_fluid_endpoint_state(p.hot_outlet, candidate);
    const core::NodeState cold_inlet =
        two_phase_fluid_endpoint_state(p.cold_inlet, candidate);
    const core::NodeState cold_outlet =
        two_phase_fluid_endpoint_state(p.cold_outlet, candidate);
    const double hot_flow = candidate.device_values[hot_flow_value(p)];
    const double cold_flow = candidate.device_values[cold_flow_value(p)];
    if (!std::isfinite(hot_flow) || !std::isfinite(cold_flow)) {
        throw std::invalid_argument(
            "two-stream heat-exchanger flow is not finite");
    }

    TwoStreamHeatExchangerEvaluation value;
    value.segment_count = p.segment_count;
    value.equation_count = 2U + 3U * p.segment_count;
    value.coordinate_count =
        heat_exchanger_external_coordinate_count + value.equation_count;
    value.hot_mass_flow_kg_s = hot_flow;
    value.cold_mass_flow_kg_s = cold_flow;
    value.hot_pressure_drop_pa = hot_inlet.pressure_pa - hot_outlet.pressure_pa;
    value.cold_pressure_drop_pa = cold_inlet.pressure_pa - cold_outlet.pressure_pa;
    value.hot_inlet_enthalpy_j_kg = hot_inlet.liquid_enthalpy_j_kg;
    value.hot_outlet_enthalpy_j_kg = candidate.device_values[
        hot_enthalpy_value(p, p.segment_count - 1U)];
    value.cold_inlet_enthalpy_j_kg = cold_inlet.liquid_enthalpy_j_kg;
    value.cold_outlet_enthalpy_j_kg = candidate.device_values[
        cold_enthalpy_value(p, p.segment_count - 1U)];

    const auto properties = p.hot_inlet.phase_property_backend != nullptr
        ? p.hot_inlet.phase_property_backend
        : thermo::default_water_steam_phase_property_backend();
    value.hot_inlet_temperature_k = properties->evaluate({
        thermo::Phase::liquid, hot_inlet.pressure_pa,
        value.hot_inlet_enthalpy_j_kg}).temperature_k;
    value.hot_outlet_temperature_k = properties->evaluate({
        thermo::Phase::liquid, hot_outlet.pressure_pa,
        value.hot_outlet_enthalpy_j_kg}).temperature_k;
    value.cold_inlet_temperature_k = properties->evaluate({
        thermo::Phase::liquid, cold_inlet.pressure_pa,
        value.cold_inlet_enthalpy_j_kg}).temperature_k;
    value.cold_outlet_temperature_k = properties->evaluate({
        thermo::Phase::liquid, cold_outlet.pressure_pa,
        value.cold_outlet_enthalpy_j_kg}).temperature_k;

    value.residuals[0] = value.hot_pressure_drop_pa -
        p.hot_design_pressure_drop_pa *
            std::pow(hot_flow / p.hot_design_mass_flow_kg_s, 2.0);
    value.residuals[1] = value.cold_pressure_drop_pa -
        p.cold_design_pressure_drop_pa *
            std::pow(cold_flow / p.cold_design_mass_flow_kg_s, 2.0);
    add_jacobian(value, 0U, hot_inlet_pressure, 1.0);
    add_jacobian(value, 0U, hot_outlet_pressure, -1.0);
    add_jacobian(
        value, 0U, hot_flow_coordinate(),
        -2.0 * p.hot_design_pressure_drop_pa * hot_flow /
            (p.hot_design_mass_flow_kg_s * p.hot_design_mass_flow_kg_s));
    add_jacobian(value, 1U, cold_inlet_pressure, 1.0);
    add_jacobian(value, 1U, cold_outlet_pressure, -1.0);
    add_jacobian(
        value, 1U, cold_flow_coordinate(),
        -2.0 * p.cold_design_pressure_drop_pa * cold_flow /
            (p.cold_design_mass_flow_kg_s * p.cold_design_mass_flow_kg_s));

    const double hot_pressure_average =
        0.5 * (hot_inlet.pressure_pa + hot_outlet.pressure_pa);
    const double cold_pressure_average =
        0.5 * (cold_inlet.pressure_pa + cold_outlet.pressure_pa);
    const double wall_segment_capacity =
        p.wall_heat_capacity_j_k / static_cast<double>(p.segment_count);
    value.minimum_wall_temperature_k = std::numeric_limits<double>::infinity();
    value.maximum_wall_temperature_k = -std::numeric_limits<double>::infinity();

    std::array<thermo::PhaseState, maximum_heat_exchanger_segments> hot_bulk{};
    std::array<thermo::PhaseState, maximum_heat_exchanger_segments> cold_bulk{};
    std::array<SegmentHeatEvaluation, maximum_heat_exchanger_segments>
        hot_heat{};
    std::array<SegmentHeatEvaluation, maximum_heat_exchanger_segments>
        cold_heat{};
    const bool hot_transport_required = p.hot_side_correlation.has_value() &&
        p.hot_side_correlation->heat_transfer_model ==
            physics::SinglePhaseHeatTransferModel::reynolds_prandtl;
    const bool cold_transport_required = p.cold_side_correlation.has_value() &&
        p.cold_side_correlation->heat_transfer_model ==
            physics::SinglePhaseHeatTransferModel::reynolds_prandtl;
    std::optional<physics::SinglePhaseTransportState> hot_reference_transport;
    std::optional<physics::SinglePhaseTransportState> cold_reference_transport;
    if (hot_transport_required) {
        hot_reference_transport = reference_transport_state(
            p.hot_inlet, *p.hot_side_correlation);
    }
    if (cold_transport_required) {
        cold_reference_transport = reference_transport_state(
            p.cold_inlet, *p.cold_side_correlation);
    }
    for (std::size_t segment = 0U; segment < p.segment_count; ++segment) {
        const double hot_enthalpy_in = segment == 0U
            ? hot_inlet.liquid_enthalpy_j_kg
            : candidate.device_values[hot_enthalpy_value(p, segment - 1U)];
        const double hot_enthalpy_out =
            candidate.device_values[hot_enthalpy_value(p, segment)];
        if (hot_transport_required) {
            apply_transport_derivatives(
                hot_bulk[segment],
                p.hot_inlet,
                hot_pressure_average,
                0.5 * (hot_enthalpy_in + hot_enthalpy_out));
        } else {
            hot_bulk[segment] = properties->evaluate({
                thermo::Phase::liquid, hot_pressure_average,
                0.5 * (hot_enthalpy_in + hot_enthalpy_out)});
        }
        const double wall_temperature =
            candidate.device_values[wall_temperature_value(p, segment)];
        hot_heat[segment] = evaluate_segment_heat(
            p.hot_side_correlation,
            p.hot_side_conductance_w_k,
            p.segment_count,
            p.heat_transfer_geometry.has_value()
                ? &*p.heat_transfer_geometry
                : nullptr,
            true,
            hot_flow,
            p.hot_design_mass_flow_kg_s,
            hot_pressure_average,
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
        value.residuals[row] = hot_flow *
            (hot_enthalpy_in - hot_enthalpy_out) -
            value.hot_segment_heat_w[segment];
        const std::size_t enthalpy_in_coordinate = segment == 0U
            ? hot_inlet_enthalpy
            : hot_enthalpy_coordinate(segment - 1U);
        const std::size_t enthalpy_out_coordinate =
            hot_enthalpy_coordinate(segment);
        add_jacobian(
            value, row, hot_inlet_pressure,
            -0.5 * hot_heat[segment].d_heat_d_average_pressure);
        add_jacobian(
            value, row, hot_outlet_pressure,
            -0.5 * hot_heat[segment].d_heat_d_average_pressure);
        add_jacobian(
            value, row, enthalpy_in_coordinate,
            hot_flow - hot_heat[segment].d_heat_d_inlet_enthalpy);
        add_jacobian(
            value, row, enthalpy_out_coordinate,
            -hot_flow - hot_heat[segment].d_heat_d_outlet_enthalpy);
        add_jacobian(
            value, row, hot_flow_coordinate(),
            hot_enthalpy_in - hot_enthalpy_out -
                hot_heat[segment].d_heat_d_mass_flow);
        add_jacobian(
            value, row, wall_temperature_coordinate(p.segment_count, segment),
            -hot_heat[segment].d_heat_d_wall_temperature);
    }

    for (std::size_t flow_segment = 0U;
         flow_segment < p.segment_count; ++flow_segment) {
        const std::size_t wall_segment =
            p.flow_arrangement == HeatExchangerFlowArrangement::co_current
            ? flow_segment
            : p.segment_count - 1U - flow_segment;
        const double cold_enthalpy_in = flow_segment == 0U
            ? cold_inlet.liquid_enthalpy_j_kg
            : candidate.device_values[
                  cold_enthalpy_value(p, flow_segment - 1U)];
        const double cold_enthalpy_out = candidate.device_values[
            cold_enthalpy_value(p, flow_segment)];
        if (cold_transport_required) {
            apply_transport_derivatives(
                cold_bulk[flow_segment],
                p.cold_inlet,
                cold_pressure_average,
                0.5 * (cold_enthalpy_in + cold_enthalpy_out));
        } else {
            cold_bulk[flow_segment] = properties->evaluate({
                thermo::Phase::liquid, cold_pressure_average,
                0.5 * (cold_enthalpy_in + cold_enthalpy_out)});
        }
        const double wall_temperature = candidate.device_values[
            wall_temperature_value(p, wall_segment)];
        cold_heat[flow_segment] = evaluate_segment_heat(
            p.cold_side_correlation,
            p.cold_side_conductance_w_k,
            p.segment_count,
            p.heat_transfer_geometry.has_value()
                ? &*p.heat_transfer_geometry
                : nullptr,
            false,
            cold_flow,
            p.cold_design_mass_flow_kg_s,
            cold_pressure_average,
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
        value.residuals[row] = cold_flow *
            (cold_enthalpy_out - cold_enthalpy_in) -
            value.cold_segment_heat_w[wall_segment];
        const std::size_t enthalpy_in_coordinate = flow_segment == 0U
            ? cold_inlet_enthalpy
            : cold_enthalpy_coordinate(p.segment_count, flow_segment - 1U);
        const std::size_t enthalpy_out_coordinate =
            cold_enthalpy_coordinate(p.segment_count, flow_segment);
        add_jacobian(
            value, row, cold_inlet_pressure,
            -0.5 * cold_heat[flow_segment].d_heat_d_average_pressure);
        add_jacobian(
            value, row, cold_outlet_pressure,
            -0.5 * cold_heat[flow_segment].d_heat_d_average_pressure);
        add_jacobian(
            value, row, enthalpy_in_coordinate,
            -cold_flow -
                cold_heat[flow_segment].d_heat_d_inlet_enthalpy);
        add_jacobian(
            value, row, enthalpy_out_coordinate,
            cold_flow -
                cold_heat[flow_segment].d_heat_d_outlet_enthalpy);
        add_jacobian(
            value, row, cold_flow_coordinate(),
            cold_enthalpy_out - cold_enthalpy_in -
                cold_heat[flow_segment].d_heat_d_mass_flow);
        add_jacobian(
            value, row,
            wall_temperature_coordinate(p.segment_count, wall_segment),
            -cold_heat[flow_segment].d_heat_d_wall_temperature);
    }

    for (std::size_t wall_segment = 0U;
         wall_segment < p.segment_count; ++wall_segment) {
        const std::size_t cold_flow_segment =
            p.flow_arrangement == HeatExchangerFlowArrangement::co_current
            ? wall_segment
            : p.segment_count - 1U - wall_segment;
        const double wall_temperature = candidate.device_values[
            wall_temperature_value(p, wall_segment)];
        const double previous_wall_temperature = previous.device_values[
            wall_temperature_value(p, wall_segment)];
        const std::size_t row = 2U + 2U * p.segment_count + wall_segment;
        value.residuals[row] = wall_segment_capacity *
            (wall_temperature - previous_wall_temperature) / step_s -
            value.hot_segment_heat_w[wall_segment] +
            value.cold_segment_heat_w[wall_segment];

        const std::size_t hot_enthalpy_in_coordinate = wall_segment == 0U
            ? hot_inlet_enthalpy
            : hot_enthalpy_coordinate(wall_segment - 1U);
        const std::size_t hot_enthalpy_out_coordinate =
            hot_enthalpy_coordinate(wall_segment);
        add_jacobian(
            value, row, hot_inlet_pressure,
            -0.5 * hot_heat[wall_segment].d_heat_d_average_pressure);
        add_jacobian(
            value, row, hot_outlet_pressure,
            -0.5 * hot_heat[wall_segment].d_heat_d_average_pressure);
        add_jacobian(
            value, row, hot_enthalpy_in_coordinate,
            -hot_heat[wall_segment].d_heat_d_inlet_enthalpy);
        add_jacobian(
            value, row, hot_enthalpy_out_coordinate,
            -hot_heat[wall_segment].d_heat_d_outlet_enthalpy);
        add_jacobian(
            value, row, hot_flow_coordinate(),
            -hot_heat[wall_segment].d_heat_d_mass_flow);

        const std::size_t cold_enthalpy_in_coordinate = cold_flow_segment == 0U
            ? cold_inlet_enthalpy
            : cold_enthalpy_coordinate(
                  p.segment_count, cold_flow_segment - 1U);
        const std::size_t cold_enthalpy_out_coordinate =
            cold_enthalpy_coordinate(p.segment_count, cold_flow_segment);
        add_jacobian(
            value, row, cold_inlet_pressure,
            0.5 *
                cold_heat[cold_flow_segment].d_heat_d_average_pressure);
        add_jacobian(
            value, row, cold_outlet_pressure,
            0.5 *
                cold_heat[cold_flow_segment].d_heat_d_average_pressure);
        add_jacobian(
            value, row, cold_enthalpy_in_coordinate,
            cold_heat[cold_flow_segment].d_heat_d_inlet_enthalpy);
        add_jacobian(
            value, row, cold_enthalpy_out_coordinate,
            cold_heat[cold_flow_segment].d_heat_d_outlet_enthalpy);
        add_jacobian(
            value, row, cold_flow_coordinate(),
            cold_heat[cold_flow_segment].d_heat_d_mass_flow);
        add_jacobian(
            value, row,
            wall_temperature_coordinate(p.segment_count, wall_segment),
            wall_segment_capacity / step_s -
                hot_heat[wall_segment].d_heat_d_wall_temperature +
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

TwoStreamHeatExchangerEquationBlockDefinition::
    TwoStreamHeatExchangerEquationBlockDefinition(
        TwoStreamHeatExchangerParameters parameters)
    : parameters_(std::move(parameters)) {
    validate_parameters(parameters_);
    descriptor_.type_id =
        parameters_.application ==
                TwoStreamHeatExchangerApplication::drain_cooling
        ? "drain_cooler_v1"
        : "two_stream_heat_exchanger_v1";
    descriptor_.equation_count = 2U + 3U * parameters_.segment_count;
    descriptor_.variables.reserve(descriptor_.equation_count);
    descriptor_.variables.push_back({
        .id = "hot_mass_flow_kg_s",
        .kind = solver::EquationVariableKind::algebraic,
        .nominal_scale = parameters_.hot_design_mass_flow_kg_s,
        .minimum = 0.0,
        .maximum = parameters_.maximum_hot_mass_flow_kg_s,
        .snapshot_required = true,
        .unit = "kg/s"});
    descriptor_.variables.push_back({
        .id = "cold_mass_flow_kg_s",
        .kind = solver::EquationVariableKind::algebraic,
        .nominal_scale = parameters_.cold_design_mass_flow_kg_s,
        .minimum = 0.0,
        .maximum = parameters_.maximum_cold_mass_flow_kg_s,
        .snapshot_required = true,
        .unit = "kg/s"});
    for (std::size_t segment = 0U; segment < parameters_.segment_count; ++segment) {
        descriptor_.variables.push_back({
            .id = "hot_segment_" + std::to_string(segment + 1U) +
                "_outlet_enthalpy_j_kg",
            .kind = solver::EquationVariableKind::algebraic,
            .nominal_scale = 1.0e6,
            .minimum = 1.0e4,
            .maximum = 2.0e6,
            .snapshot_required = true,
            .unit = "J/kg"});
    }
    for (std::size_t segment = 0U; segment < parameters_.segment_count; ++segment) {
        descriptor_.variables.push_back({
            .id = "cold_segment_" + std::to_string(segment + 1U) +
                "_outlet_enthalpy_j_kg",
            .kind = solver::EquationVariableKind::algebraic,
            .nominal_scale = 1.0e6,
            .minimum = 1.0e4,
            .maximum = 2.0e6,
            .snapshot_required = true,
            .unit = "J/kg"});
    }
    for (std::size_t segment = 0U; segment < parameters_.segment_count; ++segment) {
        descriptor_.variables.push_back({
            .id = "wall_segment_" + std::to_string(segment + 1U) +
                "_temperature_k",
            .kind = solver::EquationVariableKind::differential,
            .nominal_scale = parameters_.nominal_wall_temperature_k,
            .minimum = parameters_.minimum_wall_temperature_k,
            .maximum = parameters_.maximum_wall_temperature_k,
            .snapshot_required = true,
            .unit = "K"});
    }
}

const solver::EquationBlockDescriptor&
TwoStreamHeatExchangerEquationBlockDefinition::descriptor() const noexcept {
    return descriptor_;
}

void TwoStreamHeatExchangerEquationBlockDefinition::append_sparsity(
    const solver::EquationBlockLocation location,
    const solver::DofLayout& layout,
    std::vector<solver::SparseEntry>& entries) const {
    const std::size_t coordinate_count =
        heat_exchanger_external_coordinate_count + descriptor_.variables.size();
    std::array<std::size_t, maximum_heat_exchanger_coordinates> columns{};
    columns[hot_inlet_pressure] = endpoint_pressure_column(parameters_.hot_inlet, layout);
    columns[hot_inlet_enthalpy] = endpoint_liquid_enthalpy_column(parameters_.hot_inlet, layout);
    columns[hot_outlet_pressure] = endpoint_pressure_column(parameters_.hot_outlet, layout);
    columns[cold_inlet_pressure] = endpoint_pressure_column(parameters_.cold_inlet, layout);
    columns[cold_inlet_enthalpy] = endpoint_liquid_enthalpy_column(parameters_.cold_inlet, layout);
    columns[cold_outlet_pressure] = endpoint_pressure_column(parameters_.cold_outlet, layout);
    for (std::size_t index = heat_exchanger_external_coordinate_count;
         index < coordinate_count; ++index) {
        columns[index] = location.global_variable_begin +
            index - heat_exchanger_external_coordinate_count;
    }
    for (std::size_t row = 0U; row < descriptor_.equation_count; ++row) {
        for (std::size_t column = 0U; column < coordinate_count; ++column) {
            entries.push_back({
                location.global_equation_begin + row, columns[column]});
        }
    }
    const auto hot_inlet_rows = endpoint_rows(parameters_.hot_inlet, layout);
    const auto hot_outlet_rows = endpoint_rows(parameters_.hot_outlet, layout);
    const auto cold_inlet_rows = endpoint_rows(parameters_.cold_inlet, layout);
    const auto cold_outlet_rows = endpoint_rows(parameters_.cold_outlet, layout);
    entries.push_back({hot_inlet_rows[1], columns[hot_flow_coordinate()]});
    entries.push_back({hot_outlet_rows[1], columns[hot_flow_coordinate()]});
    entries.push_back({cold_inlet_rows[1], columns[cold_flow_coordinate()]});
    entries.push_back({cold_outlet_rows[1], columns[cold_flow_coordinate()]});
    entries.push_back({hot_inlet_rows[3], columns[hot_inlet_enthalpy]});
    entries.push_back({hot_inlet_rows[3], columns[hot_flow_coordinate()]});
    entries.push_back({hot_outlet_rows[3], columns[hot_flow_coordinate()]});
    entries.push_back({
        hot_outlet_rows[3],
        columns[hot_enthalpy_coordinate(parameters_.segment_count - 1U)]});
    entries.push_back({cold_inlet_rows[3], columns[cold_inlet_enthalpy]});
    entries.push_back({cold_inlet_rows[3], columns[cold_flow_coordinate()]});
    entries.push_back({cold_outlet_rows[3], columns[cold_flow_coordinate()]});
    entries.push_back({
        cold_outlet_rows[3],
        columns[cold_enthalpy_coordinate(
            parameters_.segment_count, parameters_.segment_count - 1U)]});
}

std::unique_ptr<solver::CompiledEquationBlock>
TwoStreamHeatExchangerEquationBlockDefinition::compile(
    const solver::EquationBlockLocation location,
    const solver::CscPattern& pattern) const {
    return std::make_unique<CompiledTwoStreamHeatExchangerBlock>(
        parameters_, descriptor_, location, pattern);
}

std::shared_ptr<const solver::EquationBlockDefinition>
make_two_stream_heat_exchanger_equation_block(
    TwoStreamHeatExchangerParameters parameters) {
    return std::make_shared<TwoStreamHeatExchangerEquationBlockDefinition>(
        std::move(parameters));
}

std::shared_ptr<const solver::EquationBlockDefinition>
make_drain_cooler_equation_block(
    TwoStreamHeatExchangerParameters parameters) {
    parameters.application =
        TwoStreamHeatExchangerApplication::drain_cooling;
    return std::make_shared<TwoStreamHeatExchangerEquationBlockDefinition>(
        std::move(parameters));
}

}  // namespace pts::devices
