#include "pts/devices/centrifugal_pump.hpp"

#include "pts/thermo/phase_property_access.hpp"

#include <algorithm>
#include <array>
#include <cmath>
#include <optional>
#include <stdexcept>
#include <utility>

namespace pts::devices {
namespace {

constexpr double gravity_m_s2 = 9.80665;
constexpr std::size_t inlet_pressure = 0U;
constexpr std::size_t inlet_enthalpy = 1U;
constexpr std::size_t outlet_pressure = 2U;
constexpr std::size_t shaft_speed = 3U;
constexpr std::size_t mass_flow = 4U;
constexpr std::size_t torque = 5U;
constexpr std::size_t outlet_enthalpy = 6U;
constexpr double power_speed_regularization_ratio = 1.0e-3;
constexpr double hydraulic_flow_regularization_ratio = 1.0e-3;
constexpr double water_critical_temperature_k = 647.096;
constexpr double water_critical_pressure_pa = 22.064e6;
constexpr double water_triple_temperature_k = 273.16;
constexpr double cavitation_reference_factor = 0.97;
constexpr double npsh_regularization_m = 1.0e-6;

struct VaporPressureEvaluation {
    double pressure_pa{};
    double d_pressure_d_temperature_pa_k{};
};

// IAPWS saturation-pressure correlation. It keeps the pump NPSH calculation
// local and differentiable without a property-table inversion in every Newton
// assembly.
VaporPressureEvaluation water_vapor_pressure(const double temperature_k) {
    const double temperature = std::clamp(
        temperature_k, water_triple_temperature_k,
        water_critical_temperature_k);
    const double tau = 1.0 - temperature / water_critical_temperature_k;
    constexpr std::array<double, 6> coefficients{
        -7.85951783, 1.84408259, -11.7866497,
        22.6807411, -15.9618719, 1.80122502};
    constexpr std::array<double, 6> exponents{
        1.0, 1.5, 3.0, 3.5, 4.0, 7.5};
    double sum{};
    double d_sum_d_tau{};
    for (std::size_t index = 0U; index < coefficients.size(); ++index) {
        sum += coefficients[index] * std::pow(tau, exponents[index]);
        if (tau > 0.0) {
            d_sum_d_tau += coefficients[index] * exponents[index] *
                std::pow(tau, exponents[index] - 1.0);
        }
    }
    const double exponent = water_critical_temperature_k / temperature * sum;
    const double pressure = water_critical_pressure_pa * std::exp(exponent);
    double derivative = pressure *
        (-water_critical_temperature_k * sum /
             (temperature * temperature) -
         d_sum_d_tau / temperature);
    if (temperature_k <= water_triple_temperature_k ||
        temperature_k >= water_critical_temperature_k) {
        derivative = 0.0;
    }
    return {pressure, derivative};
}

struct CavitationEvaluation {
    double inlet_vapor_pressure_pa{};
    double available_npsh_m{};
    double required_npsh_m{};
    double head_factor{1.0};
    std::array<double, centrifugal_pump_derivative_count> d_head_factor{};
};

CavitationEvaluation evaluate_cavitation(
    const CentrifugalPumpParameters& parameters,
    const thermo::PhaseState& inlet_liquid,
    const double inlet_pressure_pa,
    const double volume_flow_m3_s,
    const double d_volume_flow_d_pressure,
    const double d_volume_flow_d_enthalpy,
    const double speed_rad_s,
    const std::size_t upstream_pressure_index,
    const std::size_t upstream_enthalpy_index) {
    const VaporPressureEvaluation vapor =
        water_vapor_pressure(inlet_liquid.temperature_k);
    const double density = inlet_liquid.density_kg_m3;
    const double pressure_margin = inlet_pressure_pa - vapor.pressure_pa;
    const double available = pressure_margin / (density * gravity_m_s2);
    CavitationEvaluation result{
        .inlet_vapor_pressure_pa = vapor.pressure_pa,
        .available_npsh_m = available,
    };
    if (parameters.design_required_npsh_m == 0.0) {
        return result;
    }

    const double reference_speed = parameters.npsh_reference_speed_rad_s > 0.0
        ? parameters.npsh_reference_speed_rad_s : parameters.characteristic.design_speed_rad_s;
    const double reference_flow = parameters.npsh_reference_volume_flow_m3_s > 0.0
        ? parameters.npsh_reference_volume_flow_m3_s : parameters.characteristic.design_volume_flow_m3_s;
    const double speed_ratio = speed_rad_s / reference_speed;
    const double flow_ratio =
        volume_flow_m3_s /
        reference_flow;
    const double required = parameters.design_required_npsh_m *
        0.5 * (speed_ratio * speed_ratio + flow_ratio * flow_ratio);
    result.required_npsh_m = required;

    const double positive_available =
        0.5 * (available + std::hypot(available, npsh_regularization_m));
    const double d_positive_d_available = 0.5 *
        (1.0 + available / std::hypot(available, npsh_regularization_m));
    const double minimum_factor = parameters.minimum_cavitation_head_factor;
    const double degradation_weight =
        (1.0 - cavitation_reference_factor) /
        (cavitation_reference_factor - minimum_factor);
    const double available_squared = positive_available * positive_available;
    const double required_squared = required * required;
    const double denominator = available_squared +
        degradation_weight * required_squared +
        npsh_regularization_m * npsh_regularization_m;
    const double fraction = available_squared / denominator;
    result.head_factor = minimum_factor +
        (1.0 - minimum_factor) * fraction;

    const double d_factor_d_positive_available =
        (1.0 - minimum_factor) * 2.0 * positive_available *
        (denominator - available_squared) /
        (denominator * denominator);
    const double d_factor_d_required =
        -(1.0 - minimum_factor) * available_squared *
        2.0 * degradation_weight * required /
        (denominator * denominator);
    const double d_vapor_pressure_d_pressure =
        vapor.d_pressure_d_temperature_pa_k *
        inlet_liquid.d_temperature_d_pressure;
    const double d_vapor_pressure_d_enthalpy =
        vapor.d_pressure_d_temperature_pa_k *
        inlet_liquid.d_temperature_d_enthalpy;
    const double inverse_density_gravity = 1.0 / (density * gravity_m_s2);
    const double d_available_d_pressure =
        (1.0 - d_vapor_pressure_d_pressure) * inverse_density_gravity -
        pressure_margin * inlet_liquid.d_density_d_pressure /
            (density * density * gravity_m_s2);
    const double d_available_d_enthalpy =
        -d_vapor_pressure_d_enthalpy * inverse_density_gravity -
        pressure_margin * inlet_liquid.d_density_d_enthalpy /
            (density * density * gravity_m_s2);
    const double d_required_d_volume_flow =
        parameters.design_required_npsh_m * flow_ratio /
        reference_flow;
    const double d_required_d_speed =
        parameters.design_required_npsh_m * speed_ratio /
        reference_speed;
    const double d_factor_d_available =
        d_factor_d_positive_available * d_positive_d_available;
    result.d_head_factor[upstream_pressure_index] =
        d_factor_d_available * d_available_d_pressure +
        d_factor_d_required * d_required_d_volume_flow *
            d_volume_flow_d_pressure;
    result.d_head_factor[upstream_enthalpy_index] =
        d_factor_d_available * d_available_d_enthalpy +
        d_factor_d_required * d_required_d_volume_flow *
            d_volume_flow_d_enthalpy;
    result.d_head_factor[shaft_speed] =
        d_factor_d_required * d_required_d_speed;
    result.d_head_factor[mass_flow] =
        d_factor_d_required * d_required_d_volume_flow / density;
    return result;
}

int pump_operating_quadrant(
    const double speed_rad_s,
    const double mass_flow_kg_s) noexcept {
    if (speed_rad_s >= 0.0 && mass_flow_kg_s >= 0.0) {
        return 1;
    }
    if (speed_rad_s >= 0.0) {
        return 2;
    }
    return mass_flow_kg_s < 0.0 ? 3 : 4;
}

void validate_endpoint(const TwoPhaseFluidEndpoint& endpoint) {
    if (endpoint.component_id.empty() ||
        endpoint.fluid_medium != solver::FluidMedium::water_steam ||
        !solver::fluid_phase_is_supported(
            endpoint.fluid_phase_capability,
            solver::FluidPhaseCapability::liquid)) {
        throw std::invalid_argument(
            "centrifugal-pump endpoint is not water/steam liquid-capable");
    }
}

void validate_parameters(const CentrifugalPumpParameters& parameters) {
    validate_endpoint(parameters.inlet);
    validate_endpoint(parameters.outlet);
    if ((parameters.inlet.component_id == parameters.outlet.component_id &&
         parameters.inlet.port_id == parameters.outlet.port_id) ||
        parameters.shaft.component_id.empty() ||
        parameters.shaft.port_id.empty() ||
        !std::isfinite(parameters.hydraulic_efficiency) ||
        parameters.hydraulic_efficiency <= 0.0 ||
        parameters.hydraulic_efficiency > 1.0 ||
        !std::isfinite(parameters.minimum_liquid_mass_fraction) ||
        parameters.minimum_liquid_mass_fraction < 0.9 ||
        parameters.minimum_liquid_mass_fraction > 1.0 ||
        !std::isfinite(parameters.maximum_mass_flow_kg_s) ||
        parameters.maximum_mass_flow_kg_s <= 0.0 ||
        !std::isfinite(parameters.maximum_torque_nm) ||
        parameters.maximum_torque_nm <= 0.0 ||
        !std::isfinite(parameters.nominal_speed_rad_s) ||
        parameters.nominal_speed_rad_s <= 0.0 ||
        !std::isfinite(parameters.design_required_npsh_m) ||
        parameters.design_required_npsh_m < 0.0 ||
        !std::isfinite(parameters.npsh_reference_volume_flow_m3_s) ||
        !std::isfinite(parameters.npsh_reference_speed_rad_s) ||
        parameters.npsh_reference_volume_flow_m3_s < 0.0 || parameters.npsh_reference_speed_rad_s < 0.0 ||
        ((parameters.npsh_reference_volume_flow_m3_s > 0.0) != (parameters.npsh_reference_speed_rad_s > 0.0)) ||
        !std::isfinite(parameters.minimum_cavitation_head_factor) ||
        parameters.minimum_cavitation_head_factor <= 0.0 ||
        parameters.minimum_cavitation_head_factor >=
            cavitation_reference_factor ||
        parameters.torque_device_value !=
            parameters.mass_flow_device_value + 1U) {
        throw std::invalid_argument(
            "centrifugal-pump parameters are outside their domain");
    }
    if (parameters.characteristic.mode != PumpCharacteristicMode::design_point &&
        parameters.design_required_npsh_m > 0.0 && parameters.npsh_reference_speed_rad_s <= 0.0)
        throw std::invalid_argument("tabulated pump NPSHR needs explicit npsh_reference_volume_flow_m3_s and npsh_reference_speed_rpm");
    // Full table validation/slope preparation belongs to block construction.
    // Retain the cheap scalar check here for direct evaluator callers.
    static_cast<void>(evaluate_quadratic_hydraulic_characteristic(
        parameters.characteristic, parameters.characteristic.design_volume_flow_m3_s,
        parameters.characteristic.design_speed_rad_s));
}

std::array<std::size_t, 4> endpoint_rows(
    const TwoPhaseFluidEndpoint& endpoint,
    const solver::DofLayout& layout) {
    std::array<std::size_t, 4> rows{};
    for (std::size_t index = 0U; index < rows.size(); ++index) {
        rows[index] = endpoint.kind ==
                TwoPhaseFluidEndpointKind::network_node
            ? layout.node_row(
                  endpoint.node_index,
                  static_cast<solver::NodeEquation>(index))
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
        ? layout.node_dof(
              endpoint.node_index, solver::NodeVariable::liquid_enthalpy)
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

class CompiledCentrifugalPumpBlock final
    : public solver::CompiledEquationBlock {
public:
    CompiledCentrifugalPumpBlock(
        CentrifugalPumpParameters parameters,
        solver::EquationBlockDescriptor descriptor,
        const solver::EquationBlockLocation location,
        const solver::CscPattern& pattern)
        : parameters_(std::move(parameters)),
          descriptor_(std::move(descriptor)),
          location_(location),
          inlet_rows_(endpoint_rows(parameters_.inlet, pattern.layout())),
          outlet_rows_(endpoint_rows(parameters_.outlet, pattern.layout())),
          shaft_row_(pattern.layout().device_row(
              parameters_.shaft.torque_equation)),
          properties_(parameters_.inlet.phase_property_backend != nullptr
                  ? parameters_.inlet.phase_property_backend
                  : thermo::default_water_steam_phase_property_backend()) {
        if (parameters_.mass_flow_device_value !=
                location_.device_value_begin ||
            parameters_.torque_device_value !=
                location_.device_value_begin + 1U) {
            throw std::logic_error(
                "centrifugal-pump algebraic coordinates are misaligned");
        }
        columns_ = {
            endpoint_pressure_column(parameters_.inlet, pattern.layout()),
            endpoint_liquid_enthalpy_column(
                parameters_.inlet, pattern.layout()),
            endpoint_pressure_column(parameters_.outlet, pattern.layout()),
            pattern.layout().device_dof(parameters_.shaft.speed_device_value),
            location_.global_variable_begin,
            location_.global_variable_begin + 1U,
            endpoint_liquid_enthalpy_column(
                parameters_.outlet, pattern.layout()),
        };
        inlet_mass_slot_ = required_slot(
            pattern, inlet_rows_[1], columns_[mass_flow]);
        outlet_mass_slot_ = required_slot(
            pattern, outlet_rows_[1], columns_[mass_flow]);
        for (std::size_t index = 0U; index < columns_.size(); ++index) {
            inlet_energy_slots_[index] = required_slot(
                pattern, inlet_rows_[3], columns_[index]);
            outlet_energy_slots_[index] = required_slot(
                pattern, outlet_rows_[3], columns_[index]);
        }
        shaft_torque_slot_ = required_slot(
            pattern, shaft_row_, columns_[torque]);
        for (std::size_t index = 0U; index < columns_.size(); ++index) {
            head_slots_[index] = required_slot(
                pattern, location_.global_equation_begin, columns_[index]);
            power_slots_[index] = required_slot(
                pattern, location_.global_equation_begin + 1U,
                columns_[index]);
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
        if (initial.device_values.size() <= parameters_.torque_device_value ||
            !inputs.empty()) {
            throw std::invalid_argument(
                "centrifugal-pump initial shape is invalid");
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
            previous.device_values.size() <= parameters_.torque_device_value ||
            row_scales.size() <= location_.global_equation_begin + 1U ||
            column_scales.size() <= location_.global_variable_begin + 1U) {
            throw std::invalid_argument(
                "centrifugal-pump scale context is invalid");
        }
        const double pressure_scale = std::max(
            1.0,
            1000.0 * gravity_m_s2 *
                parameters_.characteristic.design_head_m *
                parameters_.characteristic.shutoff_head_ratio);
        row_scales[location_.global_equation_begin] = pressure_scale;
        row_scales[location_.global_equation_begin + 1U] =
            parameters_.maximum_torque_nm * parameters_.nominal_speed_rad_s;
        column_scales[location_.global_variable_begin] =
            parameters_.maximum_mass_flow_kg_s;
        column_scales[location_.global_variable_begin + 1U] =
            parameters_.maximum_torque_nm;
    }

    void accumulate_flow_local_loss(
        const core::ModelState&,
        const std::span<double>) const override {}

    void assemble(
        const solver::EquationBlockAssemblyContext& context,
        solver::SparseSystem& system) const override {
        if (!context.inputs.empty()) {
            throw std::invalid_argument(
                "centrifugal pump does not accept runtime scalar inputs");
        }
        const CentrifugalPumpEvaluation value = [&]() {
            if (validated_step_evaluation_.has_value()) {
                auto retained = std::move(*validated_step_evaluation_);
                validated_step_evaluation_.reset();
                return retained;
            }
            return evaluate_centrifugal_pump(
                parameters_, context.candidate);
        }();
        engineering_measurements_.latest = {
            value.volume_flow_m3_s, value.developed_head_m,
            value.hydraulic_efficiency, value.shaft_power_w};
        system.add_residual(inlet_rows_[1], value.mass_flow_kg_s);
        system.add_residual(outlet_rows_[1], -value.mass_flow_kg_s);
        system.add_jacobian(inlet_mass_slot_, 1.0);
        system.add_jacobian(outlet_mass_slot_, -1.0);

        system.add_residual(
            inlet_rows_[3], value.inlet_liquid_enthalpy_flow_w);
        system.add_residual(
            outlet_rows_[3], -value.outlet_liquid_enthalpy_flow_w);
        for (std::size_t index = 0U; index < columns_.size(); ++index) {
            system.add_jacobian(
                inlet_energy_slots_[index],
                value.d_inlet_liquid_enthalpy_flow[index]);
            system.add_jacobian(
                outlet_energy_slots_[index],
                -value.d_outlet_liquid_enthalpy_flow[index]);
        }

        // Positive pump torque is a resisting load on the connected shaft.
        system.add_residual(shaft_row_, value.transmitted_torque_nm);
        system.add_jacobian(shaft_torque_slot_, 1.0);
        system.add_residual(
            location_.global_equation_begin, value.head_residual_pa);
        system.add_residual(
            location_.global_equation_begin + 1U, value.power_residual_w);
        for (std::size_t index = 0U; index < columns_.size(); ++index) {
            system.add_jacobian(
                head_slots_[index], value.d_head_residual[index]);
            system.add_jacobian(
                power_slots_[index], value.d_power_residual[index]);
        }
    }

    [[nodiscard]] bool state_is_valid(
        const core::ModelState& candidate) const noexcept override {
        if (candidate.device_values.size() <= parameters_.torque_device_value ||
            candidate.device_values.size() <=
                parameters_.shaft.speed_device_value) {
            return false;
        }
        const double flow =
            candidate.device_values[parameters_.mass_flow_device_value];
        const double transmitted_torque =
            candidate.device_values[parameters_.torque_device_value];
        const double speed =
            candidate.device_values[parameters_.shaft.speed_device_value];
        if (!std::isfinite(flow) ||
            std::abs(flow) > parameters_.maximum_mass_flow_kg_s ||
            !std::isfinite(transmitted_torque) ||
            std::abs(transmitted_torque) > parameters_.maximum_torque_nm ||
            !std::isfinite(speed)) {
            return false;
        }
        try {
            const core::NodeState downstream = two_phase_fluid_endpoint_state(
                flow >= 0.0 ? parameters_.outlet : parameters_.inlet,
                candidate);
            const CentrifugalPumpEvaluation value =
                evaluate_centrifugal_pump(parameters_, candidate);
            // Reject nonfinite transport, but do not turn the unreplaced
            // fixed-efficiency/low-speed approximation into a new hard state
            // domain. Finite negative dissipation remains visible through
            // energy_conversion_valid and efficiency_loss_w; this does not
            // certify the closure as a full four-quadrant characteristic.
            if (!std::isfinite(value.fluid_energy_power_w) ||
                !std::isfinite(value.hydraulic_power_w) ||
                !std::isfinite(value.shaft_fluid_power_residual_w) ||
                !std::isfinite(value.efficiency_loss_w) ||
                value.inlet_liquid_mass_fraction <
                    parameters_.minimum_liquid_mass_fraction ||
                value.outlet_liquid_mass_fraction <
                    parameters_.minimum_liquid_mass_fraction) {
                return false;
            }
            static_cast<void>(properties_->evaluate({
                thermo::Phase::liquid, downstream.pressure_pa,
                flow >= 0.0 ? value.outlet_liquid_enthalpy_j_kg
                            : value.inlet_liquid_enthalpy_j_kg}));
            if (retain_validated_step_evaluation_) {
                validated_step_evaluation_ = value;
            }
            return true;
        } catch (...) {
            return false;
        }
    }

    [[nodiscard]] bool state_is_valid_for_step(
        const core::ModelState&,
        const core::ModelState& candidate,
        const double) const noexcept override {
        discard_step_validation_cache();
        retain_validated_step_evaluation_ = true;
        const bool valid = state_is_valid(candidate);
        retain_validated_step_evaluation_ = false;
        if (!valid) {
            validated_step_evaluation_.reset();
        }
        return valid;
    }

    void discard_step_validation_cache() const noexcept override {
        validated_step_evaluation_.reset();
        retain_validated_step_evaluation_ = false;
    }

    void commit_engineering_measurements() const noexcept override {
        engineering_measurements_.commit();
    }
    [[nodiscard]] std::span<const double>
    committed_engineering_measurements() const noexcept override {
        return engineering_measurements_.committed;
    }

private:
    mutable solver::CommittedEngineeringMeasurements<4> engineering_measurements_;
    static std::size_t required_slot(
        const solver::CscPattern& pattern,
        const std::size_t row,
        const std::size_t column) {
        const std::optional<std::size_t> slot = pattern.find_slot(row, column);
        if (!slot.has_value()) {
            throw std::logic_error(
                "centrifugal-pump sparse entry was not declared");
        }
        return *slot;
    }

    CentrifugalPumpParameters parameters_;
    solver::EquationBlockDescriptor descriptor_;
    solver::EquationBlockLocation location_;
    std::array<std::size_t, 4> inlet_rows_{};
    std::array<std::size_t, 4> outlet_rows_{};
    std::size_t shaft_row_{};
    std::array<std::size_t, centrifugal_pump_derivative_count> columns_{};
    std::size_t inlet_mass_slot_{};
    std::size_t outlet_mass_slot_{};
    std::array<std::size_t, centrifugal_pump_derivative_count>
        inlet_energy_slots_{};
    std::array<std::size_t, centrifugal_pump_derivative_count>
        outlet_energy_slots_{};
    std::size_t shaft_torque_slot_{};
    std::array<std::size_t, centrifugal_pump_derivative_count> head_slots_{};
    std::array<std::size_t, centrifugal_pump_derivative_count> power_slots_{};
    std::shared_ptr<const thermo::PhasePropertyBackend> properties_;
    mutable std::optional<CentrifugalPumpEvaluation>
        validated_step_evaluation_;
    mutable bool retain_validated_step_evaluation_{};
};

}  // namespace

CentrifugalPumpEvaluation evaluate_centrifugal_pump(
    const CentrifugalPumpParameters& parameters,
    const core::ModelState& candidate) {
    validate_parameters(parameters);
    if (candidate.device_values.size() <= parameters.torque_device_value ||
        candidate.device_values.size() <= parameters.shaft.speed_device_value) {
        throw std::invalid_argument("centrifugal-pump state shape is invalid");
    }
    const core::NodeState inlet =
        two_phase_fluid_endpoint_state(parameters.inlet, candidate);
    const core::NodeState outlet =
        two_phase_fluid_endpoint_state(parameters.outlet, candidate);
    const auto properties = parameters.inlet.phase_property_backend != nullptr
        ? parameters.inlet.phase_property_backend
        : thermo::default_water_steam_phase_property_backend();
    const double flow =
        candidate.device_values[parameters.mass_flow_device_value];
    const double transmitted_torque =
        candidate.device_values[parameters.torque_device_value];
    const double speed =
        candidate.device_values[parameters.shaft.speed_device_value];
    if (!std::isfinite(flow) ||
        std::abs(flow) > parameters.maximum_mass_flow_kg_s ||
        !std::isfinite(transmitted_torque) ||
        std::abs(transmitted_torque) > parameters.maximum_torque_nm ||
        !std::isfinite(speed)) {
        throw std::invalid_argument("centrifugal-pump state is invalid");
    }

    // Enthalpy advection uses the actual donor. Hydraulic properties need a
    // continuous donor at flow reversal: selecting a finite density/NPSH jump
    // by sign can leave the implicit pressure equation without a zero-flow root.
    // Blend only within 0.1% of the equation's nominal mass-flow scale. The
    // compact C1 transition is exactly upwind outside that small band and uses
    // one property evaluation, including the chain rule through the weight.
    const bool forward = flow >= 0.0;
    const core::NodeState& upstream = forward ? inlet : outlet;
    const std::size_t upstream_pressure_index =
        inlet_pressure;  // Virtual hydraulic-state coordinates until mapped below.
    const std::size_t upstream_enthalpy_index =
        inlet_enthalpy;
    const double flow_band = parameters.maximum_mass_flow_kg_s *
        hydraulic_flow_regularization_ratio;
    const double ratio = std::clamp(flow / flow_band, -1.0, 1.0);
    const double weight = 0.5 + 0.75 * ratio - 0.25 * ratio * ratio * ratio;
    const double d_weight_d_flow = std::abs(flow) < flow_band
        ? 0.75 * (1.0 - ratio * ratio) / flow_band : 0.0;
    const double hydraulic_pressure =
        weight * inlet.pressure_pa + (1.0 - weight) * outlet.pressure_pa;
    const double hydraulic_enthalpy = weight * inlet.liquid_enthalpy_j_kg +
        (1.0 - weight) * outlet.liquid_enthalpy_j_kg;
    std::array<double, centrifugal_pump_derivative_count> d_hydraulic_pressure{};
    std::array<double, centrifugal_pump_derivative_count> d_hydraulic_enthalpy{};
    d_hydraulic_pressure[inlet_pressure] = weight;
    d_hydraulic_pressure[outlet_pressure] = 1.0 - weight;
    d_hydraulic_pressure[mass_flow] =
        d_weight_d_flow * (inlet.pressure_pa - outlet.pressure_pa);
    d_hydraulic_enthalpy[inlet_enthalpy] = weight;
    d_hydraulic_enthalpy[outlet_enthalpy] = 1.0 - weight;
    d_hydraulic_enthalpy[mass_flow] = d_weight_d_flow *
        (inlet.liquid_enthalpy_j_kg - outlet.liquid_enthalpy_j_kg);
    const thermo::PhaseState upstream_liquid = properties->evaluate({
        thermo::Phase::liquid, hydraulic_pressure, hydraulic_enthalpy});
    const double density = upstream_liquid.density_kg_m3;
    const double inverse_density = 1.0 / density;
    const double volume_flow = flow * inverse_density;
    const auto characteristic = evaluate_pump_characteristic(
        parameters.characteristic, volume_flow, speed);
    const double d_volume_flow_d_pressure =
        -flow * inverse_density * inverse_density *
        upstream_liquid.d_density_d_pressure;
    const double d_volume_flow_d_enthalpy =
        -flow * inverse_density * inverse_density *
        upstream_liquid.d_density_d_enthalpy;
    const CavitationEvaluation cavitation = evaluate_cavitation(
        parameters, upstream_liquid, hydraulic_pressure, volume_flow,
        d_volume_flow_d_pressure, d_volume_flow_d_enthalpy, speed,
        upstream_pressure_index, upstream_enthalpy_index);
    const double head = characteristic.head_m * cavitation.head_factor;
    const double d_head_d_pressure =
        characteristic.d_head_d_volume_flow_s_m2 *
            d_volume_flow_d_pressure * cavitation.head_factor +
        characteristic.head_m * cavitation.d_head_factor[upstream_pressure_index];
    const double d_head_d_enthalpy =
        characteristic.d_head_d_volume_flow_s_m2 *
            d_volume_flow_d_enthalpy * cavitation.head_factor +
        characteristic.head_m * cavitation.d_head_factor[upstream_enthalpy_index];
    const double d_head_d_speed =
        characteristic.d_head_d_speed_m_s_rad * cavitation.head_factor +
        characteristic.head_m * cavitation.d_head_factor[shaft_speed];
    const double d_head_d_flow =
        characteristic.d_head_d_volume_flow_s_m2 * inverse_density *
            cavitation.head_factor +
        characteristic.head_m * cavitation.d_head_factor[mass_flow];
    const double modeled_pressure_rise =
        density * gravity_m_s2 * head;
    const double d_pressure_rise_d_pressure = gravity_m_s2 *
        (upstream_liquid.d_density_d_pressure * head +
         density * d_head_d_pressure);
    const double d_pressure_rise_d_enthalpy = gravity_m_s2 *
        (upstream_liquid.d_density_d_enthalpy * head +
         density * d_head_d_enthalpy);
    const double d_pressure_rise_d_speed =
        density * gravity_m_s2 * d_head_d_speed;
    const double d_pressure_rise_d_flow =
        density * gravity_m_s2 * d_head_d_flow;

    const double efficiency = characteristic.hydraulic_efficiency > 0.0
        ? characteristic.hydraulic_efficiency : parameters.hydraulic_efficiency;
    const double inverse_efficiency = 1.0 / efficiency;
    const double efficiency_sensitivity = -gravity_m_s2 * head * inverse_efficiency * inverse_efficiency;
    const double raw_specific_energy =
        gravity_m_s2 * head * inverse_efficiency;
    const double d_raw_specific_energy_d_pressure =
        gravity_m_s2 * inverse_efficiency * d_head_d_pressure + efficiency_sensitivity *
            characteristic.d_efficiency_d_volume_flow_s_m3 * d_volume_flow_d_pressure;
    const double d_raw_specific_energy_d_enthalpy =
        gravity_m_s2 * inverse_efficiency * d_head_d_enthalpy + efficiency_sensitivity *
            characteristic.d_efficiency_d_volume_flow_s_m3 * d_volume_flow_d_enthalpy;
    const double d_raw_specific_energy_d_speed = gravity_m_s2 *
        inverse_efficiency * d_head_d_speed + efficiency_sensitivity * characteristic.d_efficiency_d_speed_s_rad;
    const double d_raw_specific_energy_d_flow = gravity_m_s2 *
        inverse_efficiency *
        d_head_d_flow + efficiency_sensitivity * characteristic.d_efficiency_d_volume_flow_s_m3 * inverse_density;
    const double regularization_speed =
        parameters.nominal_speed_rad_s * power_speed_regularization_ratio;
    const double regularized_speed_squared =
        speed * speed + regularization_speed * regularization_speed;
    const double raw_fluid_energy_power = flow * raw_specific_energy;
    // Keep the existing head/torque closure, but apply its zero-speed
    // regularization to the transported work too. A stationary impeller then
    // changes pressure by passive resistance without inventing shaft work.
    const double target_torque =
        raw_fluid_energy_power * speed / regularized_speed_squared;
    const double d_target_torque_d_raw_power =
        speed / regularized_speed_squared;
    const double d_target_torque_d_speed_at_fixed_power =
        raw_fluid_energy_power *
        (regularization_speed * regularization_speed - speed * speed) /
        (regularized_speed_squared * regularized_speed_squared);
    const double work_factor = speed * speed / regularized_speed_squared;
    const double d_work_factor_d_speed = 2.0 * speed *
        regularization_speed * regularization_speed /
        (regularized_speed_squared * regularized_speed_squared);
    const double specific_energy = raw_specific_energy * work_factor;
    const double fluid_energy_power = flow * specific_energy;
    std::array<double, centrifugal_pump_derivative_count> d_specific_energy{};
    for (std::size_t column = 0U; column < centrifugal_pump_derivative_count; ++column) {
        d_specific_energy[column] = work_factor *
            (d_raw_specific_energy_d_pressure * d_hydraulic_pressure[column] +
             d_raw_specific_energy_d_enthalpy * d_hydraulic_enthalpy[column]);
    }
    d_specific_energy[shaft_speed] +=
        d_raw_specific_energy_d_speed * work_factor +
        raw_specific_energy * d_work_factor_d_speed;
    d_specific_energy[mass_flow] +=
        d_raw_specific_energy_d_flow * work_factor;
    const double inlet_transport_enthalpy = forward
        ? upstream.liquid_enthalpy_j_kg
        : upstream.liquid_enthalpy_j_kg - specific_energy;
    const double outlet_transport_enthalpy = forward
        ? upstream.liquid_enthalpy_j_kg + specific_energy
        : upstream.liquid_enthalpy_j_kg;
    const double hydraulic_power = flow * gravity_m_s2 * head;
    const double dissipation = fluid_energy_power - hydraulic_power;
    const double dissipation_tolerance = 1.0e-10 * std::max({
        1.0, std::abs(fluid_energy_power), std::abs(hydraulic_power)});

    CentrifugalPumpEvaluation result{
        .mass_flow_kg_s = flow,
        .volume_flow_m3_s = volume_flow,
        .transmitted_torque_nm = transmitted_torque,
        .shaft_speed_rad_s = speed,
        .operating_quadrant = pump_operating_quadrant(speed, flow),
        .uncavitated_head_m = characteristic.head_m,
        .developed_head_m = head,
        .modeled_pressure_rise_pa = modeled_pressure_rise,
        .hydraulic_efficiency = efficiency,
        .inlet_liquid_enthalpy_j_kg = inlet_transport_enthalpy,
        .outlet_liquid_enthalpy_j_kg = outlet_transport_enthalpy,
        .inlet_liquid_enthalpy_flow_w =
            flow * inlet_transport_enthalpy,
        .outlet_liquid_enthalpy_flow_w = flow * outlet_transport_enthalpy,
        .hydraulic_power_w = hydraulic_power,
        .fluid_energy_power_w = fluid_energy_power,
        .shaft_power_w = transmitted_torque * speed,
        .shaft_fluid_power_residual_w =
            transmitted_torque * speed - fluid_energy_power,
        .efficiency_loss_w = dissipation,
        .energy_conversion_valid = std::isfinite(dissipation) &&
            std::isfinite(fluid_energy_power) &&
            std::isfinite(hydraulic_power) &&
            dissipation >= -dissipation_tolerance,
        .head_residual_pa =
            outlet.pressure_pa - inlet.pressure_pa - modeled_pressure_rise,
        .power_residual_w =
            parameters.nominal_speed_rad_s *
            (transmitted_torque - target_torque),
        .inlet_liquid_mass_fraction =
            liquid_mass_fraction(inlet, *properties),
        .outlet_liquid_mass_fraction =
            liquid_mass_fraction(outlet, *properties),
        .inlet_vapor_pressure_pa = cavitation.inlet_vapor_pressure_pa,
        .available_npsh_m = cavitation.available_npsh_m,
        .required_npsh_m = cavitation.required_npsh_m,
        .cavitation_head_factor = cavitation.head_factor,
        .cavitation_active = cavitation.head_factor < 0.999,
    };
    result.d_head_residual[inlet_pressure] = -1.0;
    result.d_head_residual[outlet_pressure] = 1.0;
    for (std::size_t column = 0U; column < centrifugal_pump_derivative_count; ++column) {
        result.d_head_residual[column] -=
            d_pressure_rise_d_pressure * d_hydraulic_pressure[column] +
            d_pressure_rise_d_enthalpy * d_hydraulic_enthalpy[column];
    }
    result.d_head_residual[shaft_speed] -= d_pressure_rise_d_speed;
    result.d_head_residual[mass_flow] -= d_pressure_rise_d_flow;

    const std::size_t donor_enthalpy_index = forward ? inlet_enthalpy : outlet_enthalpy;
    result.d_inlet_liquid_enthalpy_flow[donor_enthalpy_index] = flow;
    result.d_inlet_liquid_enthalpy_flow[mass_flow] =
        upstream.liquid_enthalpy_j_kg;
    result.d_outlet_liquid_enthalpy_flow[donor_enthalpy_index] = flow;
    result.d_outlet_liquid_enthalpy_flow[mass_flow] =
        upstream.liquid_enthalpy_j_kg;
    for (std::size_t column = 0U;
         column < centrifugal_pump_derivative_count; ++column) {
        const double d_power = flow * d_specific_energy[column] +
            (column == mass_flow ? specific_energy : 0.0);
        if (forward) {
            result.d_outlet_liquid_enthalpy_flow[column] += d_power;
        } else {
            result.d_inlet_liquid_enthalpy_flow[column] -= d_power;
        }
    }

    const double power_scale = parameters.nominal_speed_rad_s;
    for (std::size_t column = 0U; column < centrifugal_pump_derivative_count; ++column) {
        result.d_power_residual[column] = -power_scale *
            d_target_torque_d_raw_power * flow *
            (d_raw_specific_energy_d_pressure * d_hydraulic_pressure[column] +
             d_raw_specific_energy_d_enthalpy * d_hydraulic_enthalpy[column]);
    }
    result.d_power_residual[shaft_speed] -= power_scale *
        (d_target_torque_d_speed_at_fixed_power +
         d_target_torque_d_raw_power *
             flow * d_raw_specific_energy_d_speed);
    result.d_power_residual[mass_flow] -= power_scale *
        d_target_torque_d_raw_power *
        (raw_specific_energy + flow * d_raw_specific_energy_d_flow);
    result.d_power_residual[torque] = power_scale;
    return result;
}

CentrifugalPumpEquationBlockDefinition::
    CentrifugalPumpEquationBlockDefinition(CentrifugalPumpParameters parameters)
    : parameters_(std::move(parameters)),
      descriptor_{
          .type_id = "centrifugal_pump_v1",
          .variables = {
              {.id = "mass_flow_kg_s",
               .kind = solver::EquationVariableKind::algebraic,
               .nominal_scale = parameters_.maximum_mass_flow_kg_s,
               .minimum = -parameters_.maximum_mass_flow_kg_s,
               .maximum = parameters_.maximum_mass_flow_kg_s,
               .snapshot_required = true,
               .unit = "kg/s"},
              {.id = "transmitted_torque_nm",
               .kind = solver::EquationVariableKind::algebraic,
               .nominal_scale = parameters_.maximum_torque_nm,
               .minimum = -parameters_.maximum_torque_nm,
               .maximum = parameters_.maximum_torque_nm,
               .snapshot_required = true,
               .unit = "N*m"},
          },
          .equation_count = 2U,
      } {
    prepare_pump_characteristic(parameters_.characteristic);
    validate_parameters(parameters_);
    descriptor_.engineering_measurements = {
        {"volume_flow_m3_s", "m3/s"}, {"developed_head_m", "m"},
        {"hydraulic_efficiency", "1"}, {"shaft_power_w", "W"}};
}

const solver::EquationBlockDescriptor&
CentrifugalPumpEquationBlockDefinition::descriptor() const noexcept {
    return descriptor_;
}

void CentrifugalPumpEquationBlockDefinition::append_sparsity(
    const solver::EquationBlockLocation location,
    const solver::DofLayout& layout,
    std::vector<solver::SparseEntry>& entries) const {
    const auto inlet_rows = endpoint_rows(parameters_.inlet, layout);
    const auto outlet_rows = endpoint_rows(parameters_.outlet, layout);
    const std::array<std::size_t, centrifugal_pump_derivative_count> columns{
        endpoint_pressure_column(parameters_.inlet, layout),
        endpoint_liquid_enthalpy_column(parameters_.inlet, layout),
        endpoint_pressure_column(parameters_.outlet, layout),
        layout.device_dof(parameters_.shaft.speed_device_value),
        location.global_variable_begin,
        location.global_variable_begin + 1U,
        endpoint_liquid_enthalpy_column(parameters_.outlet, layout),
    };
    entries.push_back({inlet_rows[1], columns[mass_flow]});
    entries.push_back({outlet_rows[1], columns[mass_flow]});
    for (const std::size_t column : columns) {
        entries.push_back({inlet_rows[3], column});
        entries.push_back({outlet_rows[3], column});
    }

    // A liquid-capable two-phase control volume replaces its disappearing-
    // phase equations by row combinations in pure-liquid/pure-vapor modes.
    // Declare the liquid transport columns on the companion vapor rows as
    // well so those combinations keep the precompiled CSC pattern valid.
    entries.push_back({inlet_rows[0], columns[mass_flow]});
    entries.push_back({outlet_rows[0], columns[mass_flow]});
    for (const std::size_t column : columns) {
        entries.push_back({inlet_rows[2], column});
        entries.push_back({outlet_rows[2], column});
    }
    entries.push_back({
        layout.device_row(parameters_.shaft.torque_equation), columns[torque]});
    for (const std::size_t column : columns) {
        entries.push_back({location.global_equation_begin, column});
        entries.push_back({location.global_equation_begin + 1U, column});
    }
}

std::unique_ptr<solver::CompiledEquationBlock>
CentrifugalPumpEquationBlockDefinition::compile(
    const solver::EquationBlockLocation location,
    const solver::CscPattern& pattern) const {
    return std::make_unique<CompiledCentrifugalPumpBlock>(
        parameters_, descriptor_, location, pattern);
}

std::shared_ptr<const solver::EquationBlockDefinition>
make_centrifugal_pump_equation_block(CentrifugalPumpParameters parameters) {
    return std::make_shared<CentrifugalPumpEquationBlockDefinition>(
        std::move(parameters));
}

}  // namespace pts::devices
