#include "pts/devices/compressible_gas_compressor.hpp"

#include <algorithm>
#include <array>
#include <cmath>
#include <limits>
#include <optional>
#include <stdexcept>
#include <utility>

namespace pts::devices {
namespace {

constexpr std::size_t inlet_pressure = 0U;
constexpr std::size_t inlet_enthalpy = 1U;
constexpr std::size_t outlet_pressure = 2U;
constexpr std::size_t shaft_speed = 3U;
constexpr std::size_t mass_flow = 4U;
constexpr std::size_t torque = 5U;
constexpr double power_speed_regularization_ratio = 1.0e-3;

const thermo::PropertyBackend& property_backend(
    const SinglePhaseCompressibleFluidEndpoint& endpoint) {
    if (endpoint.property_backend == nullptr) {
        throw std::invalid_argument(
            "compressible-gas-compressor property backend is missing");
    }
    const auto& capabilities = endpoint.property_backend->capabilities();
    if (!thermo::supports_property_input_pair(
            capabilities,
            thermo::PropertyInputPair::pressure_specific_enthalpy) ||
        !thermo::supports_property_input_pair(
            capabilities,
            thermo::PropertyInputPair::pressure_specific_entropy) ||
        !thermo::supports_property_quantity(
            capabilities, thermo::PropertyQuantity::specific_entropy)) {
        throw std::invalid_argument(
            "compressible-gas-compressor requires pressure-enthalpy and "
            "pressure-entropy properties");
    }
    return *endpoint.property_backend;
}

void validate_endpoint(
    const SinglePhaseCompressibleFluidEndpoint& endpoint) {
    if (endpoint.component_id.empty() || endpoint.port_id.empty() ||
        endpoint.fluid_system_id.empty() ||
        (endpoint.fluid_medium !=
             solver::FluidMedium::helium_xenon_mixture &&
         endpoint.fluid_medium != solver::FluidMedium::carbon_dioxide) ||
        (endpoint.fluid_medium ==
                 solver::FluidMedium::helium_xenon_mixture
             ? !solver::fluid_phase_is_supported(
                   endpoint.fluid_phase_capability,
                   solver::FluidPhaseCapability::gas)
             : endpoint.fluid_phase_capability ==
                   solver::FluidPhaseCapability::none) ||
        endpoint.device_value_indices[0] == endpoint.device_value_indices[1] ||
        endpoint.device_equation_indices[0] ==
            endpoint.device_equation_indices[1]) {
        throw std::invalid_argument(
            "compressible-gas-compressor endpoint contract is invalid");
    }
    static_cast<void>(property_backend(endpoint));
}

void validate_parameters(
    const CompressibleGasCompressorParameters& parameters) {
    validate_endpoint(parameters.inlet);
    validate_endpoint(parameters.outlet);
    if (parameters.inlet.component_id == parameters.outlet.component_id ||
        parameters.inlet.fluid_system_id !=
            parameters.outlet.fluid_system_id ||
        !parameters.inlet.property_backend->is_compatible_with(
            *parameters.outlet.property_backend) ||
        !parameters.outlet.property_backend->is_compatible_with(
            *parameters.inlet.property_backend) ||
        parameters.shaft.component_id.empty() ||
        parameters.shaft.port_id.empty() ||
        !std::isfinite(parameters.mechanical_efficiency) ||
        parameters.mechanical_efficiency <= 0.0 ||
        parameters.mechanical_efficiency > 1.0 ||
        !std::isfinite(parameters.maximum_mass_flow_kg_s) ||
        parameters.maximum_mass_flow_kg_s <= 0.0 ||
        !std::isfinite(parameters.maximum_torque_nm) ||
        parameters.maximum_torque_nm <= 0.0 ||
        parameters.torque_device_value !=
            parameters.mass_flow_device_value + 1U) {
        throw std::invalid_argument(
            "compressible-gas-compressor parameters are outside their "
            "effective domain");
    }
    static_cast<void>(evaluate_normalized_corrected_operating_point(
        parameters.reference_state,
        parameters.reference_state.inlet_pressure_pa,
        parameters.reference_state.inlet_temperature_k,
        parameters.reference_state.mass_flow_kg_s,
        parameters.reference_state.speed_rad_s));
    for (const double ratio : parameters.performance_map.pressure_ratios()) {
        if (ratio <= 1.0) {
            throw std::invalid_argument(
                "compressor performance-map pressure ratios must exceed one");
        }
    }
}

std::array<std::size_t, 2> endpoint_columns(
    const SinglePhaseCompressibleFluidEndpoint& endpoint,
    const solver::DofLayout& layout) {
    return {
        layout.device_dof(endpoint.device_value_indices[0]),
        layout.device_dof(endpoint.device_value_indices[1]),
    };
}

std::array<std::size_t, 2> endpoint_rows(
    const SinglePhaseCompressibleFluidEndpoint& endpoint,
    const solver::DofLayout& layout) {
    return {
        layout.device_row(endpoint.device_equation_indices[0]),
        layout.device_row(endpoint.device_equation_indices[1]),
    };
}

class CompiledCompressibleGasCompressorBlock final
    : public solver::CompiledEquationBlock {
public:
    CompiledCompressibleGasCompressorBlock(
        CompressibleGasCompressorParameters parameters,
        solver::EquationBlockDescriptor descriptor,
        const solver::EquationBlockLocation location,
        const solver::CscPattern& pattern)
        : parameters_(std::move(parameters)),
          descriptor_(std::move(descriptor)),
          location_(location),
          inlet_rows_(endpoint_rows(parameters_.inlet, pattern.layout())),
          outlet_rows_(endpoint_rows(parameters_.outlet, pattern.layout())),
          shaft_row_(pattern.layout().device_row(
              parameters_.shaft.torque_equation)) {
        if (parameters_.mass_flow_device_value !=
                location_.device_value_begin ||
            parameters_.torque_device_value !=
                location_.device_value_begin + 1U) {
            throw std::logic_error(
                "compressible-gas-compressor algebraic coordinates are "
                "misaligned");
        }
        const auto inlet_columns =
            endpoint_columns(parameters_.inlet, pattern.layout());
        const auto outlet_columns =
            endpoint_columns(parameters_.outlet, pattern.layout());
        columns_ = {
            inlet_columns[0],
            inlet_columns[1],
            outlet_columns[0],
            pattern.layout().device_dof(parameters_.shaft.speed_device_value),
            location_.global_variable_begin,
            location_.global_variable_begin + 1U,
        };
        for (std::size_t variable = 0U; variable < columns_.size(); ++variable) {
            inlet_mass_slots_[variable] = required_slot(
                pattern, inlet_rows_[0], columns_[variable]);
            outlet_mass_slots_[variable] = required_slot(
                pattern, outlet_rows_[0], columns_[variable]);
            inlet_energy_slots_[variable] = required_slot(
                pattern, inlet_rows_[1], columns_[variable]);
            outlet_energy_slots_[variable] = required_slot(
                pattern, outlet_rows_[1], columns_[variable]);
            pressure_slots_[variable] = required_slot(
                pattern, location_.global_equation_begin, columns_[variable]);
            power_slots_[variable] = required_slot(
                pattern, location_.global_equation_begin + 1U,
                columns_[variable]);
        }
        shaft_torque_slot_ = required_slot(
            pattern, shaft_row_, columns_[torque]);
    }

    [[nodiscard]] const solver::EquationBlockDescriptor& descriptor()
        const noexcept override {
        return descriptor_;
    }

    [[nodiscard]] solver::EquationBlockLocation location() const noexcept
        override {
        return location_;
    }

    void initialize_inputs(
        const core::ModelState& initial,
        const std::span<double> inputs) const override {
        if (initial.device_values.size() <= parameters_.torque_device_value ||
            !inputs.empty()) {
            throw std::invalid_argument(
                "compressible-gas-compressor initial shape is invalid");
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
                "compressible-gas-compressor scale context is invalid");
        }
        const double maximum_ratio = *std::max_element(
            parameters_.performance_map.pressure_ratios().begin(),
            parameters_.performance_map.pressure_ratios().end());
        row_scales[location_.global_equation_begin] = std::max(
            1.0,
            parameters_.reference_state.inlet_pressure_pa * maximum_ratio);
        row_scales[location_.global_equation_begin + 1U] =
            parameters_.maximum_torque_nm *
            parameters_.reference_state.speed_rad_s;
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
                "compressible-gas-compressor received unexpected inputs");
        }
        const CompressibleGasCompressorEvaluation value = [&]() {
            if (validated_step_evaluation_.has_value()) {
                auto retained = std::move(*validated_step_evaluation_);
                validated_step_evaluation_.reset();
                return retained;
            }
            return evaluate_compressible_gas_compressor(
                parameters_, context.candidate);
        }();
        engineering_measurements_.latest = {value.isentropic_efficiency};
        system.add_residual(inlet_rows_[0], value.mass_flow_kg_s);
        system.add_residual(outlet_rows_[0], -value.mass_flow_kg_s);
        system.add_residual(inlet_rows_[1], value.inlet_enthalpy_flow_w);
        system.add_residual(outlet_rows_[1], -value.outlet_enthalpy_flow_w);
        for (std::size_t variable = 0U; variable < columns_.size(); ++variable) {
            const double d_mass = variable == mass_flow ? 1.0 : 0.0;
            system.add_jacobian(inlet_mass_slots_[variable], d_mass);
            system.add_jacobian(outlet_mass_slots_[variable], -d_mass);
            system.add_jacobian(
                inlet_energy_slots_[variable],
                value.d_inlet_enthalpy_flow[variable]);
            system.add_jacobian(
                outlet_energy_slots_[variable],
                -value.d_outlet_enthalpy_flow[variable]);
            system.add_jacobian(
                pressure_slots_[variable],
                value.d_pressure_ratio_residual[variable]);
            system.add_jacobian(
                power_slots_[variable],
                value.d_shaft_power_residual[variable]);
        }
        // A compressor consumes shaft work, so its positive transmitted torque
        // is a resisting contribution to the connected shaft equation.
        system.add_residual(shaft_row_, value.transmitted_torque_nm);
        system.add_jacobian(shaft_torque_slot_, 1.0);
        system.add_residual(
            location_.global_equation_begin,
            value.pressure_ratio_residual_pa);
        system.add_residual(
            location_.global_equation_begin + 1U,
            value.shaft_power_residual_w);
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
        const double torque_value =
            candidate.device_values[parameters_.torque_device_value];
        const double speed =
            candidate.device_values[parameters_.shaft.speed_device_value];
        if (!std::isfinite(flow) || flow <= 0.0 ||
            flow > parameters_.maximum_mass_flow_kg_s ||
            !std::isfinite(torque_value) ||
            std::abs(torque_value) > parameters_.maximum_torque_nm ||
            !std::isfinite(speed) || speed <= 0.0) {
            return false;
        }
        try {
            const auto value = evaluate_compressible_gas_compressor(
                parameters_, candidate);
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
    mutable solver::CommittedEngineeringMeasurements<1> engineering_measurements_;
    static std::size_t required_slot(
        const solver::CscPattern& pattern,
        const std::size_t row,
        const std::size_t column) {
        const std::optional<std::size_t> slot = pattern.find_slot(row, column);
        if (!slot.has_value()) {
            throw std::logic_error(
                "compressible-gas-compressor sparse entry was not declared");
        }
        return *slot;
    }

    CompressibleGasCompressorParameters parameters_;
    solver::EquationBlockDescriptor descriptor_;
    solver::EquationBlockLocation location_;
    std::array<std::size_t, 2> inlet_rows_{};
    std::array<std::size_t, 2> outlet_rows_{};
    std::size_t shaft_row_{};
    std::array<std::size_t, compressible_gas_compressor_derivative_count>
        columns_{};
    std::array<std::size_t, compressible_gas_compressor_derivative_count>
        inlet_mass_slots_{};
    std::array<std::size_t, compressible_gas_compressor_derivative_count>
        outlet_mass_slots_{};
    std::array<std::size_t, compressible_gas_compressor_derivative_count>
        inlet_energy_slots_{};
    std::array<std::size_t, compressible_gas_compressor_derivative_count>
        outlet_energy_slots_{};
    std::array<std::size_t, compressible_gas_compressor_derivative_count>
        pressure_slots_{};
    std::array<std::size_t, compressible_gas_compressor_derivative_count>
        power_slots_{};
    std::size_t shaft_torque_slot_{};
    mutable std::optional<CompressibleGasCompressorEvaluation>
        validated_step_evaluation_;
    mutable bool retain_validated_step_evaluation_{};
};

}  // namespace

CompressibleGasCompressorEvaluation evaluate_compressible_gas_compressor(
    const CompressibleGasCompressorParameters& parameters,
    const core::ModelState& candidate) {
    validate_parameters(parameters);
    if (candidate.device_values.size() <= parameters.torque_device_value ||
        candidate.device_values.size() <= parameters.shaft.speed_device_value) {
        throw std::invalid_argument(
            "compressible-gas-compressor state shape is invalid");
    }
    const auto inlet = single_phase_compressible_endpoint_state(
        parameters.inlet, candidate);
    const auto outlet = single_phase_compressible_endpoint_state(
        parameters.outlet, candidate);
    const auto& backend = property_backend(parameters.inlet);
    constexpr thermo::PropertyQuantityMask inlet_quantities =
        thermo::property_quantity_bit(thermo::PropertyQuantity::pressure) |
        thermo::property_quantity_bit(thermo::PropertyQuantity::temperature) |
        thermo::property_quantity_bit(
            thermo::PropertyQuantity::specific_enthalpy) |
        thermo::property_quantity_bit(
            thermo::PropertyQuantity::specific_entropy);
    const auto inlet_properties =
        backend.evaluate_requested_with_derivatives(
            thermo::PressureEnthalpyPoint{
                inlet.pressure_pa, inlet.specific_enthalpy_j_kg},
            {.quantities = inlet_quantities});
    const auto& inlet_state = inlet_properties.result.state;
    const double flow =
        candidate.device_values[parameters.mass_flow_device_value];
    const double speed =
        candidate.device_values[parameters.shaft.speed_device_value];
    const double transmitted_torque =
        candidate.device_values[parameters.torque_device_value];
    if (!std::isfinite(flow) || flow <= 0.0 ||
        flow > parameters.maximum_mass_flow_kg_s ||
        !std::isfinite(speed) || speed <= 0.0 ||
        !std::isfinite(transmitted_torque) ||
        std::abs(transmitted_torque) > parameters.maximum_torque_nm) {
        throw std::invalid_argument(
            "compressible-gas-compressor state is outside the positive-flow "
            "effective domain");
    }

    const auto corrected = evaluate_normalized_corrected_operating_point(
        parameters.reference_state,
        inlet.pressure_pa,
        inlet_state.temperature_k,
        flow,
        speed);
    const auto map = parameters.performance_map.evaluate(
        corrected.corrected_speed_ratio,
        corrected.corrected_mass_flow_ratio);
    const double modeled_outlet_pressure =
        inlet.pressure_pa * map.pressure_ratio;
    const auto isentropic_outlet_derivatives =
        backend.evaluate_isentropic_enthalpy_with_derivatives(
        thermo::PressureEntropyPoint{
            modeled_outlet_pressure,
            inlet_state.specific_entropy_j_kg_k});
    const double isentropic_work =
        isentropic_outlet_derivatives.specific_enthalpy_j_kg -
        inlet.specific_enthalpy_j_kg;
    const double actual_work =
        isentropic_work / map.isentropic_efficiency;
    const double modeled_outlet_enthalpy =
        inlet.specific_enthalpy_j_kg + actual_work;
    // The modeled outlet state is used only as a thermodynamic-domain check;
    // the connected outlet control volume evaluates its own complete storage
    // state. Avoid reading density, transport data and unrelated quantities.
    static_cast<void>(backend.evaluate_temperature_with_derivatives(
        thermo::PressureEnthalpyPoint{
            modeled_outlet_pressure, modeled_outlet_enthalpy}));

    std::array<double, compressible_gas_compressor_derivative_count>
        d_corrected_speed{};
    std::array<double, compressible_gas_compressor_derivative_count>
        d_corrected_flow{};
    d_corrected_speed[inlet_pressure] =
        corrected.d_corrected_speed_ratio[0] +
        corrected.d_corrected_speed_ratio[1] *
            inlet_properties.derivative_wrt_pressure_at_enthalpy
                .temperature_k;
    d_corrected_speed[inlet_enthalpy] =
        corrected.d_corrected_speed_ratio[1] *
            inlet_properties.derivative_wrt_enthalpy_at_pressure
                .temperature_k;
    d_corrected_speed[mass_flow] =
        corrected.d_corrected_speed_ratio[2];
    d_corrected_speed[shaft_speed] =
        corrected.d_corrected_speed_ratio[3];
    d_corrected_flow[inlet_pressure] =
        corrected.d_corrected_mass_flow_ratio[0] +
        corrected.d_corrected_mass_flow_ratio[1] *
            inlet_properties.derivative_wrt_pressure_at_enthalpy
                .temperature_k;
    d_corrected_flow[inlet_enthalpy] =
        corrected.d_corrected_mass_flow_ratio[1] *
            inlet_properties.derivative_wrt_enthalpy_at_pressure
                .temperature_k;
    d_corrected_flow[mass_flow] =
        corrected.d_corrected_mass_flow_ratio[2];
    d_corrected_flow[shaft_speed] =
        corrected.d_corrected_mass_flow_ratio[3];

    std::array<double, compressible_gas_compressor_derivative_count>
        d_pressure_ratio{};
    std::array<double, compressible_gas_compressor_derivative_count>
        d_efficiency{};
    std::array<double, compressible_gas_compressor_derivative_count>
        d_isentropic_work{};
    std::array<double, compressible_gas_compressor_derivative_count>
        d_actual_work{};
    std::array<double, compressible_gas_compressor_derivative_count>
        d_modeled_outlet_pressure{};
    std::array<double, compressible_gas_compressor_derivative_count>
        d_inlet_entropy{};
    d_inlet_entropy[inlet_pressure] =
        inlet_properties.derivative_wrt_pressure_at_enthalpy
            .specific_entropy_j_kg_k;
    d_inlet_entropy[inlet_enthalpy] =
        inlet_properties.derivative_wrt_enthalpy_at_pressure
            .specific_entropy_j_kg_k;
    for (std::size_t variable = 0U;
         variable < compressible_gas_compressor_derivative_count;
         ++variable) {
        d_pressure_ratio[variable] =
            map.d_pressure_ratio_d_corrected_speed_ratio *
                d_corrected_speed[variable] +
            map.d_pressure_ratio_d_corrected_mass_flow_ratio *
                d_corrected_flow[variable];
        d_efficiency[variable] =
            map.d_efficiency_d_corrected_speed_ratio *
                d_corrected_speed[variable] +
            map.d_efficiency_d_corrected_mass_flow_ratio *
                d_corrected_flow[variable];
        d_modeled_outlet_pressure[variable] =
            inlet.pressure_pa * d_pressure_ratio[variable];
        if (variable == inlet_pressure) {
            d_modeled_outlet_pressure[variable] += map.pressure_ratio;
        }
        const double d_isentropic_outlet_enthalpy =
            isentropic_outlet_derivatives
                    .d_enthalpy_d_entropy_at_pressure *
                d_inlet_entropy[variable] +
            isentropic_outlet_derivatives
                    .d_enthalpy_d_pressure_at_entropy *
                d_modeled_outlet_pressure[variable];
        d_isentropic_work[variable] =
            d_isentropic_outlet_enthalpy -
            (variable == inlet_enthalpy ? 1.0 : 0.0);
        d_actual_work[variable] =
            d_isentropic_work[variable] / map.isentropic_efficiency -
            isentropic_work * d_efficiency[variable] /
                (map.isentropic_efficiency * map.isentropic_efficiency);
    }

    const double fluid_power = flow * actual_work;
    const double required_shaft_power =
        fluid_power / parameters.mechanical_efficiency;
    const double regularization_speed =
        parameters.reference_state.speed_rad_s *
        power_speed_regularization_ratio;
    const double speed_denominator =
        speed * speed + regularization_speed * regularization_speed;
    const double speed_factor = speed / speed_denominator;
    const double target_torque = required_shaft_power * speed_factor;
    const double d_speed_factor_d_speed =
        (regularization_speed * regularization_speed - speed * speed) /
        (speed_denominator * speed_denominator);

    CompressibleGasCompressorEvaluation result{
        .mass_flow_kg_s = flow,
        .transmitted_torque_nm = transmitted_torque,
        .shaft_speed_rad_s = speed,
        .inlet_pressure_pa = inlet.pressure_pa,
        .inlet_temperature_k = inlet_state.temperature_k,
        .inlet_specific_enthalpy_j_kg = inlet.specific_enthalpy_j_kg,
        .outlet_pressure_pa = outlet.pressure_pa,
        .modeled_pressure_ratio = map.pressure_ratio,
        .modeled_outlet_pressure_pa = modeled_outlet_pressure,
        .corrected_speed_ratio = corrected.corrected_speed_ratio,
        .corrected_mass_flow_ratio = corrected.corrected_mass_flow_ratio,
        .isentropic_efficiency = map.isentropic_efficiency,
        .isentropic_specific_work_j_kg = isentropic_work,
        .actual_specific_work_j_kg = actual_work,
        .modeled_outlet_specific_enthalpy_j_kg = modeled_outlet_enthalpy,
        .inlet_enthalpy_flow_w = flow * inlet.specific_enthalpy_j_kg,
        .outlet_enthalpy_flow_w = flow * modeled_outlet_enthalpy,
        .fluid_power_w = fluid_power,
        .required_shaft_power_w = required_shaft_power,
        .shaft_power_w = transmitted_torque * speed,
        .mechanical_loss_w = required_shaft_power - fluid_power,
        .pressure_ratio_residual_pa =
            outlet.pressure_pa - modeled_outlet_pressure,
        .shaft_power_residual_w = parameters.reference_state.speed_rad_s *
            (transmitted_torque - target_torque),
    };
    result.d_pressure_ratio_residual[inlet_pressure] =
        -map.pressure_ratio - inlet.pressure_pa *
            d_pressure_ratio[inlet_pressure];
    result.d_pressure_ratio_residual[inlet_enthalpy] =
        -inlet.pressure_pa * d_pressure_ratio[inlet_enthalpy];
    result.d_pressure_ratio_residual[outlet_pressure] = 1.0;
    result.d_pressure_ratio_residual[shaft_speed] =
        -inlet.pressure_pa * d_pressure_ratio[shaft_speed];
    result.d_pressure_ratio_residual[mass_flow] =
        -inlet.pressure_pa * d_pressure_ratio[mass_flow];

    result.d_inlet_enthalpy_flow[inlet_enthalpy] = flow;
    result.d_inlet_enthalpy_flow[mass_flow] =
        inlet.specific_enthalpy_j_kg;
    for (std::size_t variable = 0U;
         variable < compressible_gas_compressor_derivative_count;
         ++variable) {
        const double d_outlet_enthalpy =
            (variable == inlet_enthalpy ? 1.0 : 0.0) +
            d_actual_work[variable];
        result.d_outlet_enthalpy_flow[variable] =
            flow * d_outlet_enthalpy;
    }
    result.d_outlet_enthalpy_flow[mass_flow] += modeled_outlet_enthalpy;

    const double power_scale = parameters.reference_state.speed_rad_s;
    for (std::size_t variable = 0U;
         variable < compressible_gas_compressor_derivative_count;
         ++variable) {
        const double d_fluid_power =
            flow * d_actual_work[variable] +
            (variable == mass_flow ? actual_work : 0.0);
        const double d_required_power =
            d_fluid_power / parameters.mechanical_efficiency;
        const double d_target_torque =
            speed_factor * d_required_power +
            (variable == shaft_speed
                 ? required_shaft_power * d_speed_factor_d_speed
                 : 0.0);
        result.d_shaft_power_residual[variable] =
            -power_scale * d_target_torque;
    }
    result.d_shaft_power_residual[torque] = power_scale;
    return result;
}

CompressibleGasCompressorEquationBlockDefinition::
    CompressibleGasCompressorEquationBlockDefinition(
        CompressibleGasCompressorParameters parameters)
    : parameters_(std::move(parameters)),
      descriptor_{
          .type_id = "compressible_gas_compressor_v1",
          .variables = {
              {.id = "mass_flow_kg_s",
               .kind = solver::EquationVariableKind::algebraic,
               .nominal_scale = parameters_.maximum_mass_flow_kg_s,
               .minimum = 0.0,
               .maximum = parameters_.maximum_mass_flow_kg_s,
               .snapshot_required = true,
               .unit = "kg/s"},
              {.id = "transmitted_torque_nm",
               .kind = solver::EquationVariableKind::algebraic,
               .nominal_scale = parameters_.maximum_torque_nm,
               .minimum = 0.0,
               .maximum = parameters_.maximum_torque_nm,
               .snapshot_required = true,
               .unit = "N*m"},
           },
           .equation_count = 2U,
          .equation_ids = {
              "pressure_ratio_characteristic",
              "shaft_power_balance",
           },
       } {
    validate_parameters(parameters_);
    const std::span<const double> pressure_ratios =
        parameters_.performance_map.pressure_ratios();
    descriptor_.control_measurements = {{
        .id = "compressor_pressure_ratio",
        .minimum = *std::ranges::min_element(pressure_ratios),
        .maximum = *std::ranges::max_element(pressure_ratios),
        .unit = "1",
    }};
    descriptor_.engineering_measurements = {{"isentropic_efficiency", "1"}};
    descriptor_.control_measurements.push_back({.id="shaft_power_w",.minimum=0.0,
        .maximum=std::numeric_limits<double>::max(),.unit="W"});
}

const solver::EquationBlockDescriptor&
CompressibleGasCompressorEquationBlockDefinition::descriptor()
    const noexcept {
    return descriptor_;
}

double CompressibleGasCompressorEquationBlockDefinition::control_measurement(
    const std::size_t measurement_index,
    const core::ModelState& committed) const {
    if(measurement_index==1U) {
        // The same committed torque*speed as engineering output. No property
        // update, map evaluation or residual assembly is needed by a sensor.
        return committed.device_values.at(parameters_.torque_device_value)*
            committed.device_values.at(parameters_.shaft.speed_device_value);
    }
    if (measurement_index != 0U) {
        throw std::out_of_range(
            "compressible-gas-compressor control measurement index is invalid");
    }
    return evaluate_compressible_gas_compressor(parameters_, committed)
        .modeled_pressure_ratio;
}

void CompressibleGasCompressorEquationBlockDefinition::append_sparsity(
    const solver::EquationBlockLocation location,
    const solver::DofLayout& layout,
    std::vector<solver::SparseEntry>& entries) const {
    const auto inlet_columns = endpoint_columns(parameters_.inlet, layout);
    const auto outlet_columns = endpoint_columns(parameters_.outlet, layout);
    const std::array<std::size_t, compressible_gas_compressor_derivative_count>
        columns{
            inlet_columns[0],
            inlet_columns[1],
            outlet_columns[0],
            layout.device_dof(parameters_.shaft.speed_device_value),
            location.global_variable_begin,
            location.global_variable_begin + 1U,
        };
    const auto inlet_rows = endpoint_rows(parameters_.inlet, layout);
    const auto outlet_rows = endpoint_rows(parameters_.outlet, layout);
    for (const std::size_t row : {
             inlet_rows[0], inlet_rows[1], outlet_rows[0], outlet_rows[1],
             layout.device_row(parameters_.shaft.torque_equation),
             location.global_equation_begin,
             location.global_equation_begin + 1U}) {
        for (const std::size_t column : columns) {
            entries.push_back({.row = row, .column = column});
        }
    }
}

std::unique_ptr<solver::CompiledEquationBlock>
CompressibleGasCompressorEquationBlockDefinition::compile(
    const solver::EquationBlockLocation location,
    const solver::CscPattern& pattern) const {
    return std::make_unique<CompiledCompressibleGasCompressorBlock>(
        parameters_, descriptor_, location, pattern);
}

std::shared_ptr<const solver::EquationBlockDefinition>
make_compressible_gas_compressor_equation_block(
    CompressibleGasCompressorParameters parameters) {
    return std::make_shared<
        CompressibleGasCompressorEquationBlockDefinition>(
            std::move(parameters));
}

}  // namespace pts::devices
