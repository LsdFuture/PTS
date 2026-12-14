#include "pts/devices/single_phase_compressible_control_volume.hpp"

#include <algorithm>
#include <cmath>
#include <optional>
#include <stdexcept>
#include <unordered_set>
#include <utility>

namespace pts::devices {
namespace {

constexpr std::size_t fluid_width = 2U;
constexpr std::size_t pressure = 0U;
constexpr std::size_t enthalpy = 1U;
constexpr std::size_t structure_temperature = 2U;
constexpr std::size_t heat_input = 0U;

bool positive_finite(const double value) {
    return std::isfinite(value) && value > 0.0;
}

bool finite_in_range(
    const double value,
    const double minimum,
    const double maximum) {
    return std::isfinite(value) && value >= minimum && value <= maximum;
}

physics::SinglePhaseTransportState transport_state(
    const thermo::PropertyResult& value) {
    return {
        .dynamic_viscosity_pa_s = value.dynamic_viscosity_pa_s,
        .thermal_conductivity_w_m_k =
            value.thermal_conductivity_w_m_k,
        .specific_heat_cp_j_kg_k = value.specific_heat_cp_j_kg_k,
    };
}

physics::SinglePhaseTransportState reference_transport_state(
    const SinglePhaseCompressibleControlVolumeParameters& parameters) {
    if (!parameters.structure_to_fluid_correlation.has_value()) {
        throw std::logic_error(
            "electric-heater reference transport requested without correlation");
    }
    const auto& correlation = *parameters.structure_to_fluid_correlation;
    const auto state = parameters.property_backend->evaluate(
        thermo::PressureTemperaturePoint{
            correlation.reference_pressure_pa,
            correlation.reference_temperature_k});
    if (!positive_finite(state.dynamic_viscosity_pa_s) ||
        !positive_finite(state.thermal_conductivity_w_m_k) ||
        !positive_finite(state.specific_heat_cp_j_kg_k)) {
        throw std::invalid_argument(
            "electric-heater reference transport state is invalid");
    }
    return {
        .dynamic_viscosity_pa_s = state.dynamic_viscosity_pa_s,
        .thermal_conductivity_w_m_k =
            state.thermal_conductivity_w_m_k,
        .specific_heat_cp_j_kg_k = state.specific_heat_cp_j_kg_k,
    };
}

struct ElectricHeaterConductanceEvaluation {
    double characteristic_mass_flow_kg_s{};
    double multiplier{1.0};
    double conductance_w_k{};
    double d_conductance_d_pressure{};
    double d_conductance_d_enthalpy{};
    double reynolds_number{};
    double prandtl_number{};
    double nusselt_number{};
};

ElectricHeaterConductanceEvaluation evaluate_heater_conductance(
    const SinglePhaseCompressibleControlVolumeParameters& parameters,
    const SinglePhaseCompressibleStorageEvaluation& fluid,
    const SinglePhaseCompressibleState& candidate,
    const std::optional<double> characteristic_mass_flow_kg_s,
    const physics::SinglePhaseTransportState* operating_transport,
    const physics::SinglePhaseTransportState* cached_reference_transport) {
    ElectricHeaterConductanceEvaluation result{
        .conductance_w_k =
            parameters.structure_to_fluid_conductance_w_k,
    };
    if (!parameters.structure_to_fluid_correlation.has_value()) {
        return result;
    }
    if (!characteristic_mass_flow_kg_s.has_value() ||
        !std::isfinite(*characteristic_mass_flow_kg_s)) {
        throw std::invalid_argument(
            "electric-heater variable conductance requires connected mass flow");
    }
    const auto& correlation = *parameters.structure_to_fluid_correlation;
    const double smoothing =
        std::max(1.0e-9, parameters.design_mass_flow_kg_s * 1.0e-6);
    const double flow = std::hypot(*characteristic_mass_flow_kg_s, smoothing);
    result.characteristic_mass_flow_kg_s =
        std::abs(*characteristic_mass_flow_kg_s);
    double d_multiplier_d_pressure = 0.0;
    double d_multiplier_d_enthalpy = 0.0;
    if (correlation.heat_transfer_model == physics::
            SinglePhaseHeatTransferModel::reynolds_prandtl) {
        if (operating_transport == nullptr) {
            throw std::logic_error(
                "electric-heater operating transport state is missing");
        }
        const auto local_reference = cached_reference_transport == nullptr
            ? std::optional<physics::SinglePhaseTransportState>(
                  reference_transport_state(parameters))
            : std::nullopt;
        const auto& reference = cached_reference_transport == nullptr
            ? *local_reference
            : *cached_reference_transport;
        const auto convection = physics::evaluate_single_phase_forced_convection(
            {
                .design_mass_flow_kg_s = parameters.design_mass_flow_kg_s,
                .flow_area_m2 = correlation.flow_area_m2,
                .hydraulic_diameter_m = correlation.hydraulic_diameter_m,
                .minimum_multiplier =
                    correlation.minimum_heat_transfer_multiplier,
                .maximum_multiplier =
                    correlation.maximum_heat_transfer_multiplier,
            },
            flow, *operating_transport, reference);
        result.multiplier = convection.conductance_multiplier;
        // Re-Pr-Nu transport is evaluated from the last committed state. This
        // keeps conductance fixed inside one Newton solve and refreshes it at
        // every 20 ms outer cycle without cross-block Jacobian fill-in.
        result.reynolds_number = convection.reynolds_number;
        result.prandtl_number = convection.prandtl_number;
        result.nusselt_number = convection.nusselt_number;
    } else {
        result.multiplier =
            std::pow(flow / parameters.design_mass_flow_kg_s,
                     correlation.heat_transfer_mass_flow_exponent) *
            std::pow(fluid.temperature_k /
                         correlation.reference_temperature_k,
                     correlation.heat_transfer_temperature_exponent) *
            std::pow(candidate.pressure_pa /
                         correlation.reference_pressure_pa,
                     correlation.heat_transfer_pressure_exponent);
        if (!positive_finite(result.multiplier)) {
            throw std::invalid_argument(
                "electric-heater power-law conductance multiplier is invalid");
        }
        const double d_multiplier_d_temperature = result.multiplier *
            correlation.heat_transfer_temperature_exponent /
            fluid.temperature_k;
        d_multiplier_d_pressure = result.multiplier *
                correlation.heat_transfer_pressure_exponent /
                candidate.pressure_pa +
            d_multiplier_d_temperature *
                fluid.d_temperature_d_pressure_at_enthalpy;
        d_multiplier_d_enthalpy = d_multiplier_d_temperature *
            fluid.d_temperature_d_enthalpy_at_pressure;
    }
    result.conductance_w_k =
        parameters.structure_to_fluid_conductance_w_k * result.multiplier;
    result.d_conductance_d_pressure =
        parameters.structure_to_fluid_conductance_w_k *
        d_multiplier_d_pressure;
    result.d_conductance_d_enthalpy =
        parameters.structure_to_fluid_conductance_w_k *
        d_multiplier_d_enthalpy;
    return result;
}

void validate_parameters(
    const SinglePhaseCompressibleControlVolumeParameters& parameters) {
    const bool generic_volume = parameters.component_type_id ==
        "single_phase_compressible_control_volume_v1";
    const bool electric_heater = parameters.component_type_id == "electric_heater_v1" ||
        parameters.component_type_id == "single_phase_heat_receiver_v1";
    if ((!generic_volume && !electric_heater) ||
        !std::isfinite(parameters.volume_m3) || parameters.volume_m3 <= 0.0 ||
        !std::isfinite(parameters.elevation_m) ||
        parameters.fluid_port_ids.empty() ||
        parameters.fluid_port_ids.size() > 32U ||
        parameters.property_backend == nullptr ||
        parameters.fluid_medium == solver::FluidMedium::unspecified ||
        parameters.fluid_phase_capability ==
            solver::FluidPhaseCapability::none ||
        !std::isfinite(parameters.input_heat_efficiency) ||
        parameters.input_heat_efficiency <= 0.0 ||
        parameters.input_heat_efficiency > 1.0 ||
        !std::isfinite(parameters.maximum_input_power_w) ||
        parameters.maximum_input_power_w <= 0.0) {
        throw std::invalid_argument(
            "single-phase compressible control-volume parameters are invalid");
    }
    if (electric_heater &&
        parameters.fluid_port_ids !=
            std::vector<std::string>{"inlet", "outlet"}) {
        throw std::invalid_argument(
            "electric heater requires fixed inlet and outlet fluid ports");
    }
    const bool any_structure_parameter =
        parameters.structure_heat_capacity_j_k != 0.0 ||
        parameters.structure_to_fluid_conductance_w_k != 0.0 ||
        parameters.minimum_structure_temperature_k != 0.0 ||
        parameters.maximum_structure_temperature_k != 0.0 ||
        parameters.nominal_structure_temperature_k != 0.0;
    if (any_structure_parameter &&
        (!electric_heater ||
         !std::isfinite(parameters.structure_heat_capacity_j_k) ||
         parameters.structure_heat_capacity_j_k <= 0.0 ||
         !std::isfinite(parameters.structure_to_fluid_conductance_w_k) ||
         parameters.structure_to_fluid_conductance_w_k <= 0.0 ||
         !std::isfinite(parameters.minimum_structure_temperature_k) ||
         parameters.minimum_structure_temperature_k <= 0.0 ||
         !std::isfinite(parameters.maximum_structure_temperature_k) ||
         parameters.maximum_structure_temperature_k <=
             parameters.minimum_structure_temperature_k ||
         !std::isfinite(parameters.nominal_structure_temperature_k) ||
         parameters.nominal_structure_temperature_k <
             parameters.minimum_structure_temperature_k ||
         parameters.nominal_structure_temperature_k >
             parameters.maximum_structure_temperature_k)) {
        throw std::invalid_argument(
            "electric-heater structure thermal parameters are invalid");
    }
    if (parameters.structure_to_fluid_correlation.has_value()) {
        const auto& correlation =
            *parameters.structure_to_fluid_correlation;
        if (!electric_heater || !any_structure_parameter ||
            !positive_finite(parameters.design_mass_flow_kg_s) ||
            !positive_finite(correlation.reference_pressure_pa) ||
            !positive_finite(correlation.reference_temperature_k) ||
            (correlation.heat_transfer_model == physics::
                    SinglePhaseHeatTransferModel::design_point_power_law &&
             (!finite_in_range(
                  correlation.heat_transfer_mass_flow_exponent, 0.0, 2.0) ||
              !finite_in_range(
                  correlation.heat_transfer_temperature_exponent, -2.0, 2.0) ||
              !finite_in_range(
                  correlation.heat_transfer_pressure_exponent, -2.0, 2.0))) ||
            (correlation.heat_transfer_model == physics::
                    SinglePhaseHeatTransferModel::reynolds_prandtl &&
             (!positive_finite(correlation.flow_area_m2) ||
              !positive_finite(correlation.hydraulic_diameter_m) ||
              !positive_finite(
                  correlation.minimum_heat_transfer_multiplier) ||
              !positive_finite(
                  correlation.maximum_heat_transfer_multiplier) ||
              correlation.minimum_heat_transfer_multiplier >
                  correlation.maximum_heat_transfer_multiplier))) {
            throw std::invalid_argument(
                "electric-heater off-design heat-transfer correlation is invalid");
        }
    } else if (parameters.design_mass_flow_kg_s != 0.0) {
        throw std::invalid_argument(
            "electric-heater design flow requires a heat-transfer correlation");
    }
    const auto& capabilities = parameters.property_backend->capabilities();
    if (capabilities.medium_id !=
            solver::fluid_medium_id(parameters.fluid_medium) ||
        !thermo::supports_property_input_pair(
            capabilities,
            thermo::PropertyInputPair::pressure_specific_enthalpy) ||
        !thermo::supports_property_quantity(
            capabilities, thermo::PropertyQuantity::density) ||
        !thermo::supports_property_quantity(
            capabilities,
            thermo::PropertyQuantity::specific_internal_energy)) {
        throw std::invalid_argument(
            "single-phase compressible control volume requires compatible "
            "pressure-enthalpy density/internal-energy properties");
    }
    if (parameters.structure_to_fluid_correlation.has_value() &&
        parameters.structure_to_fluid_correlation->heat_transfer_model ==
            physics::SinglePhaseHeatTransferModel::reynolds_prandtl &&
        (!thermo::supports_property_quantity(
             capabilities, thermo::PropertyQuantity::dynamic_viscosity) ||
         !thermo::supports_property_quantity(
             capabilities, thermo::PropertyQuantity::thermal_conductivity) ||
         !thermo::supports_property_quantity(
             capabilities, thermo::PropertyQuantity::specific_heat_cp))) {
        throw std::invalid_argument(
            "electric-heater Reynolds-Prandtl model requires viscosity, "
            "conductivity and specific heat");
    }
    const solver::FluidPortContract* contract = solver::fluid_port_contract(
        solver::PhysicalPortKind::single_phase_compressible_fluid);
    if (contract == nullptr || !solver::fluid_phase_is_supported(
            contract->allowed_phase_capability,
            parameters.fluid_phase_capability)) {
        throw std::invalid_argument(
            "single-phase compressible control-volume phase is unsupported");
    }
    std::unordered_set<std::string> ids;
    for (const std::string& id : parameters.fluid_port_ids) {
        if (id.empty() || !ids.insert(id).second) {
            throw std::invalid_argument(
                "single-phase compressible control-volume port ids are invalid");
        }
    }
}

SinglePhaseCompressibleState state_at(
    const core::ModelState& state,
    const solver::EquationBlockLocation location) {
    if (state.device_values.size() <
        location.device_value_begin + fluid_width) {
        throw std::invalid_argument(
            "single-phase compressible control-volume state has the wrong shape");
    }
    return {
        .pressure_pa = state.device_values[location.device_value_begin],
        .specific_enthalpy_j_kg =
            state.device_values[location.device_value_begin + 1U],
    };
}

std::vector<solver::EquationBlockPortDefinition> make_ports(
    const SinglePhaseCompressibleControlVolumeParameters& parameters) {
    std::vector<solver::EquationBlockPortDefinition> ports;
    ports.reserve(parameters.fluid_port_ids.size());
    for (const std::string& id : parameters.fluid_port_ids) {
        ports.push_back({
            .id = id,
            .kind = solver::PhysicalPortKind::
                single_phase_compressible_fluid,
            .across_variable_indices = {pressure, enthalpy},
            .through_equation_indices = {0U, 1U},
            .elevation_m = parameters.elevation_m,
            .fluid_medium = parameters.fluid_medium,
            .fluid_phase_capability = parameters.fluid_phase_capability,
        });
    }
    return ports;
}

class CompiledSinglePhaseCompressibleControlVolumeBlock final
    : public solver::CompiledEquationBlock {
public:
    CompiledSinglePhaseCompressibleControlVolumeBlock(
        SinglePhaseCompressibleControlVolumeParameters parameters,
        solver::EquationBlockDescriptor descriptor,
        const solver::EquationBlockLocation location,
        const solver::CscPattern& pattern)
        : parameters_(std::move(parameters)),
          descriptor_(std::move(descriptor)),
          location_(location) {
        if (parameters_.structure_to_fluid_correlation.has_value() &&
            parameters_.structure_to_fluid_correlation->heat_transfer_model ==
                physics::SinglePhaseHeatTransferModel::reynolds_prandtl) {
            reference_transport_ = reference_transport_state(parameters_);
        }
        const std::size_t width = descriptor_.variables.size();
        jacobian_slots_.resize(width * width);
        for (std::size_t row = 0U; row < width; ++row) {
            for (std::size_t column = 0U; column < width; ++column) {
                const std::optional<std::size_t> slot = pattern.find_slot(
                    location_.global_equation_begin + row,
                    location_.global_variable_begin + column);
                if (!slot.has_value()) {
                    throw std::logic_error(
                        "single-phase compressible control-volume sparse "
                        "entry is missing");
                }
                jacobian_slots_[row * width + column] = *slot;
            }
        }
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
        if (initial.device_values.size() <
                location_.device_value_begin + descriptor_.variables.size() ||
            inputs.size() != descriptor_.inputs.size()) {
            throw std::invalid_argument(
                "single-phase compressible control-volume initial shape is invalid");
        }
        if (!inputs.empty()) inputs[heat_input] = 0.0;
    }

    [[nodiscard]] bool input_is_valid(
        const std::size_t input,
        const double value) const noexcept override {
        return !descriptor_.inputs.empty() && input == heat_input && std::isfinite(value) &&
            value >= descriptor_.inputs[heat_input].minimum &&
            value <= descriptor_.inputs[heat_input].maximum;
    }

    void update_scales(
        const core::ModelState& previous,
        const double step_s,
        const std::span<double> row_scales,
        const std::span<double> column_scales) const override {
        if (!std::isfinite(step_s) || step_s <= 0.0 ||
            row_scales.size() < location_.global_equation_begin +
                descriptor_.variables.size() ||
            column_scales.size() < location_.global_variable_begin +
                descriptor_.variables.size()) {
            throw std::invalid_argument(
                "single-phase compressible control-volume scale context is invalid");
        }
        const SinglePhaseCompressibleState state = state_at(previous, location_);
        const thermo::PropertyResult properties =
            parameters_.property_backend->evaluate({
                .pressure_pa = state.pressure_pa,
                .specific_enthalpy_j_kg = state.specific_enthalpy_j_kg,
            });
        const double mass = properties.density_kg_m3 * parameters_.volume_m3;
        const double energy =
            mass * properties.specific_internal_energy_j_kg;
        row_scales[location_.global_equation_begin] =
            std::max(std::abs(mass) / step_s, 1.0);
        row_scales[location_.global_equation_begin + 1U] =
            std::max(std::abs(energy) / step_s, 1.0);
        column_scales[location_.global_variable_begin] =
            descriptor_.variables[pressure].nominal_scale;
        column_scales[location_.global_variable_begin + 1U] =
            descriptor_.variables[enthalpy].nominal_scale;
        if (descriptor_.variables.size() > fluid_width) {
            const double structure_temperature_k = previous.device_values[
                location_.device_value_begin + structure_temperature];
            row_scales[location_.global_equation_begin +
                       structure_temperature] = std::max({
                std::abs(parameters_.structure_heat_capacity_j_k *
                         structure_temperature_k / step_s),
                parameters_.maximum_input_power_w,
                1.0});
            column_scales[location_.global_variable_begin +
                          structure_temperature] =
                descriptor_.variables[structure_temperature].nominal_scale;
        }
    }

    void accumulate_flow_local_loss(
        const core::ModelState&,
        const std::span<double>) const override {}

    void assemble(
        const solver::EquationBlockAssemblyContext& context,
        solver::SparseSystem& system) const override {
        if (context.inputs.size() != descriptor_.inputs.size()) {
            throw std::invalid_argument(
                "single-phase compressible control volume received an "
                "invalid input vector");
        }
        const std::size_t width = descriptor_.variables.size();
        if (electric_heater_has_independent_structure(parameters_)) {
            const auto previous_fluid = state_at(context.previous, location_);
            if (parameters_.structure_to_fluid_correlation.has_value() &&
                parameters_.structure_to_fluid_correlation->heat_transfer_model ==
                    physics::SinglePhaseHeatTransferModel::reynolds_prandtl &&
                (!operating_transport_.has_value() ||
                 operating_transport_pressure_pa_ !=
                     previous_fluid.pressure_pa ||
                 operating_transport_enthalpy_j_kg_ !=
                     previous_fluid.specific_enthalpy_j_kg)) {
                operating_transport_ = transport_state(
                    parameters_.property_backend->evaluate({
                        .pressure_pa = previous_fluid.pressure_pa,
                        .specific_enthalpy_j_kg =
                            previous_fluid.specific_enthalpy_j_kg,
                    }));
                operating_transport_pressure_pa_ =
                    previous_fluid.pressure_pa;
                operating_transport_enthalpy_j_kg_ =
                    previous_fluid.specific_enthalpy_j_kg;
            }
            const auto evaluation = evaluate_electric_heater_thermal_storage(
                parameters_,
                previous_fluid,
                state_at(context.candidate, location_),
                context.previous.device_values[
                    location_.device_value_begin + structure_temperature],
                context.candidate.device_values[
                    location_.device_value_begin + structure_temperature],
                context.step_s,
                context.inputs.empty() ? 0.0 : context.inputs[heat_input],
                context.characteristic_mass_flow_kg_s,
                operating_transport_.has_value()
                    ? &*operating_transport_
                    : nullptr,
                reference_transport_.has_value()
                    ? &*reference_transport_
                    : nullptr);
            engineering_measurements_.latest = {evaluation.structure_to_fluid_heat_w};
            latest_thermal_observation_ = {
                .block_index = location_.block_index,
                .interval_s = context.step_s,
                .heat_to_fluid_w = evaluation.structure_to_fluid_heat_w,
                .structure_storage_rate_w = evaluation.structure_energy_storage_rate_w,
                .balance_residual_w = evaluation.residuals[2U],
                .characteristic_mass_flow_kg_s = evaluation.characteristic_mass_flow_kg_s,
                .conductance_multiplier = evaluation.heat_transfer_conductance_multiplier,
                .conductance_w_k = evaluation.actual_structure_to_fluid_conductance_w_k,
                .reynolds_number = evaluation.reynolds_number,
                .prandtl_number = evaluation.prandtl_number,
                .nusselt_number = evaluation.nusselt_number,
            };
            for (std::size_t row = 0U; row < width; ++row) {
                system.add_residual(
                    location_.global_equation_begin + row,
                    evaluation.residuals[row]);
                for (std::size_t column = 0U; column < width; ++column) {
                    system.add_jacobian(
                        jacobian_slots_[row * width + column],
                        evaluation.jacobian[row * width + column]);
                }
            }
            return;
        }
        const auto evaluation = evaluate_single_phase_compressible_storage(
            parameters_, state_at(context.previous, location_),
            state_at(context.candidate, location_), context.step_s,
            (context.inputs.empty() ? 0.0 : context.inputs[heat_input]) * parameters_.input_heat_efficiency);
        for (std::size_t row = 0U; row < fluid_width; ++row) {
            system.add_residual(
                location_.global_equation_begin + row,
                evaluation.residuals[row]);
            for (std::size_t column = 0U; column < fluid_width; ++column) {
                system.add_jacobian(
                    jacobian_slots_[row * fluid_width + column],
                    evaluation.jacobian[row * fluid_width + column]);
            }
        }
    }

    [[nodiscard]] bool state_is_valid(
        const core::ModelState& candidate) const noexcept override {
        try {
            const SinglePhaseCompressibleState state =
                state_at(candidate, location_);
            const auto& envelope =
                parameters_.property_backend->capabilities().validity_envelope;
            // Line-search validation is immediately followed by assemble(),
            // which evaluates the complete state and all required derivatives.
            // Repeating a full real-gas property call here doubles the dominant
            // work for every trial candidate. Coordinate bounds reject gross
            // overshoots cheaply; non-rectangular thermodynamic-domain failures
            // are still rejected by the authoritative assembly evaluation and
            // therefore can never reach a committed state.
            const bool fluid_valid = std::isfinite(state.pressure_pa) &&
                state.pressure_pa >= envelope.minimum_pressure_pa &&
                state.pressure_pa <= envelope.maximum_pressure_pa &&
                std::isfinite(state.specific_enthalpy_j_kg) &&
                state.specific_enthalpy_j_kg >=
                    envelope.minimum_specific_enthalpy_j_kg &&
                state.specific_enthalpy_j_kg <=
                    envelope.maximum_specific_enthalpy_j_kg;
            if (!fluid_valid ||
                !electric_heater_has_independent_structure(parameters_)) {
                return fluid_valid;
            }
            const double temperature_k = candidate.device_values[
                location_.device_value_begin + structure_temperature];
            return std::isfinite(temperature_k) &&
                temperature_k >= parameters_.minimum_structure_temperature_k &&
                temperature_k <= parameters_.maximum_structure_temperature_k;
        } catch (const std::exception&) {
            return false;
        }
    }

    [[nodiscard]] const solver::ThermalObservation*
    latest_thermal_observation() const noexcept override {
        return electric_heater_has_independent_structure(parameters_)
            ? &latest_thermal_observation_ : nullptr;
    }

    void commit_engineering_measurements() const noexcept override {
        engineering_measurements_.commit();
    }
    [[nodiscard]] std::span<const double>
    committed_engineering_measurements() const noexcept override {
        return electric_heater_has_independent_structure(parameters_)
            ? std::span<const double>{engineering_measurements_.committed}
            : std::span<const double>{};
    }

private:
    mutable solver::CommittedEngineeringMeasurements<1> engineering_measurements_;
    mutable solver::ThermalObservation latest_thermal_observation_{};
    SinglePhaseCompressibleControlVolumeParameters parameters_;
    solver::EquationBlockDescriptor descriptor_;
    solver::EquationBlockLocation location_;
    std::vector<std::size_t> jacobian_slots_;
    std::optional<physics::SinglePhaseTransportState> reference_transport_;
    mutable std::optional<physics::SinglePhaseTransportState>
        operating_transport_;
    mutable double operating_transport_pressure_pa_{};
    mutable double operating_transport_enthalpy_j_kg_{};
};

}  // namespace

bool electric_heater_has_independent_structure(
    const SinglePhaseCompressibleControlVolumeParameters& parameters) noexcept {
    return (parameters.component_type_id == "electric_heater_v1" || parameters.component_type_id == "single_phase_heat_receiver_v1") &&
        parameters.structure_heat_capacity_j_k > 0.0 &&
        parameters.structure_to_fluid_conductance_w_k > 0.0;
}

SinglePhaseCompressibleStorageEvaluation
evaluate_single_phase_compressible_storage(
    const SinglePhaseCompressibleControlVolumeParameters& parameters,
    const SinglePhaseCompressibleState& previous,
    const SinglePhaseCompressibleState& candidate,
    const double step_s,
    const double external_heat_w) {
    validate_parameters(parameters);
    if (!std::isfinite(step_s) || step_s <= 0.0 ||
        !std::isfinite(external_heat_w)) {
        throw std::invalid_argument(
            "single-phase compressible storage step or heat input is invalid");
    }
    constexpr thermo::PropertyQuantityMask candidate_quantities =
        thermo::property_quantity_bit(thermo::PropertyQuantity::pressure) |
        thermo::property_quantity_bit(
            thermo::PropertyQuantity::specific_enthalpy) |
        thermo::property_quantity_bit(thermo::PropertyQuantity::density) |
        thermo::property_quantity_bit(
            thermo::PropertyQuantity::specific_internal_energy) |
        thermo::property_quantity_bit(thermo::PropertyQuantity::temperature);
    const thermo::PropertyResult previous_properties =
        parameters.property_backend->evaluate({
            .pressure_pa = previous.pressure_pa,
            .specific_enthalpy_j_kg = previous.specific_enthalpy_j_kg,
        });
    const thermo::RequestedPropertyDerivativeResult candidate_properties =
        parameters.property_backend->evaluate_requested_with_derivatives(
            {
                .pressure_pa = candidate.pressure_pa,
                .specific_enthalpy_j_kg = candidate.specific_enthalpy_j_kg,
            },
            {.quantities = candidate_quantities});
    const thermo::PropertyResult& candidate_state =
        candidate_properties.result.state;
    const double previous_mass =
        parameters.volume_m3 * previous_properties.density_kg_m3;
    const double candidate_mass =
        parameters.volume_m3 * candidate_state.density_kg_m3;
    const double previous_energy = previous_mass *
        previous_properties.specific_internal_energy_j_kg;
    const double candidate_energy = candidate_mass *
        candidate_state.specific_internal_energy_j_kg;
    const double inverse_step = 1.0 / step_s;
    const double d_mass_d_pressure = parameters.volume_m3 *
        candidate_properties.derivative_wrt_pressure_at_enthalpy
            .density_kg_m3;
    const double d_mass_d_enthalpy = parameters.volume_m3 *
        candidate_properties.derivative_wrt_enthalpy_at_pressure
            .density_kg_m3;
    const double internal_energy =
        candidate_state.specific_internal_energy_j_kg;
    const double density = candidate_state.density_kg_m3;
    const double d_energy_d_pressure = parameters.volume_m3 *
        (internal_energy *
             candidate_properties.derivative_wrt_pressure_at_enthalpy
                 .density_kg_m3 +
         density *
             candidate_properties.derivative_wrt_pressure_at_enthalpy
                 .specific_internal_energy_j_kg);
    const double d_energy_d_enthalpy = parameters.volume_m3 *
        (internal_energy *
             candidate_properties.derivative_wrt_enthalpy_at_pressure
                 .density_kg_m3 +
         density *
             candidate_properties.derivative_wrt_enthalpy_at_pressure
                 .specific_internal_energy_j_kg);
    return {
        .residuals = {
            (candidate_mass - previous_mass) * inverse_step,
            (candidate_energy - previous_energy) * inverse_step -
                external_heat_w,
        },
        .jacobian = {
            d_mass_d_pressure * inverse_step,
            d_mass_d_enthalpy * inverse_step,
            d_energy_d_pressure * inverse_step,
            d_energy_d_enthalpy * inverse_step,
        },
        .stored_mass_kg = candidate_mass,
        .stored_internal_energy_j = candidate_energy,
        .temperature_k = candidate_state.temperature_k,
        .d_temperature_d_pressure_at_enthalpy =
            candidate_properties.derivative_wrt_pressure_at_enthalpy
                .temperature_k,
        .d_temperature_d_enthalpy_at_pressure =
            candidate_properties.derivative_wrt_enthalpy_at_pressure
                .temperature_k,
    };
}

ElectricHeaterThermalEvaluation evaluate_electric_heater_thermal_storage(
    const SinglePhaseCompressibleControlVolumeParameters& parameters,
    const SinglePhaseCompressibleState& previous_fluid,
    const SinglePhaseCompressibleState& candidate_fluid,
    const double previous_structure_temperature_k,
    const double candidate_structure_temperature_k,
    const double step_s,
    const double electrical_power_w,
    const std::optional<double> characteristic_mass_flow_kg_s,
    const physics::SinglePhaseTransportState* operating_transport,
    const physics::SinglePhaseTransportState* reference_transport) {
    validate_parameters(parameters);
    if (!electric_heater_has_independent_structure(parameters) ||
        !std::isfinite(previous_structure_temperature_k) ||
        !std::isfinite(candidate_structure_temperature_k) ||
        !std::isfinite(electrical_power_w) || electrical_power_w < 0.0 ||
        electrical_power_w > parameters.maximum_input_power_w) {
        throw std::invalid_argument(
            "electric-heater thermal storage state or input is invalid");
    }
    const auto fluid = evaluate_single_phase_compressible_storage(
        parameters, previous_fluid, candidate_fluid, step_s, 0.0);
    std::optional<physics::SinglePhaseTransportState>
        local_operating_transport;
    if (parameters.structure_to_fluid_correlation.has_value() &&
        parameters.structure_to_fluid_correlation->heat_transfer_model ==
            physics::SinglePhaseHeatTransferModel::reynolds_prandtl &&
        operating_transport == nullptr) {
        local_operating_transport = transport_state(
            parameters.property_backend->evaluate({
                .pressure_pa = previous_fluid.pressure_pa,
                .specific_enthalpy_j_kg =
                    previous_fluid.specific_enthalpy_j_kg,
            }));
        operating_transport = &*local_operating_transport;
    }
    const auto conductance_evaluation = evaluate_heater_conductance(
        parameters, fluid, candidate_fluid,
        characteristic_mass_flow_kg_s, operating_transport,
        reference_transport);
    const double conductance = conductance_evaluation.conductance_w_k;
    const double temperature_difference =
        candidate_structure_temperature_k - fluid.temperature_k;
    const double heat_to_fluid = conductance *
        temperature_difference;
    const double useful_electrical_power =
        electrical_power_w * parameters.input_heat_efficiency;
    const double structure_storage_rate =
        parameters.structure_heat_capacity_j_k *
        (candidate_structure_temperature_k -
         previous_structure_temperature_k) /
        step_s;
    ElectricHeaterThermalEvaluation result{
        .residuals = {
            fluid.residuals[0],
            fluid.residuals[1] - heat_to_fluid,
            structure_storage_rate - useful_electrical_power + heat_to_fluid,
        },
        .stored_mass_kg = fluid.stored_mass_kg,
        .stored_fluid_internal_energy_j = fluid.stored_internal_energy_j,
        .structure_temperature_k = candidate_structure_temperature_k,
        .structure_stored_thermal_energy_j =
            parameters.structure_heat_capacity_j_k *
            candidate_structure_temperature_k,
        .useful_electrical_power_w = useful_electrical_power,
        .characteristic_mass_flow_kg_s =
            conductance_evaluation.characteristic_mass_flow_kg_s,
        .heat_transfer_conductance_multiplier =
            conductance_evaluation.multiplier,
        .actual_structure_to_fluid_conductance_w_k = conductance,
        .reynolds_number = conductance_evaluation.reynolds_number,
        .prandtl_number = conductance_evaluation.prandtl_number,
        .nusselt_number = conductance_evaluation.nusselt_number,
        .structure_to_fluid_heat_w = heat_to_fluid,
        .structure_energy_storage_rate_w = structure_storage_rate,
    };
    result.jacobian[0] = fluid.jacobian[0];
    result.jacobian[1] = fluid.jacobian[1];
    result.jacobian[2] = 0.0;
    const double d_heat_d_pressure =
        conductance_evaluation.d_conductance_d_pressure *
            temperature_difference -
        conductance * fluid.d_temperature_d_pressure_at_enthalpy;
    const double d_heat_d_enthalpy =
        conductance_evaluation.d_conductance_d_enthalpy *
            temperature_difference -
        conductance * fluid.d_temperature_d_enthalpy_at_pressure;
    result.jacobian[3] = fluid.jacobian[2] - d_heat_d_pressure;
    result.jacobian[4] = fluid.jacobian[3] - d_heat_d_enthalpy;
    result.jacobian[5] = -conductance;
    result.jacobian[6] = d_heat_d_pressure;
    result.jacobian[7] = d_heat_d_enthalpy;
    result.jacobian[8] =
        parameters.structure_heat_capacity_j_k / step_s + conductance;
    return result;
}

SinglePhaseCompressibleControlVolumeEquationBlockDefinition::
    SinglePhaseCompressibleControlVolumeEquationBlockDefinition(
        SinglePhaseCompressibleControlVolumeParameters parameters)
    : parameters_(std::move(parameters)) {
    validate_parameters(parameters_);
    const auto& envelope =
        parameters_.property_backend->capabilities().validity_envelope;
    descriptor_ = {
        .type_id = parameters_.component_type_id,
        .variables = {
            {.id = "pressure_pa",
             .kind = solver::EquationVariableKind::differential,
             .nominal_scale = std::max(
                 0.5 * (envelope.minimum_pressure_pa +
                        envelope.maximum_pressure_pa),
                 1.0),
             .minimum = envelope.minimum_pressure_pa,
             .maximum = envelope.maximum_pressure_pa,
             .snapshot_required = true,
             .unit = "Pa"},
            {.id = "specific_enthalpy_j_kg",
             .kind = solver::EquationVariableKind::differential,
             .nominal_scale = std::max({
                 std::abs(envelope.minimum_specific_enthalpy_j_kg),
                 std::abs(envelope.maximum_specific_enthalpy_j_kg),
                 1.0}),
             .minimum = envelope.minimum_specific_enthalpy_j_kg,
             .maximum = envelope.maximum_specific_enthalpy_j_kg,
             .snapshot_required = true,
             .unit = "J/kg"},
        },
        .equation_count = fluid_width,
        .inputs = {{.id = parameters_.component_type_id ==
                              "electric_heater_v1"
                          ? "electrical_power_w"
                          : "external_heat_w",
                    .nominal_scale = std::max(
                        0.5 * parameters_.maximum_input_power_w, 1.0),
                    .minimum = parameters_.component_type_id ==
                                   "electric_heater_v1"
                               ? 0.0
                               : -parameters_.maximum_input_power_w,
                    .maximum = parameters_.maximum_input_power_w,
                    .unit = "W"}},
        .ports = make_ports(parameters_),
        .equation_ids = {
            "total_mass_balance",
            "total_internal_energy_balance",
        },
        .control_measurements = {{
            .id = "temperature_k",
            .minimum = envelope.minimum_temperature_k,
            .maximum = envelope.maximum_temperature_k,
            .unit = "K",
        }},
    };
    if (electric_heater_has_independent_structure(parameters_)) {
        descriptor_.variables.push_back({
            .id = "structure_temperature_k",
            .kind = solver::EquationVariableKind::differential,
            .nominal_scale = parameters_.nominal_structure_temperature_k,
            .minimum = parameters_.minimum_structure_temperature_k,
            .maximum = parameters_.maximum_structure_temperature_k,
            .snapshot_required = true,
            .unit = "K",
        });
        descriptor_.engineering_measurements = {{"structure_to_fluid_heat_w", "W"}};
        descriptor_.equation_count = 3U;
        descriptor_.equation_ids.push_back("structure_energy_balance");
        descriptor_.ports.push_back({.id="structure_thermal",.kind=solver::PhysicalPortKind::thermal,
            .across_variable_indices={2U},.through_equation_indices={2U},
            .thermal_across_model=solver::ThermalAcrossModel::explicit_temperature});
    }
    if (parameters_.component_type_id == "single_phase_heat_receiver_v1") descriptor_.inputs.clear();
}

const solver::EquationBlockDescriptor&
SinglePhaseCompressibleControlVolumeEquationBlockDefinition::descriptor()
    const noexcept {
    return descriptor_;
}

double SinglePhaseCompressibleControlVolumeEquationBlockDefinition::
    control_measurement(
        const std::size_t measurement_index,
        const core::ModelState& committed) const {
    if (measurement_index != 0U) {
        throw std::out_of_range(
            "single-phase compressible control-volume measurement index is invalid");
    }
    if (parameters_.first_device_value + 1U >= committed.device_values.size()) {
        throw std::out_of_range(
            "single-phase compressible control-volume measurement state is unavailable");
    }
    const thermo::PropertyResult state =
        parameters_.property_backend->evaluate(thermo::PressureEnthalpyPoint{
            .pressure_pa =
                committed.device_values[parameters_.first_device_value],
            .specific_enthalpy_j_kg =
                committed.device_values[parameters_.first_device_value + 1U],
        });
    return state.temperature_k;
}

void SinglePhaseCompressibleControlVolumeEquationBlockDefinition::
    append_sparsity(
        const solver::EquationBlockLocation location,
        const solver::DofLayout& layout,
        std::vector<solver::SparseEntry>& entries) const {
    const std::size_t width = descriptor_.variables.size();
    if (location.device_value_begin + width > layout.device_value_count()) {
        throw std::out_of_range(
            "single-phase compressible control-volume location is outside "
            "the layout");
    }
    for (std::size_t row = 0U; row < width; ++row) {
        for (std::size_t column = 0U; column < width; ++column) {
            entries.push_back({
                .row = location.global_equation_begin + row,
                .column = location.global_variable_begin + column,
            });
        }
    }
}

std::unique_ptr<solver::CompiledEquationBlock>
SinglePhaseCompressibleControlVolumeEquationBlockDefinition::compile(
    const solver::EquationBlockLocation location,
    const solver::CscPattern& pattern) const {
    return std::make_unique<
        CompiledSinglePhaseCompressibleControlVolumeBlock>(
            parameters_, descriptor_, location, pattern);
}

std::shared_ptr<const solver::EquationBlockDefinition>
make_single_phase_compressible_control_volume_equation_block(
    SinglePhaseCompressibleControlVolumeParameters parameters) {
    return std::make_shared<
        SinglePhaseCompressibleControlVolumeEquationBlockDefinition>(
            std::move(parameters));
}

}  // namespace pts::devices
