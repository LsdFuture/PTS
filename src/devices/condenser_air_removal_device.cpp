#include "pts/devices/condenser_air_removal_device.hpp"

#include <algorithm>
#include <cmath>
#include <optional>
#include <stdexcept>
#include <utility>

namespace pts::devices {
namespace {

constexpr double dry_air_specific_heat_cp_j_kg_k = 1005.0;

std::array<std::size_t, 4U> endpoint_rows(
    const TwoPhaseFluidEndpoint& endpoint,
    const solver::DofLayout& layout) {
    std::array<std::size_t, 4U> rows{};
    for (std::size_t index = 0U; index < rows.size(); ++index) {
        rows[index] = endpoint.kind == TwoPhaseFluidEndpointKind::network_node
            ? layout.node_row(
                  endpoint.node_index,
                  static_cast<solver::NodeEquation>(index))
            : layout.device_row(endpoint.device_equation_indices[index]);
    }
    return rows;
}

std::size_t endpoint_vapor_enthalpy_column(
    const TwoPhaseFluidEndpoint& endpoint,
    const solver::DofLayout& layout) {
    return endpoint.kind == TwoPhaseFluidEndpointKind::network_node
        ? layout.node_dof(
              endpoint.node_index, solver::NodeVariable::vapor_enthalpy)
        : layout.device_dof(endpoint.device_value_indices[2U]);
}

void validate_parameters(
    const IndependentCondenserAirRemovalDeviceParameters& p) {
    const auto& condenser = p.condenser_parameters;
    if ((p.component_type_id != "steam_jet_air_ejector_v1" &&
         p.component_type_id != "liquid_ring_vacuum_pump_v1") ||
        p.condenser_id.empty() ||
        !condenser.noncondensable_gas.has_value() ||
        !condenser.external_air_removal_connected ||
        !std::isfinite(p.default_command) || p.default_command < 0.0 ||
        p.default_command > 1.0 ||
        !std::isfinite(p.rated_extraction_mass_flow_kg_s) ||
        p.rated_extraction_mass_flow_kg_s <= 0.0 ||
        !std::isfinite(p.maximum_extraction_mass_flow_kg_s) ||
        p.maximum_extraction_mass_flow_kg_s <
            p.rated_extraction_mass_flow_kg_s ||
        !std::isfinite(p.reference_noncondensable_partial_pressure_pa) ||
        p.reference_noncondensable_partial_pressure_pa <= 0.0 ||
        p.reference_noncondensable_partial_pressure_pa >
            condenser.noncondensable_gas->maximum_partial_pressure_pa ||
        !std::isfinite(p.capacity_pressure_exponent) ||
        p.capacity_pressure_exponent < 0.25 ||
        p.capacity_pressure_exponent > 4.0) {
        throw std::invalid_argument(
            "condenser air-removal-device parameters are outside their "
            "domain");
    }
    if (p.technology ==
            CondenserAirRemovalTechnology::steam_jet_air_ejector) {
        if (!p.motive_steam_in.has_value() ||
            p.motive_steam_in->component_id.empty() ||
            p.motive_steam_in->fluid_medium !=
                solver::FluidMedium::water_steam ||
            !solver::fluid_phase_is_supported(
                p.motive_steam_in->fluid_phase_capability,
                solver::FluidPhaseCapability::vapor) ||
            p.condensate_return_port_id != "air_ejector_condensate_in" ||
            !std::isfinite(p.reference_motive_steam_pressure_pa) ||
            p.reference_motive_steam_pressure_pa <= 0.0 ||
            !std::isfinite(p.motive_steam_pressure_exponent) ||
            p.motive_steam_pressure_exponent < 0.25 ||
            p.motive_steam_pressure_exponent > 4.0 ||
            !std::isfinite(
                p.minimum_motive_steam_capacity_multiplier) ||
            p.minimum_motive_steam_capacity_multiplier <= 0.0 ||
            !std::isfinite(
                p.maximum_motive_steam_capacity_multiplier) ||
            p.maximum_motive_steam_capacity_multiplier <
                p.minimum_motive_steam_capacity_multiplier ||
            !std::isfinite(p.rated_motive_steam_mass_flow_kg_s) ||
            p.rated_motive_steam_mass_flow_kg_s <= 0.0 ||
            p.rated_electrical_power_w != 0.0 ||
            p.rated_seal_water_mass_flow_kg_s != 0.0) {
            throw std::invalid_argument(
                "steam-jet air-ejector resource parameters are invalid");
        }
    } else if (p.motive_steam_in.has_value() ||
               !p.condensate_return_port_id.empty() ||
               !std::isfinite(p.rated_electrical_power_w) ||
               p.rated_electrical_power_w <= 0.0 ||
               !std::isfinite(p.minimum_running_power_fraction) ||
               p.minimum_running_power_fraction < 0.0 ||
               p.minimum_running_power_fraction > 1.0 ||
               !std::isfinite(p.rated_seal_water_mass_flow_kg_s) ||
               p.rated_seal_water_mass_flow_kg_s < 0.0 ||
               p.rated_motive_steam_mass_flow_kg_s != 0.0) {
        throw std::invalid_argument(
            "liquid-ring vacuum-pump resource parameters are invalid");
    }
}

std::size_t required_slot(
    const solver::CscPattern& pattern,
    const std::size_t row,
    const std::size_t column) {
    const std::optional<std::size_t> slot = pattern.find_slot(row, column);
    if (!slot.has_value()) {
        throw std::logic_error(
            "condenser air-removal sparse entry was not declared");
    }
    return *slot;
}

class CompiledCondenserAirRemovalDeviceBlock final
    : public solver::CompiledEquationBlock {
public:
    CompiledCondenserAirRemovalDeviceBlock(
        IndependentCondenserAirRemovalDeviceParameters parameters,
        solver::EquationBlockDescriptor descriptor,
        const solver::EquationBlockLocation location,
        const solver::CscPattern& pattern)
        : parameters_(std::move(parameters)),
          descriptor_(std::move(descriptor)),
          location_(location),
          capacity_steam_pressure_slot_(required_slot(
              pattern, location_.global_equation_begin,
              pattern.layout().device_dof(
                  parameters_.condenser_parameters.first_device_value))),
          capacity_hotwell_mass_slot_(required_slot(
              pattern, location_.global_equation_begin,
              pattern.layout().device_dof(
                  parameters_.condenser_parameters.first_device_value + 1U))),
          capacity_gas_mass_slot_(required_slot(
              pattern, location_.global_equation_begin,
              pattern.layout().device_dof(
                  parameters_.condenser_parameters.first_device_value + 5U))),
          capacity_extraction_slot_(required_slot(
              pattern, location_.global_equation_begin,
              location_.global_variable_begin)),
          condenser_mass_extraction_slot_(required_slot(
              pattern,
              pattern.layout().device_row(
                  parameters_.condenser_noncondensable_mass_equation),
              location_.global_variable_begin)),
          condenser_energy_extraction_slot_(required_slot(
              pattern,
              pattern.layout().device_row(
                  parameters_.condenser_energy_equation),
              location_.global_variable_begin)),
          condenser_energy_pressure_slot_(required_slot(
              pattern,
              pattern.layout().device_row(
                  parameters_.condenser_energy_equation),
              pattern.layout().device_dof(
                  parameters_.condenser_parameters.first_device_value))) {
        if (parameters_.technology ==
            CondenserAirRemovalTechnology::steam_jet_air_ejector) {
            const auto& motive = *parameters_.motive_steam_in;
            motive_steam_rows_ = endpoint_rows(motive, pattern.layout());
            motive_steam_energy_enthalpy_slot_ = required_slot(
                pattern, motive_steam_rows_[2U],
                endpoint_vapor_enthalpy_column(motive, pattern.layout()));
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
            initial.device_values.size() <= location_.device_value_begin) {
            throw std::invalid_argument(
                "condenser air-removal initial shape is invalid");
        }
        inputs[0] = parameters_.default_command;
        static_cast<void>(evaluate_condenser_air_removal_device(
            parameters_, initial,
            initial.device_values[location_.device_value_begin], inputs[0]));
    }

    [[nodiscard]] bool input_is_valid(
        const std::size_t input, const double value) const noexcept override {
        return input == 0U && std::isfinite(value) &&
            value >= 0.0 && value <= 1.0;
    }

    void update_scales(
        const core::ModelState& previous,
        const double step_s,
        const std::span<double> row_scales,
        const std::span<double> column_scales) const override {
        if (previous.device_values.size() <= location_.device_value_begin ||
            !std::isfinite(step_s) || step_s <= 0.0 ||
            row_scales.size() <= location_.global_equation_begin ||
            column_scales.size() <= location_.global_variable_begin) {
            throw std::invalid_argument(
                "condenser air-removal scale context is invalid");
        }
        row_scales[location_.global_equation_begin] =
            parameters_.maximum_extraction_mass_flow_kg_s;
        column_scales[location_.global_variable_begin] =
            parameters_.maximum_extraction_mass_flow_kg_s;
    }

    void accumulate_flow_local_loss(
        const core::ModelState&, const std::span<double>) const override {}

    void assemble(
        const solver::EquationBlockAssemblyContext& context,
        solver::SparseSystem& system) const override {
        if (context.inputs.size() != 1U ||
            context.candidate.device_values.size() <=
                location_.device_value_begin) {
            throw std::invalid_argument(
                "condenser air-removal assembly shape is invalid");
        }
        const double extraction = context.candidate.device_values[
            location_.device_value_begin];
        const auto suction = evaluate_condenser_air_removal_suction_state(
            parameters_.condenser_parameters, context.candidate);
        std::optional<double> frozen_motive_steam_pressure_pa;
        if (parameters_.technology ==
            CondenserAirRemovalTechnology::steam_jet_air_ejector) {
            frozen_motive_steam_pressure_pa =
                two_phase_fluid_endpoint_state(
                    *parameters_.motive_steam_in, context.previous)
                    .pressure_pa;
        }
        const auto value = evaluate_condenser_air_removal_device(
            parameters_, context.candidate, extraction, context.inputs[0],
            frozen_motive_steam_pressure_pa);

        system.add_residual(
            location_.global_equation_begin, value.capacity_residual_kg_s);
        system.add_residual(
            system.pattern().layout().device_row(
                parameters_.condenser_noncondensable_mass_equation),
            extraction);
        system.add_residual(
            system.pattern().layout().device_row(
                parameters_.condenser_energy_equation),
            extraction * dry_air_specific_heat_cp_j_kg_k *
                suction.saturation_temperature_k);
        if (parameters_.technology ==
            CondenserAirRemovalTechnology::steam_jet_air_ejector) {
            const double motive_steam = value.motive_steam_mass_flow_kg_s;
            system.add_residual(motive_steam_rows_[0U], motive_steam);
            system.add_residual(
                motive_steam_rows_[2U],
                motive_steam * value.motive_steam_specific_enthalpy_j_kg);
            system.add_residual(
                system.pattern().layout().device_row(
                    parameters_.condenser_mass_equation),
                -value.condensate_return_mass_flow_kg_s);
            system.add_residual(
                system.pattern().layout().device_row(
                    parameters_.condenser_energy_equation),
                -value.condensate_return_mass_flow_kg_s *
                    value.condensate_return_specific_enthalpy_j_kg);
        }
        system.add_jacobian(
            capacity_steam_pressure_slot_,
            value.d_capacity_residual_d_steam_pressure);
        system.add_jacobian(
            capacity_hotwell_mass_slot_,
            value.d_capacity_residual_d_hotwell_mass);
        system.add_jacobian(
            capacity_gas_mass_slot_,
            value.d_capacity_residual_d_noncondensable_mass);
        system.add_jacobian(capacity_extraction_slot_, 1.0);
        system.add_jacobian(condenser_mass_extraction_slot_, 1.0);
        system.add_jacobian(
            condenser_energy_extraction_slot_,
            dry_air_specific_heat_cp_j_kg_k *
                suction.saturation_temperature_k);
        system.add_jacobian(
            condenser_energy_pressure_slot_,
            extraction * dry_air_specific_heat_cp_j_kg_k *
                suction.d_saturation_temperature_d_steam_pressure);
        if (parameters_.technology ==
            CondenserAirRemovalTechnology::steam_jet_air_ejector) {
            system.add_jacobian(
                *motive_steam_energy_enthalpy_slot_,
                value.motive_steam_mass_flow_kg_s);
            system.add_jacobian(
                condenser_energy_pressure_slot_,
                -value.condensate_return_mass_flow_kg_s *
                    suction.d_saturated_liquid_enthalpy_d_steam_pressure);
        }
    }

    [[nodiscard]] bool state_is_valid(
        const core::ModelState& candidate) const noexcept override {
        if (candidate.device_values.size() <= location_.device_value_begin) {
            return false;
        }
        const double extraction =
            candidate.device_values[location_.device_value_begin];
        return std::isfinite(extraction) && extraction >= 0.0 &&
            extraction <= parameters_.maximum_extraction_mass_flow_kg_s;
    }

private:
    IndependentCondenserAirRemovalDeviceParameters parameters_;
    solver::EquationBlockDescriptor descriptor_;
    solver::EquationBlockLocation location_;
    std::size_t capacity_steam_pressure_slot_{};
    std::size_t capacity_hotwell_mass_slot_{};
    std::size_t capacity_gas_mass_slot_{};
    std::size_t capacity_extraction_slot_{};
    std::size_t condenser_mass_extraction_slot_{};
    std::size_t condenser_energy_extraction_slot_{};
    std::size_t condenser_energy_pressure_slot_{};
    std::array<std::size_t, 4U> motive_steam_rows_{};
    std::optional<std::size_t> motive_steam_energy_enthalpy_slot_;
};

}  // namespace

CondenserAirRemovalDeviceEvaluation evaluate_condenser_air_removal_device(
    const IndependentCondenserAirRemovalDeviceParameters& p,
    const core::ModelState& candidate,
    const double extraction_mass_flow_kg_s,
    const double command,
    const std::optional<double> frozen_motive_steam_pressure_pa) {
    validate_parameters(p);
    if (!std::isfinite(extraction_mass_flow_kg_s) ||
        extraction_mass_flow_kg_s < 0.0 ||
        extraction_mass_flow_kg_s > p.maximum_extraction_mass_flow_kg_s ||
        !std::isfinite(command) || command < 0.0 || command > 1.0) {
        throw std::invalid_argument(
            "condenser air-removal operating state is outside its domain");
    }
    const auto suction = evaluate_condenser_air_removal_suction_state(
        p.condenser_parameters, candidate);
    const double pressure_ratio =
        suction.noncondensable_partial_pressure_pa /
        p.reference_noncondensable_partial_pressure_pa;
    const double suction_capacity = p.rated_extraction_mass_flow_kg_s *
        std::pow(std::max(0.0, pressure_ratio),
                 p.capacity_pressure_exponent);
    double motive_steam_pressure_pa = 0.0;
    double motive_multiplier = 1.0;
    if (p.technology ==
        CondenserAirRemovalTechnology::steam_jet_air_ejector) {
        const auto motive_steam = two_phase_fluid_endpoint_state(
            *p.motive_steam_in, candidate);
        motive_steam_pressure_pa = frozen_motive_steam_pressure_pa.value_or(
            motive_steam.pressure_pa);
        if (!std::isfinite(motive_steam_pressure_pa) ||
            motive_steam_pressure_pa <= 0.0) {
            throw std::invalid_argument(
                "condenser air-removal motive-steam pressure is outside its domain");
        }
        const double motive_pressure_ratio = std::max(
            0.0, motive_steam_pressure_pa /
                p.reference_motive_steam_pressure_pa);
        const double raw_motive_multiplier = std::pow(
            motive_pressure_ratio, p.motive_steam_pressure_exponent);
        motive_multiplier = std::clamp(
            raw_motive_multiplier,
            p.minimum_motive_steam_capacity_multiplier,
            p.maximum_motive_steam_capacity_multiplier);
    }
    const double raw_capacity = suction_capacity * motive_multiplier;
    const double capacity =
        std::min(p.maximum_extraction_mass_flow_kg_s, raw_capacity);
    const bool capacity_is_uncapped = raw_capacity > 0.0 &&
        raw_capacity < p.maximum_extraction_mass_flow_kg_s &&
        suction.noncondensable_partial_pressure_pa > 0.0;
    const double d_capacity_d_partial_pressure = capacity_is_uncapped
        ? raw_capacity * p.capacity_pressure_exponent /
            suction.noncondensable_partial_pressure_pa
        : 0.0;
    CondenserAirRemovalDeviceEvaluation value{
        .command = command,
        .suction_noncondensable_partial_pressure_pa =
            suction.noncondensable_partial_pressure_pa,
        .available_extraction_capacity_kg_s = capacity,
        .extraction_mass_flow_kg_s = extraction_mass_flow_kg_s,
        .capacity_residual_kg_s =
            extraction_mass_flow_kg_s - command * capacity,
        .motive_steam_pressure_pa = motive_steam_pressure_pa,
        .motive_steam_capacity_multiplier = motive_multiplier,
        .d_capacity_residual_d_steam_pressure =
            -command * d_capacity_d_partial_pressure *
            suction.d_partial_pressure_d_steam_pressure,
        .d_capacity_residual_d_hotwell_mass =
            -command * d_capacity_d_partial_pressure *
            suction.d_partial_pressure_d_hotwell_mass,
        .d_capacity_residual_d_noncondensable_mass =
            -command * d_capacity_d_partial_pressure *
            suction.d_partial_pressure_d_noncondensable_mass,
    };
    if (p.technology ==
        CondenserAirRemovalTechnology::steam_jet_air_ejector) {
        value.motive_steam_mass_flow_kg_s =
            command * p.rated_motive_steam_mass_flow_kg_s;
        const auto motive_steam = two_phase_fluid_endpoint_state(
            *p.motive_steam_in, candidate);
        value.motive_steam_specific_enthalpy_j_kg =
            motive_steam.vapor_enthalpy_j_kg;
        value.condensate_return_mass_flow_kg_s =
            value.motive_steam_mass_flow_kg_s;
        value.condensate_return_specific_enthalpy_j_kg =
            suction.saturated_liquid_enthalpy_j_kg;
        value.ejector_heat_rejection_w =
            value.motive_steam_mass_flow_kg_s *
            (value.motive_steam_specific_enthalpy_j_kg -
             value.condensate_return_specific_enthalpy_j_kg);
    } else {
        const double load_fraction = std::clamp(
            extraction_mass_flow_kg_s /
                p.rated_extraction_mass_flow_kg_s,
            0.0, 1.0);
        value.electrical_power_w = p.rated_electrical_power_w *
            (p.minimum_running_power_fraction * command +
             (1.0 - p.minimum_running_power_fraction) * load_fraction);
        value.seal_water_mass_flow_kg_s =
            command * p.rated_seal_water_mass_flow_kg_s;
    }
    return value;
}

CondenserAirRemovalDeviceEquationBlockDefinition::
    CondenserAirRemovalDeviceEquationBlockDefinition(
        IndependentCondenserAirRemovalDeviceParameters parameters)
    : parameters_(std::move(parameters)) {
    validate_parameters(parameters_);
    descriptor_.type_id = parameters_.component_type_id;
    descriptor_.variables = {{
        .id = "noncondensable_extraction_mass_flow_kg_s",
        .kind = solver::EquationVariableKind::algebraic,
        .nominal_scale = parameters_.rated_extraction_mass_flow_kg_s,
        .minimum = 0.0,
        .maximum = parameters_.maximum_extraction_mass_flow_kg_s,
        .snapshot_required = true,
        .unit = "kg/s",
    }};
    descriptor_.equation_count = 1U;
    descriptor_.equation_ids = {"extraction_capacity_characteristic"};
    descriptor_.inputs = {{
        .id = "running_command",
        .nominal_scale = 1.0,
        .minimum = 0.0,
        .maximum = 1.0,
        .default_value = parameters_.default_command,
        .unit = "1",
    }};
}

const solver::EquationBlockDescriptor&
CondenserAirRemovalDeviceEquationBlockDefinition::descriptor()
    const noexcept {
    return descriptor_;
}

void CondenserAirRemovalDeviceEquationBlockDefinition::append_sparsity(
    const solver::EquationBlockLocation location,
    const solver::DofLayout& layout,
    std::vector<solver::SparseEntry>& entries) const {
    const std::size_t condenser_first =
        parameters_.condenser_parameters.first_device_value;
    if (condenser_first + 5U >= location.device_value_begin ||
        parameters_.condenser_energy_equation >=
            location.device_value_begin ||
        parameters_.condenser_mass_equation >=
            location.device_value_begin ||
        parameters_.condenser_noncondensable_mass_equation >=
            location.device_value_begin ||
        parameters_.extraction_mass_flow_device_value !=
            location.device_value_begin) {
        throw std::out_of_range(
            "air-removal device must follow its condenser equation block");
    }
    entries.push_back({location.global_equation_begin,
                       layout.device_dof(condenser_first)});
    entries.push_back({location.global_equation_begin,
                       layout.device_dof(condenser_first + 1U)});
    entries.push_back({location.global_equation_begin,
                       layout.device_dof(condenser_first + 5U)});
    entries.push_back({location.global_equation_begin,
                       location.global_variable_begin});
    entries.push_back({
        layout.device_row(
            parameters_.condenser_noncondensable_mass_equation),
        location.global_variable_begin});
    entries.push_back({
        layout.device_row(parameters_.condenser_energy_equation),
        location.global_variable_begin});
    entries.push_back({
        layout.device_row(parameters_.condenser_energy_equation),
        layout.device_dof(condenser_first)});
    if (parameters_.technology ==
        CondenserAirRemovalTechnology::steam_jet_air_ejector) {
        entries.push_back({
            endpoint_rows(*parameters_.motive_steam_in, layout)[2U],
            endpoint_vapor_enthalpy_column(
                *parameters_.motive_steam_in, layout)});
    }
}

std::unique_ptr<solver::CompiledEquationBlock>
CondenserAirRemovalDeviceEquationBlockDefinition::compile(
    const solver::EquationBlockLocation location,
    const solver::CscPattern& pattern) const {
    return std::make_unique<CompiledCondenserAirRemovalDeviceBlock>(
        parameters_, descriptor_, location, pattern);
}

std::shared_ptr<const solver::EquationBlockDefinition>
make_condenser_air_removal_device_equation_block(
    IndependentCondenserAirRemovalDeviceParameters parameters) {
    return std::make_shared<
        CondenserAirRemovalDeviceEquationBlockDefinition>(
        std::move(parameters));
}

}  // namespace pts::devices
