#include "pts/devices/steam_turbine_stage_group.hpp"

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

constexpr std::size_t inlet_pressure = 0U;
constexpr std::size_t inlet_void_fraction = 1U;
constexpr std::size_t inlet_vapor_enthalpy = 2U;
constexpr std::size_t inlet_liquid_enthalpy = 3U;
constexpr std::size_t outlet_pressure = 4U;
constexpr std::size_t shaft_speed = 5U;
constexpr std::size_t mass_flow = 6U;
constexpr std::size_t torque = 7U;

void validate_endpoint(
    const TwoPhaseFluidEndpoint& endpoint,
    const solver::FluidPhaseCapability required_phase) {
    if (endpoint.component_id.empty() ||
        endpoint.fluid_medium != solver::FluidMedium::water_steam ||
        !solver::fluid_phase_is_supported(
            endpoint.fluid_phase_capability,
            required_phase)) {
        throw std::invalid_argument(
            "steam-turbine fluid endpoint is not phase-compatible water/steam");
    }
}

void validate_parameters(const SteamTurbineStageGroupParameters& parameters) {
    validate_endpoint(
        parameters.inlet, solver::FluidPhaseCapability::liquid_vapor);
    validate_endpoint(
        parameters.outlet, solver::FluidPhaseCapability::liquid_vapor);
    if (parameters.inlet.component_id == parameters.outlet.component_id &&
        parameters.inlet.port_id == parameters.outlet.port_id) {
        throw std::invalid_argument(
            "steam-turbine inlet and outlet may not be the same endpoint");
    }
    if (parameters.shaft.component_id.empty() ||
        parameters.shaft.port_id.empty() ||
        !std::isfinite(parameters.design_inlet_pressure_pa) ||
        !std::isfinite(parameters.design_outlet_pressure_pa) ||
        parameters.design_inlet_pressure_pa <=
            parameters.design_outlet_pressure_pa ||
        !std::isfinite(parameters.design_inlet_temperature_k) ||
        parameters.design_inlet_temperature_k <= 273.15 ||
        !std::isfinite(parameters.design_mass_flow_kg_s) ||
        parameters.design_mass_flow_kg_s <= 0.0 ||
        (!parameters.efficiency_map &&
         (!std::isfinite(parameters.isentropic_efficiency) ||
          parameters.isentropic_efficiency <= 0.0 ||
          parameters.isentropic_efficiency > 1.0)) ||
        !std::isfinite(parameters.mechanical_efficiency) ||
        parameters.mechanical_efficiency <= 0.0 ||
        parameters.mechanical_efficiency > 1.0 ||
        !std::isfinite(parameters.inlet_wet_steam_alarm_quality) ||
        !std::isfinite(parameters.inlet_wet_steam_trip_quality) ||
        parameters.inlet_wet_steam_trip_quality < 0.5 ||
        parameters.inlet_wet_steam_trip_quality > 1.0 ||
        parameters.inlet_wet_steam_alarm_quality <
            parameters.inlet_wet_steam_trip_quality ||
        parameters.inlet_wet_steam_alarm_quality > 1.0 ||
        !std::isfinite(parameters.minimum_exhaust_quality) ||
        parameters.minimum_exhaust_quality < 0.0 ||
        parameters.minimum_exhaust_quality > 1.0 ||
        !std::isfinite(parameters.wetness_efficiency_loss_coefficient) ||
        parameters.wetness_efficiency_loss_coefficient < 0.0 ||
        parameters.wetness_efficiency_loss_coefficient > 1.0 ||
        !std::isfinite(parameters.maximum_mass_flow_kg_s) ||
        parameters.maximum_mass_flow_kg_s < parameters.design_mass_flow_kg_s ||
        !std::isfinite(parameters.maximum_torque_nm) ||
        parameters.maximum_torque_nm <= 0.0 ||
        !std::isfinite(parameters.nominal_speed_rad_s) ||
        parameters.nominal_speed_rad_s <= 0.0 ||
        parameters.torque_device_value !=
            parameters.mass_flow_device_value + 1U) {
        throw std::invalid_argument(
            "steam-turbine stage-group parameters are outside their domain");
    }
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

std::size_t endpoint_state_column(
    const TwoPhaseFluidEndpoint& endpoint,
    const solver::DofLayout& layout,
    const solver::NodeVariable variable,
    const std::size_t device_value_offset) {
    return endpoint.kind == TwoPhaseFluidEndpointKind::network_node
        ? layout.node_dof(endpoint.node_index, variable)
        : layout.device_dof(
              endpoint.device_value_indices[device_value_offset]);
}

struct InletMixtureState {
    thermo::PhaseState vapor;
    thermo::PhaseState liquid;
    double vapor_mass_fraction{};
    double specific_enthalpy_j_kg{};
    std::array<double, steam_turbine_derivative_count>
        d_vapor_mass_fraction{};
    std::array<double, steam_turbine_derivative_count>
        d_specific_enthalpy{};
};

InletMixtureState evaluate_inlet_mixture(
    const core::NodeState& state,
    const thermo::PhasePropertyBackend& properties) {
    const thermo::PhaseState vapor = properties.evaluate({
        thermo::Phase::vapor, state.pressure_pa,
        state.vapor_enthalpy_j_kg});
    const thermo::PhaseState liquid = properties.evaluate({
        thermo::Phase::liquid, state.pressure_pa,
        state.liquid_enthalpy_j_kg});
    const double vapor_inventory =
        state.void_fraction * vapor.density_kg_m3;
    const double liquid_inventory =
        (1.0 - state.void_fraction) * liquid.density_kg_m3;
    const double total_inventory = vapor_inventory + liquid_inventory;
    if (!std::isfinite(total_inventory) || total_inventory <= 0.0) {
        throw std::out_of_range(
            "steam-turbine inlet phase inventory is invalid");
    }

    InletMixtureState result{
        .vapor = vapor,
        .liquid = liquid,
        .vapor_mass_fraction = vapor_inventory / total_inventory,
    };
    std::array<double, steam_turbine_derivative_count> d_vapor_inventory{};
    std::array<double, steam_turbine_derivative_count> d_liquid_inventory{};
    d_vapor_inventory[inlet_pressure] =
        state.void_fraction * vapor.d_density_d_pressure;
    d_liquid_inventory[inlet_pressure] =
        (1.0 - state.void_fraction) * liquid.d_density_d_pressure;
    d_vapor_inventory[inlet_void_fraction] = vapor.density_kg_m3;
    d_liquid_inventory[inlet_void_fraction] = -liquid.density_kg_m3;
    d_vapor_inventory[inlet_vapor_enthalpy] =
        state.void_fraction * vapor.d_density_d_enthalpy;
    d_liquid_inventory[inlet_liquid_enthalpy] =
        (1.0 - state.void_fraction) * liquid.d_density_d_enthalpy;
    for (const std::size_t index : {
             inlet_pressure, inlet_void_fraction, inlet_vapor_enthalpy,
             inlet_liquid_enthalpy}) {
        result.d_vapor_mass_fraction[index] =
            (d_vapor_inventory[index] * liquid_inventory -
             vapor_inventory * d_liquid_inventory[index]) /
            (total_inventory * total_inventory);
    }

    const double quality = result.vapor_mass_fraction;
    const double enthalpy_difference =
        state.vapor_enthalpy_j_kg - state.liquid_enthalpy_j_kg;
    result.specific_enthalpy_j_kg =
        quality * state.vapor_enthalpy_j_kg +
        (1.0 - quality) * state.liquid_enthalpy_j_kg;
    for (const std::size_t index : {
             inlet_pressure, inlet_void_fraction, inlet_vapor_enthalpy,
             inlet_liquid_enthalpy}) {
        result.d_specific_enthalpy[index] =
            result.d_vapor_mass_fraction[index] * enthalpy_difference;
    }
    result.d_specific_enthalpy[inlet_vapor_enthalpy] += quality;
    result.d_specific_enthalpy[inlet_liquid_enthalpy] += 1.0 - quality;
    return result;
}

class CompiledSteamTurbineStageGroupBlock final
    : public solver::CompiledEquationBlock {
public:
    CompiledSteamTurbineStageGroupBlock(
        SteamTurbineStageGroupParameters parameters,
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
                "steam-turbine algebraic coordinates are misaligned");
        }
        columns_ = {
            endpoint_pressure_column(parameters_.inlet, pattern.layout()),
            endpoint_state_column(
                parameters_.inlet, pattern.layout(),
                solver::NodeVariable::void_fraction, 1U),
            endpoint_state_column(
                parameters_.inlet, pattern.layout(),
                solver::NodeVariable::vapor_enthalpy, 2U),
            endpoint_state_column(
                parameters_.inlet, pattern.layout(),
                solver::NodeVariable::liquid_enthalpy, 3U),
            endpoint_pressure_column(parameters_.outlet, pattern.layout()),
            pattern.layout().device_dof(parameters_.shaft.speed_device_value),
            location_.global_variable_begin,
            location_.global_variable_begin + 1U,
        };
        for (const std::size_t index : {
                 inlet_pressure, inlet_void_fraction, inlet_vapor_enthalpy,
                 inlet_liquid_enthalpy, mass_flow}) {
            inlet_vapor_mass_slots_[index] = required_slot(
                pattern, inlet_rows_[0], columns_[index]);
            inlet_liquid_mass_slots_[index] = required_slot(
                pattern, inlet_rows_[1], columns_[index]);
            inlet_vapor_energy_slots_[index] = required_slot(
                pattern, inlet_rows_[2], columns_[index]);
            inlet_liquid_energy_slots_[index] = required_slot(
                pattern, inlet_rows_[3], columns_[index]);
        }
        for (const std::size_t index : {
                 inlet_pressure, inlet_void_fraction, inlet_vapor_enthalpy,
                 inlet_liquid_enthalpy, outlet_pressure, shaft_speed, mass_flow}) {
            if (index == shaft_speed && !parameters_.efficiency_map) continue;
            outlet_energy_slots_[index] = required_slot(
                pattern, outlet_rows_[2], columns_[index]);
            outlet_liquid_energy_slots_[index] = required_slot(
                pattern, outlet_rows_[3], columns_[index]);
            outlet_vapor_mass_slots_[index] = required_slot(
                pattern, outlet_rows_[0], columns_[index]);
            outlet_liquid_mass_slots_[index] = required_slot(
                pattern, outlet_rows_[1], columns_[index]);
        }
        shaft_torque_slot_ = required_slot(
            pattern, shaft_row_, columns_[torque]);
        for (const std::size_t index : {
                 inlet_pressure, inlet_vapor_enthalpy,
                 outlet_pressure, mass_flow}) {
            flow_slots_[index] = required_slot(
                pattern, location_.global_equation_begin, columns_[index]);
        }
        for (std::size_t index = 0U; index < columns_.size(); ++index) {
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
            inputs.size() != 1U) {
            throw std::invalid_argument(
                "steam-turbine initial shape is invalid");
        }
        inputs[0] = 1.0;
    }

    [[nodiscard]] bool input_is_valid(
        const std::size_t input,
        const double value) const noexcept override {
        return input == 0U && std::isfinite(value) &&
            value >= 0.0 && value <= 1.0;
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
                "steam-turbine scale context is invalid");
        }
        row_scales[location_.global_equation_begin] =
            parameters_.maximum_mass_flow_kg_s;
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
        if (context.inputs.size() != 1U) {
            throw std::invalid_argument(
                "steam-turbine stage group requires one admission input");
        }
        const SteamTurbineStageGroupEvaluation value =
            evaluate_steam_turbine_stage_group(
                parameters_, context.candidate, context.inputs[0]);
        system.add_residual(
            inlet_rows_[0], value.inlet_vapor_mass_flow_kg_s);
        system.add_residual(
            inlet_rows_[1], value.inlet_liquid_mass_flow_kg_s);
        system.add_residual(
            outlet_rows_[0], -value.outlet_vapor_mass_flow_kg_s);
        system.add_residual(
            outlet_rows_[1], -value.outlet_liquid_mass_flow_kg_s);
        for (const std::size_t index : {
                 inlet_pressure, inlet_void_fraction, inlet_vapor_enthalpy,
                 inlet_liquid_enthalpy, mass_flow}) {
            system.add_jacobian(
                inlet_vapor_mass_slots_[index],
                value.d_inlet_vapor_mass_flow[index]);
            system.add_jacobian(
                inlet_liquid_mass_slots_[index],
                value.d_inlet_liquid_mass_flow[index]);
        }
        for (const std::size_t index : {
                 inlet_pressure, inlet_void_fraction, inlet_vapor_enthalpy,
                 inlet_liquid_enthalpy, outlet_pressure, shaft_speed, mass_flow}) {
            if (index == shaft_speed && !parameters_.efficiency_map) continue;
            system.add_jacobian(
                outlet_vapor_mass_slots_[index],
                -value.d_outlet_vapor_mass_flow[index]);
            system.add_jacobian(
                outlet_liquid_mass_slots_[index],
                -value.d_outlet_liquid_mass_flow[index]);
        }

        system.add_residual(
            inlet_rows_[2], value.inlet_vapor_enthalpy_flow_w);
        system.add_residual(
            inlet_rows_[3], value.inlet_liquid_enthalpy_flow_w);
        system.add_residual(
            outlet_rows_[2], -value.outlet_vapor_enthalpy_flow_w);
        system.add_residual(
            outlet_rows_[3], -value.outlet_liquid_enthalpy_flow_w);
        for (const std::size_t index : {
                 inlet_pressure, inlet_void_fraction, inlet_vapor_enthalpy,
                 inlet_liquid_enthalpy, mass_flow}) {
            system.add_jacobian(
                inlet_vapor_energy_slots_[index],
                value.d_inlet_vapor_enthalpy_flow[index]);
            system.add_jacobian(
                inlet_liquid_energy_slots_[index],
                value.d_inlet_liquid_enthalpy_flow[index]);
        }
        for (const std::size_t index : {
                 inlet_pressure, inlet_void_fraction, inlet_vapor_enthalpy,
                 inlet_liquid_enthalpy, outlet_pressure, shaft_speed, mass_flow}) {
            if (index == shaft_speed && !parameters_.efficiency_map) continue;
            system.add_jacobian(
                outlet_energy_slots_[index],
                -value.d_outlet_vapor_enthalpy_flow[index]);
            system.add_jacobian(
                outlet_liquid_energy_slots_[index],
                -value.d_outlet_liquid_enthalpy_flow[index]);
        }

        system.add_residual(shaft_row_, -value.transmitted_torque_nm);
        system.add_jacobian(shaft_torque_slot_, -1.0);
        system.add_residual(
            location_.global_equation_begin,
            value.mass_flow_residual_kg_s);
        for (const std::size_t index : {
                 inlet_pressure, inlet_vapor_enthalpy,
                 outlet_pressure, mass_flow}) {
            system.add_jacobian(
                flow_slots_[index], value.d_mass_flow_residual[index]);
        }
        system.add_residual(
            location_.global_equation_begin + 1U, value.power_residual_w);
        for (std::size_t index = 0U; index < columns_.size(); ++index) {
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
        if (!std::isfinite(flow) || flow < 0.0 ||
            flow > parameters_.maximum_mass_flow_kg_s ||
            !std::isfinite(transmitted_torque) ||
            transmitted_torque < 0.0 ||
            transmitted_torque > parameters_.maximum_torque_nm ||
            !std::isfinite(speed) || speed < 0.0) {
            return false;
        }
        if (flow <= 0.1 && transmitted_torque <= 100.0) {
            return true;
        }
        if (speed == 0.0) {
            return false;
        }
        try {
            const core::NodeState inlet = two_phase_fluid_endpoint_state(
                parameters_.inlet, candidate);
            const core::NodeState outlet = two_phase_fluid_endpoint_state(
                parameters_.outlet, candidate);
            static_cast<void>(evaluate_steam_turbine_stage_group(
                parameters_, candidate, 1.0));
            return inlet.pressure_pa > outlet.pressure_pa &&
                evaluate_inlet_mixture(inlet, *properties_).
                        vapor_mass_fraction >=
                    parameters_.inlet_wet_steam_trip_quality;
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
                "steam-turbine sparse entry was not declared");
        }
        return *slot;
    }

    SteamTurbineStageGroupParameters parameters_;
    solver::EquationBlockDescriptor descriptor_;
    solver::EquationBlockLocation location_;
    std::array<std::size_t, 4> inlet_rows_{};
    std::array<std::size_t, 4> outlet_rows_{};
    std::size_t shaft_row_{};
    std::array<std::size_t, steam_turbine_derivative_count> columns_{};
    std::array<std::size_t, steam_turbine_derivative_count>
        inlet_vapor_mass_slots_{};
    std::array<std::size_t, steam_turbine_derivative_count>
        inlet_liquid_mass_slots_{};
    std::array<std::size_t, steam_turbine_derivative_count>
        inlet_vapor_energy_slots_{};
    std::array<std::size_t, steam_turbine_derivative_count>
        inlet_liquid_energy_slots_{};
    std::array<std::size_t, steam_turbine_derivative_count>
        outlet_energy_slots_{};
    std::array<std::size_t, steam_turbine_derivative_count>
        outlet_liquid_energy_slots_{};
    std::array<std::size_t, steam_turbine_derivative_count>
        outlet_vapor_mass_slots_{};
    std::array<std::size_t, steam_turbine_derivative_count>
        outlet_liquid_mass_slots_{};
    std::size_t shaft_torque_slot_{};
    std::array<std::size_t, steam_turbine_derivative_count> flow_slots_{};
    std::array<std::size_t, steam_turbine_derivative_count> power_slots_{};
    std::shared_ptr<const thermo::PhasePropertyBackend> properties_;
};

}  // namespace

SteamTurbineEfficiencyMap::SteamTurbineEfficiencyMap(
    std::vector<double> speed_ratios, std::vector<double> mass_flow_ratios,
    std::vector<double> efficiencies)
    : speed_ratios_(std::move(speed_ratios)), mass_flow_ratios_(std::move(mass_flow_ratios)),
      efficiencies_(std::move(efficiencies)) {
    const auto prepare = [](const std::vector<double>& axis, const bool zero_allowed,
                            const std::size_t maximum, std::vector<double>& inverse) {
        if (axis.size() < 2U || axis.size() > maximum) throw std::invalid_argument(
            "steam-turbine efficiency map axis count is invalid");
        for (std::size_t i = 0; i < axis.size(); ++i) {
            if (!std::isfinite(axis[i]) || (zero_allowed ? axis[i] < 0.0 : axis[i] <= 0.0) ||
                (i > 0U && axis[i] <= axis[i-1U])) throw std::invalid_argument(
                    "steam-turbine efficiency map axes must be finite and strictly increasing (speed > 0, flow >= 0)");
            if (i > 0U) inverse.push_back(1.0 / (axis[i] - axis[i-1U]));
        }
    };
    prepare(speed_ratios_, false, 100U, inverse_speed_widths_);
    prepare(mass_flow_ratios_, true, 10000U, inverse_flow_widths_);
    if (efficiencies_.size() != speed_ratios_.size() * mass_flow_ratios_.size())
        throw std::invalid_argument("steam-turbine efficiency map must contain speed_count * flow_count values");
    for (const double eta : efficiencies_) if (!std::isfinite(eta) || eta <= 0.0 || eta > 1.0)
        throw std::invalid_argument("steam-turbine efficiency map values must be in (0,1]");
}

SteamTurbineEfficiencyEvaluation SteamTurbineEfficiencyMap::evaluate(
    const double speed_ratio, const double flow_ratio) const {
    if (!std::isfinite(speed_ratio) || !std::isfinite(flow_ratio) ||
        speed_ratio < speed_ratios_.front() || speed_ratio > speed_ratios_.back() ||
        flow_ratio < mass_flow_ratios_.front() || flow_ratio > mass_flow_ratios_.back())
        throw std::out_of_range("steam-turbine speed or mass flow is outside the efficiency map; extrapolation is forbidden");
    const auto cell = [](const std::vector<double>& axis, const double value) {
        const auto upper = std::upper_bound(axis.begin(), axis.end(), value);
        return upper == axis.end() ? axis.size()-2U : static_cast<std::size_t>(upper-axis.begin()-1);
    };
    const auto i = cell(speed_ratios_,speed_ratio), j = cell(mass_flow_ratios_,flow_ratio);
    const double dx = inverse_speed_widths_[i], dy = inverse_flow_widths_[j];
    const double x = (speed_ratio-speed_ratios_[i])*dx, y = (flow_ratio-mass_flow_ratios_[j])*dy;
    const auto at = [&](const std::size_t row, const std::size_t column) { return efficiencies_[row*mass_flow_ratios_.size()+column]; };
    const double a=at(i,j), b=at(i,j+1U), c=at(i+1U,j), d=at(i+1U,j+1U);
    return {.efficiency=(1-x)*((1-y)*a+y*b)+x*((1-y)*c+y*d),
        .d_efficiency_d_speed_ratio=((1-y)*(c-a)+y*(d-b))*dx,
        .d_efficiency_d_mass_flow_ratio=((1-x)*(b-a)+x*(d-c))*dy};
}

SteamTurbineStageGroupEvaluation evaluate_steam_turbine_stage_group(
    const SteamTurbineStageGroupParameters& parameters,
    const core::ModelState& candidate,
    const double admission_fraction) {
    validate_parameters(parameters);
    if (!std::isfinite(admission_fraction) || admission_fraction < 0.0 ||
        admission_fraction > 1.0 ||
        candidate.device_values.size() <= parameters.torque_device_value ||
        candidate.device_values.size() <= parameters.shaft.speed_device_value) {
        throw std::invalid_argument(
            "steam-turbine state or admission is invalid");
    }
    const double flow =
        candidate.device_values[parameters.mass_flow_device_value];
    const double transmitted_torque =
        candidate.device_values[parameters.torque_device_value];
    const double speed =
        candidate.device_values[parameters.shaft.speed_device_value];
    if (admission_fraction == 0.0) {
        SteamTurbineStageGroupEvaluation stopped{
            .admission_fraction = 0.0,
            .mass_flow_kg_s = flow,
            .transmitted_torque_nm = transmitted_torque,
            .base_isentropic_efficiency = parameters.efficiency_map ? 0.0 : parameters.isentropic_efficiency,
            .shaft_power_w = transmitted_torque * speed,
            .mass_flow_residual_kg_s = flow,
            .power_residual_w =
                transmitted_torque * parameters.nominal_speed_rad_s,
        };
        stopped.d_mass_flow_residual[mass_flow] = 1.0;
        stopped.d_power_residual[torque] = parameters.nominal_speed_rad_s;
        return stopped;
    }
    const core::NodeState inlet =
        two_phase_fluid_endpoint_state(parameters.inlet, candidate);
    const core::NodeState outlet =
        two_phase_fluid_endpoint_state(parameters.outlet, candidate);
    if (!(inlet.pressure_pa > outlet.pressure_pa)) {
        throw std::out_of_range(
            "steam-turbine requires forward positive-pressure expansion");
    }
    const auto properties = parameters.inlet.phase_property_backend != nullptr
        ? parameters.inlet.phase_property_backend
        : thermo::default_water_steam_phase_property_backend();
    const InletMixtureState inlet_mixture =
        evaluate_inlet_mixture(inlet, *properties);
    const double inlet_quality = inlet_mixture.vapor_mass_fraction;
    if (inlet_quality < parameters.inlet_wet_steam_trip_quality) {
        throw std::out_of_range(
            "steam-turbine inlet quality is below the configured trip limit");
    }
    const thermo::PhaseState& inlet_vapor = inlet_mixture.vapor;
    const double pressure_cone =
        inlet.pressure_pa * inlet.pressure_pa -
        outlet.pressure_pa * outlet.pressure_pa;
    const double design_pressure_cone =
        parameters.design_inlet_pressure_pa *
            parameters.design_inlet_pressure_pa -
        parameters.design_outlet_pressure_pa *
            parameters.design_outlet_pressure_pa;
    const double capacity = admission_fraction * parameters.design_mass_flow_kg_s *
        std::sqrt(
            pressure_cone / design_pressure_cone *
            parameters.design_inlet_temperature_k /
            inlet_vapor.temperature_k);
    const thermo::VaporIsentropicExpansion expansion =
        properties->evaluate_steam_isentropic_expansion(
            inlet.pressure_pa, inlet_mixture.specific_enthalpy_j_kg,
            outlet.pressure_pa);
    const SteamTurbineEfficiencyEvaluation efficiency = parameters.efficiency_map
        ? parameters.efficiency_map->evaluate(speed / parameters.nominal_speed_rad_s,
              flow / parameters.design_mass_flow_kg_s)
        : SteamTurbineEfficiencyEvaluation{.efficiency=parameters.isentropic_efficiency};
    const double wetness_coefficient = parameters.efficiency_includes_wetness
        ? 0.0 : parameters.wetness_efficiency_loss_coefficient;
    const double wetness_efficiency_factor = 1.0 - wetness_coefficient * (1.0 - inlet_quality);
    const double effective_isentropic_efficiency =
        efficiency.efficiency * wetness_efficiency_factor;
    const double actual_drop =
        effective_isentropic_efficiency * expansion.enthalpy_drop_j_kg;
    const double exhaust_enthalpy =
        inlet_mixture.specific_enthalpy_j_kg - actual_drop;
    const auto outlet_saturation =
        properties->evaluate_saturation(outlet.pressure_pa);
    if (exhaust_enthalpy <= outlet_saturation.liquid_enthalpy_j_kg) {
        throw std::out_of_range(
            "steam-turbine exhaust enthalpy is at or below saturated liquid");
    }
    const double latent_enthalpy =
        outlet_saturation.vapor_enthalpy_j_kg -
        outlet_saturation.liquid_enthalpy_j_kg;
    const bool wet_exhaust =
        exhaust_enthalpy < outlet_saturation.vapor_enthalpy_j_kg;
    const double exhaust_quality = wet_exhaust
        ? (exhaust_enthalpy - outlet_saturation.liquid_enthalpy_j_kg) /
            latent_enthalpy
        : 1.0;
    if (exhaust_quality < parameters.minimum_exhaust_quality) {
        throw std::out_of_range(
            "steam-turbine exhaust quality is below the configured limit");
    }
    if (!wet_exhaust) {
        static_cast<void>(properties->evaluate({
            thermo::Phase::vapor, outlet.pressure_pa, exhaust_enthalpy}));
    }

    const double fluid_power = flow * actual_drop;
    const double shaft_power = transmitted_torque * speed;
    const double mechanical_loss =
        (1.0 - parameters.mechanical_efficiency) * fluid_power;

    SteamTurbineStageGroupEvaluation result{
        .admission_fraction = admission_fraction,
        .mass_flow_kg_s = flow,
        .capacity_mass_flow_kg_s = capacity,
        .transmitted_torque_nm = transmitted_torque,
        .isentropic_enthalpy_drop_j_kg = expansion.enthalpy_drop_j_kg,
        .actual_enthalpy_drop_j_kg = actual_drop,
        .exhaust_enthalpy_j_kg = exhaust_enthalpy,
        .base_isentropic_efficiency = efficiency.efficiency,
        .effective_isentropic_efficiency =
            effective_isentropic_efficiency,
        .wetness_efficiency_factor = wetness_efficiency_factor,
        .inlet_vapor_mass_flow_kg_s = flow * inlet_quality,
        .inlet_liquid_mass_flow_kg_s = flow * (1.0 - inlet_quality),
        .inlet_vapor_enthalpy_flow_w =
            flow * inlet_quality * inlet.vapor_enthalpy_j_kg,
        .inlet_liquid_enthalpy_flow_w =
            flow * (1.0 - inlet_quality) *
                inlet.liquid_enthalpy_j_kg,
        .outlet_vapor_enthalpy_flow_w = flow *
            (wet_exhaust
                ? exhaust_quality * outlet_saturation.vapor_enthalpy_j_kg
                : exhaust_enthalpy),
        .outlet_liquid_enthalpy_flow_w = wet_exhaust
            ? flow * (1.0 - exhaust_quality) *
                outlet_saturation.liquid_enthalpy_j_kg
            : 0.0,
        .outlet_vapor_mass_flow_kg_s = flow * exhaust_quality,
        .outlet_liquid_mass_flow_kg_s = flow * (1.0 - exhaust_quality),
        .fluid_power_w = fluid_power,
        .shaft_power_w = shaft_power,
        .mechanical_loss_w = mechanical_loss,
        .mass_flow_residual_kg_s = flow - capacity,
        .power_residual_w = shaft_power -
            parameters.mechanical_efficiency * fluid_power,
        .inlet_vapor_mass_fraction = inlet_quality,
        .outlet_vapor_mass_fraction = exhaust_quality,
        .inlet_wet_steam_alarm_active =
            inlet_quality <
                parameters.inlet_wet_steam_alarm_quality,
    };
    const double d_capacity_d_inlet_pressure = capacity *
        (inlet.pressure_pa / pressure_cone -
         0.5 * inlet_vapor.d_temperature_d_pressure /
             inlet_vapor.temperature_k);
    const double d_capacity_d_inlet_enthalpy = -0.5 * capacity *
        inlet_vapor.d_temperature_d_enthalpy /
        inlet_vapor.temperature_k;
    const double d_capacity_d_outlet_pressure =
        -capacity * outlet.pressure_pa / pressure_cone;
    result.d_mass_flow_residual[inlet_pressure] =
        -d_capacity_d_inlet_pressure;
    result.d_mass_flow_residual[inlet_vapor_enthalpy] =
        -d_capacity_d_inlet_enthalpy;
    result.d_mass_flow_residual[outlet_pressure] =
        -d_capacity_d_outlet_pressure;
    result.d_mass_flow_residual[mass_flow] = 1.0;

    for (const std::size_t index : {
             inlet_pressure, inlet_void_fraction, inlet_vapor_enthalpy,
             inlet_liquid_enthalpy}) {
        const double d_quality =
            inlet_mixture.d_vapor_mass_fraction[index];
        result.d_inlet_vapor_mass_flow[index] = flow * d_quality;
        result.d_inlet_liquid_mass_flow[index] = -flow * d_quality;
        result.d_inlet_vapor_enthalpy_flow[index] =
            flow * d_quality * inlet.vapor_enthalpy_j_kg;
        result.d_inlet_liquid_enthalpy_flow[index] =
            -flow * d_quality * inlet.liquid_enthalpy_j_kg;
    }
    result.d_inlet_vapor_enthalpy_flow[inlet_vapor_enthalpy] +=
        flow * inlet_quality;
    result.d_inlet_liquid_enthalpy_flow[inlet_liquid_enthalpy] +=
        flow * (1.0 - inlet_quality);
    result.d_inlet_vapor_mass_flow[mass_flow] = inlet_quality;
    result.d_inlet_liquid_mass_flow[mass_flow] = 1.0 - inlet_quality;
    result.d_inlet_vapor_enthalpy_flow[mass_flow] =
        inlet_quality * inlet.vapor_enthalpy_j_kg;
    result.d_inlet_liquid_enthalpy_flow[mass_flow] =
        (1.0 - inlet_quality) * inlet.liquid_enthalpy_j_kg;

    std::array<double, steam_turbine_derivative_count> d_expansion{};
    d_expansion[inlet_pressure] =
        expansion.d_enthalpy_drop_d_inlet_pressure +
        expansion.d_enthalpy_drop_d_inlet_enthalpy *
            inlet_mixture.d_specific_enthalpy[inlet_pressure];
    for (const std::size_t index : {
             inlet_void_fraction, inlet_vapor_enthalpy,
             inlet_liquid_enthalpy}) {
        d_expansion[index] =
            expansion.d_enthalpy_drop_d_inlet_enthalpy *
            inlet_mixture.d_specific_enthalpy[index];
    }
    d_expansion[outlet_pressure] =
        expansion.d_enthalpy_drop_d_outlet_pressure;

    std::array<double, steam_turbine_derivative_count>
        d_actual_enthalpy_drop{};
    std::array<double, steam_turbine_derivative_count>
        d_exhaust_enthalpy{};
    for (const std::size_t index : {
             inlet_pressure, inlet_void_fraction, inlet_vapor_enthalpy,
             inlet_liquid_enthalpy, outlet_pressure, shaft_speed, mass_flow}) {
        const double d_base_efficiency = index == shaft_speed
            ? efficiency.d_efficiency_d_speed_ratio / parameters.nominal_speed_rad_s
            : index == mass_flow ? efficiency.d_efficiency_d_mass_flow_ratio / parameters.design_mass_flow_kg_s : 0.0;
        const double d_effective_efficiency =
            efficiency.efficiency * wetness_coefficient * inlet_mixture.d_vapor_mass_fraction[index] +
            wetness_efficiency_factor * d_base_efficiency;
        d_actual_enthalpy_drop[index] =
            effective_isentropic_efficiency * d_expansion[index] +
            expansion.enthalpy_drop_j_kg * d_effective_efficiency;
        d_exhaust_enthalpy[index] =
            inlet_mixture.d_specific_enthalpy[index] -
            d_actual_enthalpy_drop[index];
    }
    if (wet_exhaust) {
        std::array<double, steam_turbine_derivative_count> d_quality{};
        for (const std::size_t index : {
                 inlet_pressure, inlet_void_fraction, inlet_vapor_enthalpy,
                 inlet_liquid_enthalpy, outlet_pressure, shaft_speed, mass_flow}) {
            d_quality[index] =
                d_exhaust_enthalpy[index] / latent_enthalpy;
        }
        d_quality[outlet_pressure] -=
            (outlet_saturation.d_liquid_enthalpy_d_pressure +
             exhaust_quality *
                (outlet_saturation.d_vapor_enthalpy_d_pressure -
                 outlet_saturation.d_liquid_enthalpy_d_pressure)) /
            latent_enthalpy;
        for (const std::size_t index : {
                 inlet_pressure, inlet_void_fraction, inlet_vapor_enthalpy,
                 inlet_liquid_enthalpy, outlet_pressure, shaft_speed, mass_flow}) {
            result.d_outlet_vapor_mass_flow[index] =
                flow * d_quality[index];
            result.d_outlet_liquid_mass_flow[index] =
                -flow * d_quality[index];
            result.d_outlet_vapor_enthalpy_flow[index] =
                flow * d_quality[index] *
                    outlet_saturation.vapor_enthalpy_j_kg;
            result.d_outlet_liquid_enthalpy_flow[index] =
                -flow * d_quality[index] *
                    outlet_saturation.liquid_enthalpy_j_kg;
        }
        result.d_outlet_vapor_enthalpy_flow[outlet_pressure] +=
            flow * exhaust_quality *
                outlet_saturation.d_vapor_enthalpy_d_pressure;
        result.d_outlet_liquid_enthalpy_flow[outlet_pressure] +=
            flow * (1.0 - exhaust_quality) *
                outlet_saturation.d_liquid_enthalpy_d_pressure;
        result.d_outlet_vapor_mass_flow[mass_flow] += exhaust_quality;
        result.d_outlet_liquid_mass_flow[mass_flow] +=
            1.0 - exhaust_quality;
        result.d_outlet_vapor_enthalpy_flow[mass_flow] +=
            exhaust_quality * outlet_saturation.vapor_enthalpy_j_kg;
        result.d_outlet_liquid_enthalpy_flow[mass_flow] +=
            (1.0 - exhaust_quality) *
                outlet_saturation.liquid_enthalpy_j_kg;
    } else {
        result.d_outlet_vapor_mass_flow[mass_flow] = 1.0;
        for (const std::size_t index : {
                 inlet_pressure, inlet_void_fraction, inlet_vapor_enthalpy,
                 inlet_liquid_enthalpy, outlet_pressure, shaft_speed, mass_flow}) {
            result.d_outlet_vapor_enthalpy_flow[index] =
                flow * d_exhaust_enthalpy[index];
        }
        result.d_outlet_vapor_enthalpy_flow[mass_flow] += exhaust_enthalpy;
    }

    for (const std::size_t index : {
             inlet_pressure, inlet_void_fraction, inlet_vapor_enthalpy,
             inlet_liquid_enthalpy, outlet_pressure, shaft_speed, mass_flow}) {
        result.d_power_residual[index] =
            -parameters.mechanical_efficiency * flow *
                d_actual_enthalpy_drop[index];
    }
    result.d_power_residual[shaft_speed] += transmitted_torque;
    result.d_power_residual[mass_flow] +=
        -parameters.mechanical_efficiency * actual_drop;
    result.d_power_residual[torque] = speed;
    return result;
}

SteamTurbineStageGroupEquationBlockDefinition::
    SteamTurbineStageGroupEquationBlockDefinition(
        SteamTurbineStageGroupParameters parameters)
    : parameters_(std::move(parameters)),
      descriptor_{
          .type_id = "steam_turbine_stage_group_v1",
          .variables = {
              {.id = "mass_flow_kg_s",
               .kind = solver::EquationVariableKind::algebraic,
               .nominal_scale = parameters_.design_mass_flow_kg_s,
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
          .inputs = {{
              .id = "admission_fraction",
              .nominal_scale = 1.0,
              .minimum = 0.0,
              .maximum = 1.0,
              .unit = "1",
          }},
      } {
    validate_parameters(parameters_);
    descriptor_.equation_ids = {
        "admission_capacity_mass_flow",
        "shaft_power_balance",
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
    descriptor_.internal_solve_partition = std::move(partition);
}

const solver::EquationBlockDescriptor&
SteamTurbineStageGroupEquationBlockDefinition::descriptor() const noexcept {
    return descriptor_;
}

void SteamTurbineStageGroupEquationBlockDefinition::append_sparsity(
    const solver::EquationBlockLocation location,
    const solver::DofLayout& layout,
    std::vector<solver::SparseEntry>& entries) const {
    const auto inlet_rows = endpoint_rows(parameters_.inlet, layout);
    const auto outlet_rows = endpoint_rows(parameters_.outlet, layout);
    const std::array<std::size_t, steam_turbine_derivative_count> columns{
        endpoint_pressure_column(parameters_.inlet, layout),
        endpoint_state_column(
            parameters_.inlet, layout,
            solver::NodeVariable::void_fraction, 1U),
        endpoint_state_column(
            parameters_.inlet, layout,
            solver::NodeVariable::vapor_enthalpy, 2U),
        endpoint_state_column(
            parameters_.inlet, layout,
            solver::NodeVariable::liquid_enthalpy, 3U),
        endpoint_pressure_column(parameters_.outlet, layout),
        layout.device_dof(parameters_.shaft.speed_device_value),
        location.global_variable_begin,
        location.global_variable_begin + 1U,
    };
    for (const std::size_t index : {
             inlet_pressure, inlet_void_fraction, inlet_vapor_enthalpy,
             inlet_liquid_enthalpy, mass_flow}) {
        entries.push_back({inlet_rows[0], columns[index]});
        entries.push_back({inlet_rows[1], columns[index]});
        entries.push_back({inlet_rows[2], columns[index]});
        entries.push_back({inlet_rows[3], columns[index]});
    }
    for (const std::size_t index : {
             inlet_pressure, inlet_void_fraction, inlet_vapor_enthalpy,
             inlet_liquid_enthalpy, outlet_pressure, shaft_speed, mass_flow}) {
        if (index == shaft_speed && !parameters_.efficiency_map) continue;
        entries.push_back({outlet_rows[0], columns[index]});
        entries.push_back({outlet_rows[1], columns[index]});
        entries.push_back({outlet_rows[2], columns[index]});
        entries.push_back({outlet_rows[3], columns[index]});
    }
    entries.push_back({
        layout.device_row(parameters_.shaft.torque_equation), columns[torque]});
    for (const std::size_t index : {
             inlet_pressure, inlet_vapor_enthalpy,
             outlet_pressure, mass_flow}) {
        entries.push_back({location.global_equation_begin, columns[index]});
    }
    for (const std::size_t column : columns) {
        entries.push_back({location.global_equation_begin + 1U, column});
    }
}

std::unique_ptr<solver::CompiledEquationBlock>
SteamTurbineStageGroupEquationBlockDefinition::compile(
    const solver::EquationBlockLocation location,
    const solver::CscPattern& pattern) const {
    return std::make_unique<CompiledSteamTurbineStageGroupBlock>(
        parameters_, descriptor_, location, pattern);
}

std::shared_ptr<const solver::EquationBlockDefinition>
make_steam_turbine_stage_group_equation_block(
    SteamTurbineStageGroupParameters parameters) {
    return std::make_shared<SteamTurbineStageGroupEquationBlockDefinition>(
        std::move(parameters));
}

}  // namespace pts::devices
