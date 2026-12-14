#pragma once

#include "pts/devices/equipment_endpoints.hpp"
#include "pts/devices/two_phase_flow_connection.hpp"
#include "pts/solver/equation_block.hpp"

#include <array>
#include <memory>
#include <optional>
#include <span>
#include <string>
#include <vector>

namespace pts::devices {

struct SteamTurbineEfficiencyEvaluation {
    double efficiency{};
    double d_efficiency_d_speed_ratio{};
    double d_efficiency_d_mass_flow_ratio{};
};

// Empirical table in ACTUAL n/n_nominal and total mass flow/m_design.
// It is not a gas corrected-speed/flow map or a replacement for the pressure cone.
class SteamTurbineEfficiencyMap {
public:
    SteamTurbineEfficiencyMap(std::vector<double> speed_ratios,
        std::vector<double> mass_flow_ratios, std::vector<double> efficiencies);
    [[nodiscard]] SteamTurbineEfficiencyEvaluation evaluate(double speed_ratio,
        double mass_flow_ratio) const;
    [[nodiscard]] std::span<const double> speed_ratios() const noexcept { return speed_ratios_; }
    [[nodiscard]] std::span<const double> mass_flow_ratios() const noexcept { return mass_flow_ratios_; }
    [[nodiscard]] std::span<const double> efficiencies() const noexcept { return efficiencies_; }
private:
    std::vector<double> speed_ratios_, mass_flow_ratios_, efficiencies_;
    std::vector<double> inverse_speed_widths_, inverse_flow_widths_;
};

struct SteamTurbineStageGroupParameters {
    TwoPhaseFluidEndpoint inlet;
    TwoPhaseFluidEndpoint outlet;
    ShaftPowerEndpoint shaft;
    double design_inlet_pressure_pa{};
    double design_outlet_pressure_pa{};
    double design_inlet_temperature_k{};
    double design_mass_flow_kg_s{};
    double isentropic_efficiency{};
    double mechanical_efficiency{};
    double inlet_wet_steam_alarm_quality{0.99};
    double inlet_wet_steam_trip_quality{0.70};
    double minimum_exhaust_quality{0.50};
    double wetness_efficiency_loss_coefficient{1.0};
    double maximum_mass_flow_kg_s{};
    double maximum_torque_nm{};
    double nominal_speed_rad_s{};
    std::optional<SteamTurbineEfficiencyMap> efficiency_map;
    bool efficiency_includes_wetness{false};
    std::size_t mass_flow_device_value{};
    std::size_t torque_device_value{};
};

inline constexpr std::size_t steam_turbine_derivative_count = 8U;

struct SteamTurbineStageGroupEvaluation {
    double admission_fraction{};
    double mass_flow_kg_s{};
    double capacity_mass_flow_kg_s{};
    double transmitted_torque_nm{};
    double isentropic_enthalpy_drop_j_kg{};
    double actual_enthalpy_drop_j_kg{};
    double exhaust_enthalpy_j_kg{};
    double base_isentropic_efficiency{};
    double effective_isentropic_efficiency{};
    double wetness_efficiency_factor{};
    double inlet_vapor_mass_flow_kg_s{};
    double inlet_liquid_mass_flow_kg_s{};
    double inlet_vapor_enthalpy_flow_w{};
    double inlet_liquid_enthalpy_flow_w{};
    double outlet_vapor_enthalpy_flow_w{};
    double outlet_liquid_enthalpy_flow_w{};
    double outlet_vapor_mass_flow_kg_s{};
    double outlet_liquid_mass_flow_kg_s{};
    double fluid_power_w{};
    double shaft_power_w{};
    double mechanical_loss_w{};
    double mass_flow_residual_kg_s{};
    double power_residual_w{};
    double inlet_vapor_mass_fraction{};
    double outlet_vapor_mass_fraction{};
    bool inlet_wet_steam_alarm_active{};
    // Column order: inlet p, inlet void fraction, inlet vapor h,
    // inlet liquid h, outlet p, shaft speed, mass flow, transmitted torque.
    std::array<double, steam_turbine_derivative_count>
        d_mass_flow_residual{};
    std::array<double, steam_turbine_derivative_count> d_power_residual{};
    std::array<double, steam_turbine_derivative_count>
        d_inlet_vapor_mass_flow{};
    std::array<double, steam_turbine_derivative_count>
        d_inlet_liquid_mass_flow{};
    std::array<double, steam_turbine_derivative_count>
        d_inlet_vapor_enthalpy_flow{};
    std::array<double, steam_turbine_derivative_count>
        d_inlet_liquid_enthalpy_flow{};
    std::array<double, steam_turbine_derivative_count>
        d_outlet_vapor_enthalpy_flow{};
    std::array<double, steam_turbine_derivative_count>
        d_outlet_liquid_enthalpy_flow{};
    std::array<double, steam_turbine_derivative_count>
        d_outlet_vapor_mass_flow{};
    std::array<double, steam_turbine_derivative_count>
        d_outlet_liquid_mass_flow{};
};

[[nodiscard]] SteamTurbineStageGroupEvaluation
evaluate_steam_turbine_stage_group(
    const SteamTurbineStageGroupParameters& parameters,
    const core::ModelState& candidate,
    double admission_fraction);

class SteamTurbineStageGroupEquationBlockDefinition final
    : public solver::EquationBlockDefinition {
public:
    explicit SteamTurbineStageGroupEquationBlockDefinition(
        SteamTurbineStageGroupParameters parameters);

    [[nodiscard]] const solver::EquationBlockDescriptor& descriptor()
        const noexcept override;
    void append_sparsity(
        solver::EquationBlockLocation location,
        const solver::DofLayout& layout,
        std::vector<solver::SparseEntry>& entries) const override;
    [[nodiscard]] std::unique_ptr<solver::CompiledEquationBlock> compile(
        solver::EquationBlockLocation location,
        const solver::CscPattern& pattern) const override;

    [[nodiscard]] const SteamTurbineStageGroupParameters& parameters()
        const noexcept {
        return parameters_;
    }

private:
    SteamTurbineStageGroupParameters parameters_;
    solver::EquationBlockDescriptor descriptor_;
};

[[nodiscard]] std::shared_ptr<const solver::EquationBlockDefinition>
make_steam_turbine_stage_group_equation_block(
    SteamTurbineStageGroupParameters parameters);

}  // namespace pts::devices
