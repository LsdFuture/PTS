#pragma once

#include "pts/devices/two_phase_flow_connection.hpp"
#include "pts/solver/equation_block.hpp"

#include <array>
#include <memory>

namespace pts::devices {

struct MoistureSeparatorReheaterParameters {
    TwoPhaseFluidEndpoint wet_steam_in;
    TwoPhaseFluidEndpoint reheated_steam_out;
    TwoPhaseFluidEndpoint separator_drain_out;
    TwoPhaseFluidEndpoint heating_steam_in;
    TwoPhaseFluidEndpoint heating_drain_out;
    double design_main_steam_mass_flow_kg_s{};
    double design_main_steam_pressure_drop_pa{};
    double design_wet_steam_temperature_k{};
    double separation_efficiency{};
    double design_heating_steam_mass_flow_kg_s{};
    double design_heating_steam_pressure_drop_pa{};
    double design_heating_steam_temperature_k{};
    double reheat_effectiveness{};
    double minimum_wet_steam_inlet_quality{0.50};
    double minimum_reheated_steam_quality{0.98};
    double maximum_main_steam_mass_flow_kg_s{};
    double maximum_heating_steam_mass_flow_kg_s{};
    double maximum_reheated_steam_temperature_k{650.0};
    std::size_t main_inlet_mass_flow_device_value{};
    std::size_t separated_drain_mass_flow_device_value{};
    std::size_t reheated_outlet_mass_flow_device_value{};
    std::size_t heating_inlet_mass_flow_device_value{};
    std::size_t heating_drain_mass_flow_device_value{};
};

struct MoistureSeparatorReheaterEvaluation {
    double wet_steam_inlet_mass_flow_kg_s{};
    double wet_steam_inlet_vapor_mass_fraction{};
    double separated_drain_mass_flow_kg_s{};
    double separated_inlet_liquid_fraction{};
    double reheated_steam_mass_flow_kg_s{};
    double reheated_steam_enthalpy_j_kg{};
    double reheated_steam_temperature_k{};
    double reheated_steam_vapor_mass_fraction{};
    double heating_steam_mass_flow_kg_s{};
    double heating_steam_inlet_vapor_mass_fraction{};
    double heating_drain_mass_flow_kg_s{};
    double heating_drain_enthalpy_j_kg{};
    double heating_drain_vapor_mass_fraction{};
    double reheat_heat_transfer_w{};
    double main_steam_capacity_mass_flow_kg_s{};
    double heating_steam_capacity_mass_flow_kg_s{};
    double main_steam_capacity_residual_kg_s{};
    double separator_residual_kg_s{};
    double main_steam_mass_balance_residual_kg_s{};
    double heating_steam_capacity_residual_kg_s{};
    double heating_steam_mass_balance_residual_kg_s{};
    double total_mass_balance_residual_kg_s{};
    double total_energy_balance_residual_w{};
};

[[nodiscard]] MoistureSeparatorReheaterEvaluation
evaluate_moisture_separator_reheater(
    const MoistureSeparatorReheaterParameters& parameters,
    const core::ModelState& candidate);

class MoistureSeparatorReheaterEquationBlockDefinition final
    : public solver::EquationBlockDefinition {
public:
    explicit MoistureSeparatorReheaterEquationBlockDefinition(
        MoistureSeparatorReheaterParameters parameters);

    [[nodiscard]] const solver::EquationBlockDescriptor& descriptor()
        const noexcept override;
    void append_sparsity(
        solver::EquationBlockLocation location,
        const solver::DofLayout& layout,
        std::vector<solver::SparseEntry>& entries) const override;
    [[nodiscard]] std::unique_ptr<solver::CompiledEquationBlock> compile(
        solver::EquationBlockLocation location,
        const solver::CscPattern& pattern) const override;

    [[nodiscard]] const MoistureSeparatorReheaterParameters& parameters()
        const noexcept {
        return parameters_;
    }

private:
    MoistureSeparatorReheaterParameters parameters_;
    solver::EquationBlockDescriptor descriptor_;
};

[[nodiscard]] std::shared_ptr<const solver::EquationBlockDefinition>
make_moisture_separator_reheater_equation_block(
    MoistureSeparatorReheaterParameters parameters);

}  // namespace pts::devices
