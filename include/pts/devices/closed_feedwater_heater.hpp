#pragma once

#include "pts/devices/two_phase_flow_connection.hpp"
#include "pts/solver/equation_block.hpp"

#include <memory>

namespace pts::devices {

enum class ClosedFeedwaterHeaterModel {
    quasi_steady,
    dynamic_shell,
};

struct ClosedFeedwaterHeaterParameters {
    TwoPhaseFluidEndpoint extraction_steam_in;
    TwoPhaseFluidEndpoint drain_out;
    TwoPhaseFluidEndpoint feedwater_in;
    TwoPhaseFluidEndpoint feedwater_out;
    double design_extraction_steam_mass_flow_kg_s{};
    double design_feedwater_mass_flow_kg_s{};
    double design_steam_side_pressure_drop_pa{};
    double design_feedwater_pressure_drop_pa{};
    double design_extraction_steam_temperature_k{};
    double condensation_effectiveness{};
    double drain_subcooling_k{};
    double minimum_extraction_steam_quality{0.90};
    double maximum_drain_vapor_mass_fraction{0.05};
    double minimum_feedwater_liquid_mass_fraction{0.999};
    double minimum_terminal_temperature_difference_k{3.0};
    double maximum_feedwater_outlet_temperature_k{650.0};
    double maximum_extraction_steam_mass_flow_kg_s{};
    double maximum_feedwater_mass_flow_kg_s{};
    ClosedFeedwaterHeaterModel model{
        ClosedFeedwaterHeaterModel::quasi_steady};
    double shell_total_volume_m3{};
    double shell_cross_section_area_m2{};
    double minimum_drain_level_m{};
    double maximum_drain_level_m{};
    double nominal_drain_level_m{};
    double minimum_shell_pressure_pa{};
    double maximum_shell_pressure_pa{};
    double nominal_shell_pressure_pa{};
    double design_drain_mass_flow_kg_s{};
    double design_drain_pressure_drop_pa{};
    double maximum_drain_mass_flow_kg_s{};
    double default_drain_valve_opening{1.0};
    std::size_t extraction_steam_mass_flow_device_value{};
    std::size_t drain_mass_flow_device_value{};
    std::size_t feedwater_inlet_mass_flow_device_value{};
    std::size_t feedwater_outlet_mass_flow_device_value{};
};

struct ClosedFeedwaterHeaterEvaluation {
    double extraction_steam_mass_flow_kg_s{};
    double extraction_steam_vapor_mass_fraction{};
    double extraction_steam_temperature_k{};
    double drain_mass_flow_kg_s{};
    double drain_enthalpy_j_kg{};
    double drain_temperature_k{};
    double drain_vapor_mass_fraction{};
    double feedwater_inlet_mass_flow_kg_s{};
    double feedwater_outlet_mass_flow_kg_s{};
    double feedwater_inlet_enthalpy_j_kg{};
    double feedwater_outlet_enthalpy_j_kg{};
    double feedwater_inlet_temperature_k{};
    double feedwater_outlet_temperature_k{};
    double feedwater_outlet_liquid_mass_fraction{};
    double heat_transfer_w{};
    double terminal_temperature_difference_k{};
    double steam_capacity_mass_flow_kg_s{};
    double feedwater_capacity_mass_flow_kg_s{};
    double steam_capacity_residual_kg_s{};
    double steam_mass_balance_residual_kg_s{};
    double feedwater_capacity_residual_kg_s{};
    double feedwater_mass_balance_residual_kg_s{};
    double total_mass_balance_residual_kg_s{};
    double total_energy_balance_residual_w{};
    bool dynamic_shell_enabled{};
    double shell_pressure_pa{};
    double shell_saturation_temperature_k{};
    double drain_liquid_level_m{};
    double drain_liquid_level_fraction{};
    double shell_liquid_mass_kg{};
    double shell_vapor_mass_kg{};
    double shell_total_fluid_mass_kg{};
    double shell_total_internal_energy_j{};
    double shell_total_mass_storage_rate_kg_s{};
    double shell_total_energy_storage_rate_w{};
    double shell_liquid_enthalpy_j_kg{};
    double shell_vapor_enthalpy_j_kg{};
    double condensation_mass_flow_kg_s{};
    double drain_valve_opening{};
    double drain_capacity_mass_flow_kg_s{};
};

[[nodiscard]] ClosedFeedwaterHeaterEvaluation
evaluate_closed_feedwater_heater(
    const ClosedFeedwaterHeaterParameters& parameters,
    const core::ModelState& candidate);

[[nodiscard]] ClosedFeedwaterHeaterEvaluation
evaluate_closed_feedwater_heater(
    const ClosedFeedwaterHeaterParameters& parameters,
    const core::ModelState& previous,
    const core::ModelState& candidate,
    double step_s,
    double drain_valve_opening);

class ClosedFeedwaterHeaterEquationBlockDefinition final
    : public solver::EquationBlockDefinition {
public:
    explicit ClosedFeedwaterHeaterEquationBlockDefinition(
        ClosedFeedwaterHeaterParameters parameters);

    [[nodiscard]] const solver::EquationBlockDescriptor& descriptor()
        const noexcept override;
    void append_sparsity(
        solver::EquationBlockLocation location,
        const solver::DofLayout& layout,
        std::vector<solver::SparseEntry>& entries) const override;
    [[nodiscard]] std::unique_ptr<solver::CompiledEquationBlock> compile(
        solver::EquationBlockLocation location,
        const solver::CscPattern& pattern) const override;
    [[nodiscard]] double control_measurement(
        std::size_t measurement_index,
        const core::ModelState& committed) const override;

    [[nodiscard]] const ClosedFeedwaterHeaterParameters& parameters()
        const noexcept {
        return parameters_;
    }

private:
    ClosedFeedwaterHeaterParameters parameters_;
    solver::EquationBlockDescriptor descriptor_;
};

[[nodiscard]] std::shared_ptr<const solver::EquationBlockDefinition>
make_closed_feedwater_heater_equation_block(
    ClosedFeedwaterHeaterParameters parameters);

}  // namespace pts::devices
