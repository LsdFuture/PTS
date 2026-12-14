#pragma once

#include "pts/devices/heat_transfer_surface.hpp"
#include "pts/devices/two_phase_flow_connection.hpp"
#include "pts/physics/phase_change_heat_transfer.hpp"
#include "pts/solver/equation_block.hpp"

#include <array>
#include <memory>
#include <optional>

namespace pts::devices {

inline constexpr std::size_t maximum_steam_generator_primary_segments = 8U;
inline constexpr std::size_t maximum_steam_generator_secondary_segments = 8U;
inline constexpr std::size_t steam_generator_external_coordinate_count = 7U;
inline constexpr std::size_t maximum_steam_generator_equations =
    16U + maximum_steam_generator_secondary_segments +
    2U * maximum_steam_generator_primary_segments;
inline constexpr std::size_t maximum_steam_generator_coordinates =
    steam_generator_external_coordinate_count +
    maximum_steam_generator_equations;

struct PwrUTubeSteamGeneratorParameters {
    TwoPhaseFluidEndpoint primary_in;
    TwoPhaseFluidEndpoint primary_out;
    TwoPhaseFluidEndpoint feedwater_in;
    TwoPhaseFluidEndpoint steam_out;
    TwoPhaseFluidEndpoint blowdown_out;
    std::size_t primary_segment_count{1U};
    std::size_t secondary_riser_segment_count{1U};
    double primary_side_conductance_w_k{};
    double secondary_side_conductance_w_k{};
    double tube_wall_heat_capacity_j_k{};
    double steam_space_volume_m3{};
    double riser_volume_m3{};
    double level_reference_area_m2{};
    double minimum_true_level_m{};
    double maximum_true_level_m{};
    double nominal_true_level_m{};
    double indicated_level_swell_coefficient{1.0};
    double circulation_height_m{};
    double circulation_absolute_roughness_m{};
    double downcomer_flow_length_m{};
    double downcomer_hydraulic_diameter_m{};
    double downcomer_flow_area_m2{};
    double downcomer_volume_m3{};
    double downcomer_local_loss_coefficient{};
    double lower_plenum_flow_area_m2{};
    double lower_plenum_local_loss_coefficient{};
    double riser_flow_length_m{};
    double riser_hydraulic_diameter_m{};
    double riser_flow_area_m2{};
    double riser_local_loss_coefficient{};
    double circulation_inertia_pa_s2_kg{};
    double void_fraction_relaxation_s{};
    double riser_slip_ratio{1.0};
    // Zero denotes an unheated, flooded feedring with pass-through flow.
    double secondary_preheater_conductance_fraction{};
    double preheater_residence_time_s{};
    double separator_liquid_removal_efficiency{};
    double separator_liquid_residence_time_s{};
    double separator_carryover_response_time_s{};
    // Pressure equilibration time between the boiling-region vapor inventory
    // and the separator steam space. The exchange is internal and conservative.
    double separator_pressure_equalization_time_s{0.5};
    double design_primary_mass_flow_kg_s{};
    double design_feedwater_mass_flow_kg_s{};
    double design_steam_mass_flow_kg_s{};
    double design_blowdown_mass_flow_kg_s{};
    double design_circulation_mass_flow_kg_s{};
    double design_primary_pressure_drop_pa{};
    double design_feedwater_pressure_drop_pa{};
    double design_steam_pressure_drop_pa{};
    // Reference value for geometry calibration and nonlinear row scaling;
    // runtime circulation resistance is evaluated from the segment geometry.
    double design_circulation_pressure_drop_pa{};
    double maximum_primary_mass_flow_kg_s{};
    double maximum_feedwater_mass_flow_kg_s{};
    double maximum_steam_mass_flow_kg_s{};
    double maximum_blowdown_mass_flow_kg_s{};
    double maximum_circulation_mass_flow_kg_s{};
    double minimum_external_liquid_mass_fraction{0.999};
    double minimum_steam_vapor_mass_fraction{0.99};
    double minimum_secondary_pressure_pa{1.0e5};
    double maximum_secondary_pressure_pa{1.0e7};
    double minimum_riser_void_fraction{1.0e-5};
    double maximum_riser_void_fraction{0.95};
    double minimum_wall_temperature_k{273.16};
    double maximum_wall_temperature_k{700.0};
    double nominal_wall_temperature_k{560.0};
    // Omitted means the legacy fixed boiling-region conductance is used.
    std::optional<physics::PhaseChangeHeatTransferParameters>
        boiling_side_correlation;
    std::optional<TwoSideHeatTransferGeometry> heat_transfer_geometry;
    // Layout: secondary p, boiling-region liquid mass, preheater liquid mass,
    // preheater liquid h, separator liquid mass, separator liquid h,
    // downcomer liquid mass, downcomer liquid h, separator vapor p,
    // separator vapor h, separator outlet vapor mass fraction,
    // primary/feedwater/steam/blowdown/circulation flow, secondary riser
    // segment void fractions, primary segment outlet h, tube-wall T.
    std::size_t first_device_value{};
};

struct PwrUTubeSteamGeneratorEvaluation {
    std::size_t primary_segment_count{};
    std::size_t secondary_riser_segment_count{};
    std::size_t equation_count{};
    std::size_t coordinate_count{};
    double secondary_pressure_pa{};
    double secondary_saturation_temperature_k{};
    double secondary_liquid_mass_kg{};
    double secondary_vapor_mass_kg{};
    double secondary_total_working_fluid_mass_kg{};
    double preheater_liquid_mass_kg{};
    double preheater_liquid_enthalpy_j_kg{};
    double preheater_liquid_temperature_k{};
    double preheater_to_downcomer_mass_flow_kg_s{};
    double separator_liquid_mass_kg{};
    double separator_liquid_enthalpy_j_kg{};
    double separator_liquid_temperature_k{};
    double riser_to_separator_liquid_mass_flow_kg_s{};
    double separator_to_downcomer_liquid_mass_flow_kg_s{};
    double downcomer_liquid_mass_kg{};
    double downcomer_liquid_enthalpy_j_kg{};
    double downcomer_liquid_temperature_k{};
    double downcomer_liquid_density_kg_m3{};
    double downcomer_to_boiling_mass_flow_kg_s{};
    double separator_vapor_pressure_pa{};
    double separator_vapor_mass_kg{};
    double separator_vapor_enthalpy_j_kg{};
    double separator_vapor_temperature_k{};
    double riser_to_separator_vapor_mass_flow_kg_s{};
    double separator_vapor_mass_balance_residual_kg_s{};
    double separator_vapor_energy_balance_residual_w{};
    double separator_equilibrium_vapor_mass_fraction{};
    double separator_carryover_response_residual{};
    double true_level_m{};
    double indicated_level_m{};
    double primary_mass_flow_kg_s{};
    double feedwater_mass_flow_kg_s{};
    double steam_mass_flow_kg_s{};
    double blowdown_mass_flow_kg_s{};
    double circulation_mass_flow_kg_s{};
    double riser_void_fraction{};
    double minimum_riser_segment_void_fraction{};
    double maximum_riser_segment_void_fraction{};
    double riser_equilibrium_void_fraction{};
    double riser_outlet_quality{};
    double separator_liquid_removal_efficiency{};
    double steam_vapor_mass_fraction{};
    double steam_liquid_carryover_mass_flow_kg_s{};
    double circulation_driving_head_pa{};
    double downcomer_static_head_pa{};
    double riser_static_head_pa{};
    double downcomer_pressure_drop_pa{};
    double lower_plenum_pressure_drop_pa{};
    double riser_pressure_drop_pa{};
    double circulation_friction_pressure_drop_pa{};
    double circulation_inertia_pressure_pa{};
    double circulation_pressure_balance_residual_pa{};
    double downcomer_reynolds_number{};
    double downcomer_darcy_friction_factor{};
    double riser_reynolds_number{};
    double riser_darcy_friction_factor{};
    double primary_pressure_drop_pa{};
    double feedwater_pressure_drop_pa{};
    double steam_pressure_drop_pa{};
    double blowdown_pressure_drop_pa{};
    double primary_inlet_enthalpy_j_kg{};
    double primary_outlet_enthalpy_j_kg{};
    double feedwater_enthalpy_j_kg{};
    double steam_enthalpy_j_kg{};
    double blowdown_enthalpy_j_kg{};
    double primary_inlet_temperature_k{};
    double primary_outlet_temperature_k{};
    double primary_to_wall_heat_w{};
    double wall_to_secondary_heat_w{};
    double preheater_heat_w{};
    double boiling_region_heat_w{};
    double boiling_side_effective_conductance_w_k{};
    double secondary_side_effective_conductance_w_k{};
    double primary_side_effective_conductance_w_k{};
    double overall_effective_conductance_w_k{};
    double primary_average_heat_transfer_coefficient_w_m2_k{};
    double secondary_average_heat_transfer_coefficient_w_m2_k{};
    double minimum_boiling_heat_transfer_multiplier{1.0};
    double maximum_boiling_heat_transfer_multiplier{1.0};
    double wall_energy_storage_rate_w{};
    double evaporation_heat_w{};
    double evaporation_rate_kg_s{};
    double secondary_mass_balance_residual_kg_s{};
    double secondary_energy_balance_residual_w{};
    double preheater_mass_balance_residual_kg_s{};
    double preheater_energy_balance_residual_w{};
    double separator_mass_balance_residual_kg_s{};
    double separator_energy_balance_residual_w{};
    double downcomer_mass_balance_residual_kg_s{};
    double downcomer_energy_balance_residual_w{};
    double heat_balance_residual_w{};
    double minimum_wall_temperature_k{};
    double maximum_wall_temperature_k{};
    std::array<double, maximum_steam_generator_primary_segments>
        primary_segment_heat_w{};
    std::array<double, maximum_steam_generator_primary_segments>
        secondary_segment_heat_w{};
    std::array<double, maximum_steam_generator_secondary_segments>
        riser_segment_void_fraction{};
    std::array<double, maximum_steam_generator_secondary_segments>
        riser_segment_equilibrium_void_fraction{};
    std::array<double, maximum_steam_generator_secondary_segments>
        riser_segment_outlet_quality{};
    std::array<double, maximum_steam_generator_equations> residuals{};
    std::array<double, maximum_steam_generator_coordinates>
        steam_vapor_mass_fraction_derivatives{};
    std::array<double, maximum_steam_generator_coordinates>
        steam_enthalpy_derivatives{};
    std::array<double,
        maximum_steam_generator_equations *
            maximum_steam_generator_coordinates>
        jacobian{};
};

[[nodiscard]] PwrUTubeSteamGeneratorEvaluation
evaluate_pwr_u_tube_steam_generator(
    const PwrUTubeSteamGeneratorParameters& parameters,
    const core::ModelState& previous,
    const core::ModelState& candidate,
    double step_s,
    std::optional<double> blowdown_mass_flow_setpoint_kg_s = std::nullopt,
    const physics::PhaseChangeHeatTransferReference*
        boiling_side_reference = nullptr);

class PwrUTubeSteamGeneratorEquationBlockDefinition final
    : public solver::EquationBlockDefinition {
public:
    explicit PwrUTubeSteamGeneratorEquationBlockDefinition(
        PwrUTubeSteamGeneratorParameters parameters);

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

    [[nodiscard]] const PwrUTubeSteamGeneratorParameters& parameters()
        const noexcept {
        return parameters_;
    }

private:
    PwrUTubeSteamGeneratorParameters parameters_;
    solver::EquationBlockDescriptor descriptor_;
};

[[nodiscard]] std::shared_ptr<const solver::EquationBlockDefinition>
make_pwr_u_tube_steam_generator_equation_block(
    PwrUTubeSteamGeneratorParameters parameters);

}  // namespace pts::devices
