#pragma once

#include "pts/devices/heat_transfer_surface.hpp"
#include "pts/devices/two_phase_flow_connection.hpp"
#include "pts/physics/phase_change_heat_transfer.hpp"
#include "pts/solver/equation_block.hpp"

#include <array>
#include <memory>
#include <optional>

namespace pts::devices {

inline constexpr std::size_t maximum_once_through_steam_generator_segments = 8U;
inline constexpr std::size_t once_through_steam_generator_external_coordinate_count =
    6U;
inline constexpr std::size_t maximum_once_through_steam_generator_equations =
    5U * maximum_once_through_steam_generator_segments + 2U;
inline constexpr std::size_t maximum_once_through_steam_generator_coordinates =
    once_through_steam_generator_external_coordinate_count +
    maximum_once_through_steam_generator_equations;

enum class OnceThroughSteamGeneratorFlowArrangement {
    co_current,
    counter_current,
};

struct OnceThroughSteamGeneratorParameters {
    TwoPhaseFluidEndpoint primary_in;
    TwoPhaseFluidEndpoint primary_out;
    TwoPhaseFluidEndpoint feedwater_in;
    TwoPhaseFluidEndpoint steam_out;
    std::size_t segment_count{1U};
    OnceThroughSteamGeneratorFlowArrangement flow_arrangement{
        OnceThroughSteamGeneratorFlowArrangement::counter_current};
    double primary_side_conductance_w_k{};
    double secondary_side_conductance_w_k{};
    double tube_wall_heat_capacity_j_k{};
    double secondary_heated_volume_m3{};
    double secondary_flow_length_m{};
    double secondary_hydraulic_diameter_m{};
    double secondary_flow_area_m2{};
    double secondary_absolute_roughness_m{};
    double secondary_local_loss_coefficient{};
    double secondary_flow_inertia_pa_s2_kg{};
    double design_primary_mass_flow_kg_s{};
    double design_secondary_mass_flow_kg_s{};
    double design_primary_pressure_drop_pa{};
    double maximum_primary_mass_flow_kg_s{};
    double maximum_secondary_mass_flow_kg_s{};
    double minimum_external_liquid_mass_fraction{0.999};
    double minimum_secondary_pressure_pa{1.0e5};
    double maximum_secondary_pressure_pa{1.0e7};
    double minimum_secondary_enthalpy_j_kg{1.0e4};
    double maximum_secondary_enthalpy_j_kg{4.0e6};
    double minimum_wall_temperature_k{273.16};
    double maximum_wall_temperature_k{700.0};
    double nominal_wall_temperature_k{560.0};
    // Applied only to two-phase cells; subcooled and superheated cells retain
    // the existing single-phase design conductance.
    std::optional<physics::PhaseChangeHeatTransferParameters>
        secondary_boiling_correlation;
    std::optional<TwoSideHeatTransferGeometry> heat_transfer_geometry;
    // Layout: primary flow; N+1 secondary face flows; N secondary pressures;
    // N secondary enthalpies; N primary segment outlet enthalpies; N wall T.
    std::size_t first_device_value{};
};

struct OnceThroughSteamGeneratorEvaluation {
    std::size_t segment_count{};
    std::size_t equation_count{};
    std::size_t coordinate_count{};
    double primary_mass_flow_kg_s{};
    double feedwater_mass_flow_kg_s{};
    double steam_mass_flow_kg_s{};
    double primary_pressure_drop_pa{};
    double secondary_pressure_drop_pa{};
    double primary_inlet_enthalpy_j_kg{};
    double primary_outlet_enthalpy_j_kg{};
    double feedwater_enthalpy_j_kg{};
    double steam_enthalpy_j_kg{};
    double primary_inlet_temperature_k{};
    double primary_outlet_temperature_k{};
    double feedwater_temperature_k{};
    double steam_temperature_k{};
    double steam_vapor_mass_fraction{};
    double steam_void_fraction{};
    double steam_vapor_enthalpy_j_kg{};
    double steam_liquid_enthalpy_j_kg{};
    double primary_to_wall_heat_w{};
    double wall_to_secondary_heat_w{};
    double wall_energy_storage_rate_w{};
    double feedwater_preheat_heat_w{};
    double evaporation_heat_w{};
    double superheater_heat_w{};
    double secondary_effective_conductance_w_k{};
    double primary_effective_conductance_w_k{};
    double overall_effective_conductance_w_k{};
    double primary_average_heat_transfer_coefficient_w_m2_k{};
    double secondary_average_heat_transfer_coefficient_w_m2_k{};
    double minimum_secondary_heat_transfer_multiplier{1.0};
    double maximum_secondary_heat_transfer_multiplier{1.0};
    double heat_balance_residual_w{};
    double secondary_mass_balance_residual_kg_s{};
    double secondary_energy_balance_residual_w{};
    double minimum_wall_temperature_k{};
    double maximum_wall_temperature_k{};
    std::array<double, maximum_once_through_steam_generator_segments + 1U>
        secondary_face_mass_flow_kg_s{};
    std::array<double, maximum_once_through_steam_generator_segments + 1U>
        secondary_face_pressure_loss_pa{};
    std::array<double, maximum_once_through_steam_generator_segments>
        secondary_segment_pressure_pa{};
    std::array<double, maximum_once_through_steam_generator_segments>
        secondary_segment_enthalpy_j_kg{};
    std::array<double, maximum_once_through_steam_generator_segments>
        secondary_segment_temperature_k{};
    std::array<double, maximum_once_through_steam_generator_segments>
        secondary_segment_vapor_mass_fraction{};
    std::array<double, maximum_once_through_steam_generator_segments>
        secondary_segment_void_fraction{};
    std::array<double, maximum_once_through_steam_generator_segments>
        secondary_segment_working_fluid_mass_kg{};
    std::array<double, maximum_once_through_steam_generator_segments>
        primary_segment_outlet_enthalpy_j_kg{};
    std::array<double, maximum_once_through_steam_generator_segments>
        primary_segment_heat_w{};
    std::array<double, maximum_once_through_steam_generator_segments>
        secondary_segment_heat_w{};
    std::array<double, maximum_once_through_steam_generator_segments>
        secondary_segment_heat_transfer_multiplier{};
    std::array<double, maximum_once_through_steam_generator_segments>
        wall_temperature_k{};
    std::array<double, maximum_once_through_steam_generator_equations>
        residuals{};
    std::array<double, maximum_once_through_steam_generator_coordinates>
        steam_vapor_mass_fraction_derivatives{};
    std::array<double, maximum_once_through_steam_generator_coordinates>
        steam_vapor_enthalpy_derivatives{};
    std::array<double, maximum_once_through_steam_generator_coordinates>
        steam_liquid_enthalpy_derivatives{};
    std::array<double,
        maximum_once_through_steam_generator_equations *
            maximum_once_through_steam_generator_coordinates>
        jacobian{};
};

[[nodiscard]] OnceThroughSteamGeneratorEvaluation
evaluate_once_through_steam_generator(
    const OnceThroughSteamGeneratorParameters& parameters,
    const core::ModelState& previous,
    const core::ModelState& candidate,
    double step_s,
    const physics::PhaseChangeHeatTransferReference*
        secondary_boiling_reference = nullptr);

class OnceThroughSteamGeneratorEquationBlockDefinition final
    : public solver::EquationBlockDefinition {
public:
    explicit OnceThroughSteamGeneratorEquationBlockDefinition(
        OnceThroughSteamGeneratorParameters parameters);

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

    [[nodiscard]] const OnceThroughSteamGeneratorParameters& parameters()
        const noexcept {
        return parameters_;
    }

private:
    OnceThroughSteamGeneratorParameters parameters_;
    solver::EquationBlockDescriptor descriptor_;
};

[[nodiscard]] std::shared_ptr<const solver::EquationBlockDefinition>
make_once_through_steam_generator_equation_block(
    OnceThroughSteamGeneratorParameters parameters);

}  // namespace pts::devices
