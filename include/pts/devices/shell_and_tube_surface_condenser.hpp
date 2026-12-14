#pragma once

#include "pts/devices/heat_exchanger_side_correlation.hpp"
#include "pts/devices/heat_transfer_surface.hpp"
#include "pts/devices/two_phase_flow_connection.hpp"
#include "pts/physics/phase_change_heat_transfer.hpp"
#include "pts/solver/equation_block.hpp"

#include <array>
#include <memory>
#include <optional>

namespace pts::devices {

inline constexpr std::size_t maximum_condenser_segments_per_pass = 8U;
inline constexpr std::size_t maximum_condenser_tube_pass_count = 2U;
inline constexpr std::size_t maximum_condenser_tube_segments =
    maximum_condenser_segments_per_pass * maximum_condenser_tube_pass_count;
inline constexpr std::size_t condenser_external_coordinate_count = 8U;
inline constexpr std::size_t maximum_condenser_equations =
    6U + 2U * maximum_condenser_tube_segments;
inline constexpr std::size_t maximum_condenser_coordinates =
    condenser_external_coordinate_count + maximum_condenser_equations;

enum class CondenserAirRemovalModel {
    prescribed_mass_flow,
    pressure_capacity_curve,
    none,
};

struct CondenserAirRemovalDeviceParameters {
    // The characteristic gives the dry-air extraction capacity available at
    // the current noncondensable-gas partial pressure.  The runtime command is
    // dimensionless [0, 1]; the actual extraction is command times capacity.
    CondenserAirRemovalModel model{
        CondenserAirRemovalModel::prescribed_mass_flow};
    double default_command{1.0};
    double rated_extraction_mass_flow_kg_s{};
    double reference_noncondensable_partial_pressure_pa{};
    double capacity_pressure_exponent{1.0};
};

struct CondenserNoncondensableGasParameters {
    // First-release lumped dry-air representation. The gas shares the shell
    // vapor-space temperature and contributes its ideal-gas partial pressure
    // to condenser backpressure, but is excluded from the water inventory.
    double ingress_temperature_k{293.15};
    double default_ingress_mass_flow_kg_s{};
    double default_extraction_mass_flow_kg_s{};
    double maximum_ingress_mass_flow_kg_s{};
    double maximum_extraction_mass_flow_kg_s{};
    double maximum_partial_pressure_pa{};
    double heat_transfer_degradation_coefficient{};
    double heat_transfer_degradation_exponent{1.0};
    double minimum_heat_transfer_multiplier{0.1};
    // Engineering selection for a condenser without an independent vacuum
    // device. `none` fixes extraction at zero; `prescribed_mass_flow` exposes
    // a prescribed extraction-flow input. An independently connected ejector
    // or vacuum pump is represented by external_air_removal_connected below.
    // The pressure-capacity variant is retained for compiled-package
    // compatibility. New engineering models select no extraction, prescribed
    // extraction, or a separately connected air-removal component.
    CondenserAirRemovalDeviceParameters air_removal_device;
};

struct ShellAndTubeSurfaceCondenserParameters {
    TwoPhaseFluidEndpoint exhaust_steam_in;
    TwoPhaseFluidEndpoint condensate_out;
    TwoPhaseFluidEndpoint cooling_water_in;
    TwoPhaseFluidEndpoint cooling_water_out;
    std::size_t tube_pass_count{1U};
    std::size_t segments_per_pass{1U};
    double steam_side_conductance_w_k{};
    double cooling_water_side_conductance_w_k{};
    double tube_wall_heat_capacity_j_k{};
    double shell_volume_m3{};
    double hotwell_cross_section_area_m2{};
    double minimum_hotwell_level_m{};
    double maximum_hotwell_level_m{};
    double nominal_hotwell_level_m{};
    double design_steam_mass_flow_kg_s{};
    double design_condensate_mass_flow_kg_s{};
    double design_cooling_water_mass_flow_kg_s{};
    double design_steam_pressure_drop_pa{};
    double design_condensate_pressure_drop_pa{};
    double design_cooling_water_pressure_drop_pa{};
    double maximum_steam_mass_flow_kg_s{};
    double maximum_condensate_mass_flow_kg_s{};
    double maximum_cooling_water_mass_flow_kg_s{};
    double minimum_inlet_vapor_mass_fraction{0.99};
    double minimum_liquid_mass_fraction{0.999};
    double minimum_shell_pressure_pa{1.0e3};
    double maximum_shell_pressure_pa{2.0e5};
    double minimum_wall_temperature_k{273.16};
    double maximum_wall_temperature_k{400.0};
    double nominal_wall_temperature_k{300.0};
    // Omitted means the legacy fixed steam-side conductance is used.
    std::optional<physics::PhaseChangeHeatTransferParameters>
        steam_side_correlation;
    // Omitted means the legacy fixed cooling-water-side conductance is used.
    // This correlation changes heat transfer only; the condenser retains its
    // independently calibrated quadratic cooling-water pressure-drop curve.
    std::optional<HeatExchangerSideCorrelation>
        cooling_water_side_correlation;
    std::optional<TwoSideHeatTransferGeometry> heat_transfer_geometry;
    // Omitted preserves the original pure-steam equation layout and runtime
    // cost. Enabled adds one lumped dry-air mass state and its mass balance.
    std::optional<CondenserNoncondensableGasParameters> noncondensable_gas;
    // An independent air-removal equation block contributes extraction mass
    // and energy directly to this condenser's balance equations.  When true,
    // the condenser exposes only the gas-ingress runtime input.
    bool external_air_removal_connected{};
    // Layout: steam partial p (total shell p when noncondensable_gas is
    // omitted), hotwell liquid mass, steam flow, condensate flow,
    // cooling-water flow, optional noncondensable-gas mass,
    // cooling-water segment outlet h, wall segment T.
    std::size_t first_device_value{};
};

struct CondenserAirRemovalSuctionState {
    double noncondensable_partial_pressure_pa{};
    double saturation_temperature_k{};
    double saturated_liquid_enthalpy_j_kg{};
    double d_partial_pressure_d_steam_pressure{};
    double d_partial_pressure_d_hotwell_mass{};
    double d_partial_pressure_d_noncondensable_mass{};
    double d_saturation_temperature_d_steam_pressure{};
    double d_saturated_liquid_enthalpy_d_steam_pressure{};
};

[[nodiscard]] CondenserAirRemovalSuctionState
evaluate_condenser_air_removal_suction_state(
    const ShellAndTubeSurfaceCondenserParameters& parameters,
    const core::ModelState& candidate);

struct ShellAndTubeSurfaceCondenserEvaluation {
    std::size_t tube_pass_count{};
    std::size_t segments_per_pass{};
    std::size_t tube_segment_count{};
    std::size_t equation_count{};
    std::size_t coordinate_count{};
    double shell_pressure_pa{};
    double steam_partial_pressure_pa{};
    double noncondensable_partial_pressure_pa{};
    double noncondensable_gas_mass_kg{};
    double noncondensable_pressure_fraction{};
    double noncondensable_heat_transfer_multiplier{1.0};
    double noncondensable_ingress_mass_flow_kg_s{};
    double noncondensable_extraction_mass_flow_kg_s{};
    double air_removal_command{};
    double air_removal_available_capacity_kg_s{};
    double saturation_temperature_k{};
    double hotwell_liquid_mass_kg{};
    double hotwell_level_m{};
    double shell_vapor_mass_kg{};
    double steam_mass_flow_kg_s{};
    double condensate_mass_flow_kg_s{};
    double cooling_water_mass_flow_kg_s{};
    double steam_pressure_drop_pa{};
    double condensate_pressure_drop_pa{};
    double cooling_water_pressure_drop_pa{};
    double inlet_steam_enthalpy_j_kg{};
    double inlet_steam_vapor_enthalpy_j_kg{};
    double inlet_steam_liquid_enthalpy_j_kg{};
    double inlet_vapor_mass_fraction{};
    std::array<double, 4U> d_inlet_vapor_mass_fraction{};
    std::array<double, 4U> d_inlet_steam_vapor_enthalpy{};
    std::array<double, 4U> d_inlet_steam_liquid_enthalpy{};
    double condensate_enthalpy_j_kg{};
    double d_condensate_enthalpy_d_shell_pressure{};
    double cooling_water_inlet_enthalpy_j_kg{};
    double cooling_water_outlet_enthalpy_j_kg{};
    double cooling_water_inlet_temperature_k{};
    double cooling_water_outlet_temperature_k{};
    double shell_to_wall_heat_w{};
    double wall_to_cooling_water_heat_w{};
    double wall_energy_storage_rate_w{};
    double steam_side_effective_conductance_w_k{};
    double cooling_water_side_effective_conductance_w_k{};
    double overall_effective_conductance_w_k{};
    double steam_side_average_heat_transfer_coefficient_w_m2_k{};
    double cooling_water_side_average_heat_transfer_coefficient_w_m2_k{};
    double minimum_steam_side_heat_transfer_multiplier{1.0};
    double maximum_steam_side_heat_transfer_multiplier{1.0};
    double minimum_cooling_water_side_heat_transfer_multiplier{1.0};
    double maximum_cooling_water_side_heat_transfer_multiplier{1.0};
    double cooling_water_side_average_reynolds_number{};
    double cooling_water_side_average_prandtl_number{};
    double cooling_water_side_average_nusselt_number{};
    double condensation_rate_kg_s{};
    double shell_mass_balance_residual_kg_s{};
    double shell_energy_balance_residual_w{};
    double noncondensable_mass_balance_residual_kg_s{};
    double minimum_wall_temperature_k{};
    double maximum_wall_temperature_k{};
    std::array<double, maximum_condenser_tube_segments>
        shell_segment_heat_w{};
    std::array<double, maximum_condenser_tube_segments>
        cooling_water_segment_heat_w{};
    std::array<double, maximum_condenser_equations> residuals{};
    std::array<double,
        maximum_condenser_equations * maximum_condenser_coordinates>
        jacobian{};
};

[[nodiscard]] ShellAndTubeSurfaceCondenserEvaluation
evaluate_shell_and_tube_surface_condenser(
    const ShellAndTubeSurfaceCondenserParameters& parameters,
    const core::ModelState& previous,
    const core::ModelState& candidate,
    double step_s,
    const physics::PhaseChangeHeatTransferReference*
        steam_side_reference = nullptr,
    const physics::SinglePhaseTransportState*
        cooling_water_side_reference = nullptr,
    double noncondensable_ingress_mass_flow_kg_s = 0.0,
    double noncondensable_extraction_mass_flow_kg_s = 0.0);

class ShellAndTubeSurfaceCondenserEquationBlockDefinition final
    : public solver::EquationBlockDefinition {
public:
    explicit ShellAndTubeSurfaceCondenserEquationBlockDefinition(
        ShellAndTubeSurfaceCondenserParameters parameters);

    [[nodiscard]] const solver::EquationBlockDescriptor& descriptor()
        const noexcept override;
    [[nodiscard]] double control_measurement(
        std::size_t measurement_index,
        const core::ModelState& committed) const override;
    void append_sparsity(
        solver::EquationBlockLocation location,
        const solver::DofLayout& layout,
        std::vector<solver::SparseEntry>& entries) const override;
    [[nodiscard]] std::unique_ptr<solver::CompiledEquationBlock> compile(
        solver::EquationBlockLocation location,
        const solver::CscPattern& pattern) const override;

    [[nodiscard]] const ShellAndTubeSurfaceCondenserParameters& parameters()
        const noexcept {
        return parameters_;
    }

private:
    ShellAndTubeSurfaceCondenserParameters parameters_;
    solver::EquationBlockDescriptor descriptor_;
};

[[nodiscard]] std::shared_ptr<const solver::EquationBlockDefinition>
make_shell_and_tube_surface_condenser_equation_block(
    ShellAndTubeSurfaceCondenserParameters parameters);

}  // namespace pts::devices
