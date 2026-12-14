#pragma once

#include "pts/devices/heat_exchanger_side_correlation.hpp"
#include "pts/devices/heat_transfer_surface.hpp"
#include "pts/devices/two_phase_flow_connection.hpp"
#include "pts/solver/equation_block.hpp"

#include <array>
#include <memory>
#include <optional>

namespace pts::devices {

inline constexpr std::size_t maximum_heat_exchanger_segments = 8U;
inline constexpr std::size_t heat_exchanger_external_coordinate_count = 6U;
inline constexpr std::size_t maximum_heat_exchanger_equations =
    2U + 3U * maximum_heat_exchanger_segments;
inline constexpr std::size_t maximum_heat_exchanger_coordinates =
    heat_exchanger_external_coordinate_count + maximum_heat_exchanger_equations;

enum class HeatExchangerFlowArrangement {
    co_current,
    counter_current,
};

enum class TwoStreamHeatExchangerApplication {
    generic_heat_exchange,
    drain_cooling,
};

struct TwoStreamHeatExchangerParameters {
    TwoStreamHeatExchangerApplication application{
        TwoStreamHeatExchangerApplication::generic_heat_exchange};
    TwoPhaseFluidEndpoint hot_inlet;
    TwoPhaseFluidEndpoint hot_outlet;
    TwoPhaseFluidEndpoint cold_inlet;
    TwoPhaseFluidEndpoint cold_outlet;
    std::size_t segment_count{};
    HeatExchangerFlowArrangement flow_arrangement{
        HeatExchangerFlowArrangement::counter_current};
    double hot_side_conductance_w_k{};
    double cold_side_conductance_w_k{};
    double wall_heat_capacity_j_k{};
    double hot_design_mass_flow_kg_s{};
    double cold_design_mass_flow_kg_s{};
    double hot_design_pressure_drop_pa{};
    double cold_design_pressure_drop_pa{};
    double maximum_hot_mass_flow_kg_s{};
    double maximum_cold_mass_flow_kg_s{};
    double minimum_liquid_mass_fraction{0.999};
    double minimum_wall_temperature_k{273.16};
    double maximum_wall_temperature_k{650.0};
    double nominal_wall_temperature_k{400.0};
    std::optional<HeatExchangerSideCorrelation> hot_side_correlation;
    std::optional<HeatExchangerSideCorrelation> cold_side_correlation;
    std::optional<TwoSideHeatTransferGeometry> heat_transfer_geometry;
    // Compiler-flattened first coordinate. Layout is hot flow, cold flow,
    // hot segment outlet enthalpies, cold segment outlet enthalpies, wall T.
    std::size_t first_device_value{};
};

struct TwoStreamHeatExchangerEvaluation {
    std::size_t segment_count{};
    std::size_t equation_count{};
    std::size_t coordinate_count{};
    double hot_mass_flow_kg_s{};
    double cold_mass_flow_kg_s{};
    double hot_pressure_drop_pa{};
    double cold_pressure_drop_pa{};
    double hot_inlet_enthalpy_j_kg{};
    double hot_outlet_enthalpy_j_kg{};
    double cold_inlet_enthalpy_j_kg{};
    double cold_outlet_enthalpy_j_kg{};
    double hot_inlet_temperature_k{};
    double hot_outlet_temperature_k{};
    double cold_inlet_temperature_k{};
    double cold_outlet_temperature_k{};
    double hot_side_heat_transfer_w{};
    double cold_side_heat_transfer_w{};
    double wall_energy_storage_rate_w{};
    double heat_balance_residual_w{};
    double minimum_wall_temperature_k{};
    double maximum_wall_temperature_k{};
    double hot_effective_conductance_w_k{};
    double cold_effective_conductance_w_k{};
    double overall_effective_conductance_w_k{};
    double hot_average_heat_transfer_coefficient_w_m2_k{};
    double cold_average_heat_transfer_coefficient_w_m2_k{};
    double hot_average_reynolds_number{};
    double cold_average_reynolds_number{};
    double hot_average_prandtl_number{};
    double cold_average_prandtl_number{};
    double hot_average_nusselt_number{};
    double cold_average_nusselt_number{};
    std::array<double, maximum_heat_exchanger_segments> hot_segment_heat_w{};
    std::array<double, maximum_heat_exchanger_segments> cold_segment_heat_w{};
    std::array<double, maximum_heat_exchanger_equations> residuals{};
    // Row-major local Jacobian. Coordinate order is documented in the source
    // and remains independent of global sparse-matrix numbering.
    std::array<double,
        maximum_heat_exchanger_equations * maximum_heat_exchanger_coordinates>
        jacobian{};
};

[[nodiscard]] TwoStreamHeatExchangerEvaluation
evaluate_two_stream_heat_exchanger(
    const TwoStreamHeatExchangerParameters& parameters,
    const core::ModelState& previous,
    const core::ModelState& candidate,
    double step_s);

class TwoStreamHeatExchangerEquationBlockDefinition final
    : public solver::EquationBlockDefinition {
public:
    explicit TwoStreamHeatExchangerEquationBlockDefinition(
        TwoStreamHeatExchangerParameters parameters);

    [[nodiscard]] const solver::EquationBlockDescriptor& descriptor()
        const noexcept override;
    void append_sparsity(
        solver::EquationBlockLocation location,
        const solver::DofLayout& layout,
        std::vector<solver::SparseEntry>& entries) const override;
    [[nodiscard]] std::unique_ptr<solver::CompiledEquationBlock> compile(
        solver::EquationBlockLocation location,
        const solver::CscPattern& pattern) const override;

    [[nodiscard]] const TwoStreamHeatExchangerParameters& parameters()
        const noexcept {
        return parameters_;
    }

private:
    TwoStreamHeatExchangerParameters parameters_;
    solver::EquationBlockDescriptor descriptor_;
};

[[nodiscard]] std::shared_ptr<const solver::EquationBlockDefinition>
make_two_stream_heat_exchanger_equation_block(
    TwoStreamHeatExchangerParameters parameters);

[[nodiscard]] std::shared_ptr<const solver::EquationBlockDefinition>
make_drain_cooler_equation_block(
    TwoStreamHeatExchangerParameters parameters);

}  // namespace pts::devices
