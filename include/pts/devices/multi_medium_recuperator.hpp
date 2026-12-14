#pragma once

#include "pts/devices/heat_exchanger_side_correlation.hpp"
#include "pts/devices/heat_transfer_surface.hpp"
#include "pts/devices/single_phase_compressible_flow_connection.hpp"
#include "pts/solver/equation_block.hpp"
#include "pts/thermo/property_backend.hpp"

#include <array>
#include <cstddef>
#include <memory>
#include <optional>
#include <string>

namespace pts::devices {

inline constexpr std::size_t maximum_recuperator_segments = 8U;
inline constexpr std::size_t recuperator_external_coordinate_count = 6U;
inline constexpr std::size_t maximum_recuperator_equations =
    2U + 3U * maximum_recuperator_segments;
inline constexpr std::size_t maximum_recuperator_coordinates =
    recuperator_external_coordinate_count + maximum_recuperator_equations;

enum class RecuperatorFlowArrangement {
    co_current,
    counter_current,
};

struct RecuperatorStreamBoundaryState {
    double inlet_pressure_pa{};
    double inlet_specific_enthalpy_j_kg{};
    double outlet_pressure_pa{};
};

struct MultiMediumRecuperatorParameters {
    std::string hot_fluid_system_id;
    std::string cold_fluid_system_id;
    std::shared_ptr<const thermo::PropertyBackend> hot_property_backend;
    std::shared_ptr<const thermo::PropertyBackend> cold_property_backend;
    std::size_t segment_count{};
    RecuperatorFlowArrangement flow_arrangement{
        RecuperatorFlowArrangement::counter_current};
    double hot_side_conductance_w_k{};
    double cold_side_conductance_w_k{};
    double wall_heat_capacity_j_k{};
    double hot_design_mass_flow_kg_s{};
    double cold_design_mass_flow_kg_s{};
    double hot_design_pressure_drop_pa{};
    double cold_design_pressure_drop_pa{};
    double maximum_hot_mass_flow_kg_s{};
    double maximum_cold_mass_flow_kg_s{};
    double minimum_wall_temperature_k{};
    double maximum_wall_temperature_k{};
    double nominal_wall_temperature_k{};
    std::optional<RecuperatorSideCorrelation> hot_side_correlation;
    std::optional<RecuperatorSideCorrelation> cold_side_correlation;
    std::optional<TwoSideHeatTransferGeometry> heat_transfer_geometry;
};

struct MultiMediumRecuperatorState {
    double hot_mass_flow_kg_s{};
    double cold_mass_flow_kg_s{};
    std::array<double, maximum_recuperator_segments>
        hot_segment_outlet_enthalpy_j_kg{};
    std::array<double, maximum_recuperator_segments>
        cold_segment_outlet_enthalpy_j_kg{};
    std::array<double, maximum_recuperator_segments>
        wall_temperature_k{};
};

// Transport properties used to linearize an off-design heat-transfer
// correlation over one accepted solver step.  Temperatures and their
// pressure/enthalpy derivatives remain implicit; only the comparatively
// expensive viscosity, conductivity and specific-heat values are refreshed
// from the last committed state.
struct MultiMediumRecuperatorLaggedTransport {
    bool hot_side_active{};
    bool cold_side_active{};
    physics::SinglePhaseTransportState hot_reference;
    physics::SinglePhaseTransportState cold_reference;
    std::array<physics::SinglePhaseTransportState,
               maximum_recuperator_segments> hot_segment{};
    std::array<physics::SinglePhaseTransportState,
               maximum_recuperator_segments> cold_segment{};
};

struct MultiMediumRecuperatorEvaluation {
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
    double hot_pressure_drop_correlation_multiplier{1.0};
    double cold_pressure_drop_correlation_multiplier{1.0};
    double hot_average_reynolds_number{};
    double cold_average_reynolds_number{};
    double hot_average_prandtl_number{};
    double cold_average_prandtl_number{};
    double hot_average_nusselt_number{};
    double cold_average_nusselt_number{};
    std::array<double, maximum_recuperator_segments> hot_segment_heat_w{};
    std::array<double, maximum_recuperator_segments> cold_segment_heat_w{};
    std::array<double, maximum_recuperator_equations> residuals{};
    // Row-major Jacobian. Coordinate order is hot inlet pressure/enthalpy,
    // hot outlet pressure, cold inlet pressure/enthalpy, cold outlet pressure,
    // then hot flow, cold flow, hot segment outlet enthalpies, cold segment
    // outlet enthalpies and wall temperatures.
    std::array<double,
        maximum_recuperator_equations * maximum_recuperator_coordinates>
        jacobian{};
};

[[nodiscard]] MultiMediumRecuperatorEvaluation
evaluate_multi_medium_recuperator(
    const MultiMediumRecuperatorParameters& parameters,
    const RecuperatorStreamBoundaryState& hot_boundary,
    const RecuperatorStreamBoundaryState& cold_boundary,
    const MultiMediumRecuperatorState& previous,
    const MultiMediumRecuperatorState& candidate,
    double step_s);

[[nodiscard]] MultiMediumRecuperatorLaggedTransport
make_multi_medium_recuperator_lagged_transport(
    const MultiMediumRecuperatorParameters& parameters,
    const RecuperatorStreamBoundaryState& hot_boundary,
    const RecuperatorStreamBoundaryState& cold_boundary,
    const MultiMediumRecuperatorState& committed);

[[nodiscard]] MultiMediumRecuperatorEvaluation
evaluate_multi_medium_recuperator(
    const MultiMediumRecuperatorParameters& parameters,
    const RecuperatorStreamBoundaryState& hot_boundary,
    const RecuperatorStreamBoundaryState& cold_boundary,
    const MultiMediumRecuperatorState& previous,
    const MultiMediumRecuperatorState& candidate,
    double step_s,
    const MultiMediumRecuperatorLaggedTransport& lagged_transport);

struct MultiMediumRecuperatorEquationBlockParameters {
    MultiMediumRecuperatorParameters model;
    SinglePhaseCompressibleFluidEndpoint hot_inlet;
    SinglePhaseCompressibleFluidEndpoint hot_outlet;
    SinglePhaseCompressibleFluidEndpoint cold_inlet;
    SinglePhaseCompressibleFluidEndpoint cold_outlet;
    // Compiler-flattened first coordinate. Layout is hot flow, cold flow,
    // hot segment outlet enthalpies, cold segment outlet enthalpies and wall T.
    std::size_t first_device_value{};
};

[[nodiscard]] MultiMediumRecuperatorEvaluation
evaluate_multi_medium_recuperator(
    const MultiMediumRecuperatorEquationBlockParameters& parameters,
    const core::ModelState& previous,
    const core::ModelState& candidate,
    double step_s);

class MultiMediumRecuperatorEquationBlockDefinition final
    : public solver::EquationBlockDefinition {
public:
    explicit MultiMediumRecuperatorEquationBlockDefinition(
        MultiMediumRecuperatorEquationBlockParameters parameters);

    [[nodiscard]] const solver::EquationBlockDescriptor& descriptor()
        const noexcept override;
    void append_sparsity(
        solver::EquationBlockLocation location,
        const solver::DofLayout& layout,
        std::vector<solver::SparseEntry>& entries) const override;
    [[nodiscard]] std::unique_ptr<solver::CompiledEquationBlock> compile(
        solver::EquationBlockLocation location,
        const solver::CscPattern& pattern) const override;

    [[nodiscard]] const MultiMediumRecuperatorEquationBlockParameters&
    parameters() const noexcept {
        return parameters_;
    }

private:
    MultiMediumRecuperatorEquationBlockParameters parameters_;
    solver::EquationBlockDescriptor descriptor_;
};

[[nodiscard]] std::shared_ptr<const solver::EquationBlockDefinition>
make_multi_medium_recuperator_equation_block(
    MultiMediumRecuperatorEquationBlockParameters parameters);

}  // namespace pts::devices
