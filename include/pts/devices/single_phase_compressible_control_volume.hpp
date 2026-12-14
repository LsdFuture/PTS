#pragma once

#include "pts/devices/heat_exchanger_side_correlation.hpp"
#include "pts/solver/equation_block.hpp"
#include "pts/thermo/property_backend.hpp"

#include <array>
#include <memory>
#include <optional>
#include <string>
#include <vector>

namespace pts::devices {

struct SinglePhaseCompressibleState {
    double pressure_pa{};
    double specific_enthalpy_j_kg{};
};

struct SinglePhaseCompressibleStorageEvaluation {
    // Row order: total mass balance, total internal-energy balance.
    std::array<double, 2> residuals{};
    // Row-major derivatives against [pressure, specific enthalpy].
    std::array<double, 4> jacobian{};
    double stored_mass_kg{};
    double stored_internal_energy_j{};
    double temperature_k{};
    double d_temperature_d_pressure_at_enthalpy{};
    double d_temperature_d_enthalpy_at_pressure{};
};

struct ElectricHeaterThermalEvaluation {
    // Row order: fluid mass, fluid internal energy, heater-structure energy.
    std::array<double, 3> residuals{};
    // Row-major derivatives against [pressure, specific enthalpy,
    // structure temperature].
    std::array<double, 9> jacobian{};
    double stored_mass_kg{};
    double stored_fluid_internal_energy_j{};
    double structure_temperature_k{};
    double structure_stored_thermal_energy_j{};
    double useful_electrical_power_w{};
    double characteristic_mass_flow_kg_s{};
    double heat_transfer_conductance_multiplier{1.0};
    double actual_structure_to_fluid_conductance_w_k{};
    double reynolds_number{};
    double prandtl_number{};
    double nusselt_number{};
    double structure_to_fluid_heat_w{};
    double structure_energy_storage_rate_w{};
};

struct SinglePhaseCompressibleControlVolumeParameters {
    std::string component_type_id{
        "single_phase_compressible_control_volume_v1"};
    std::string fluid_system_id;
    double volume_m3{};
    double elevation_m{};
    std::vector<std::string> fluid_port_ids{"fluid"};
    solver::FluidMedium fluid_medium{solver::FluidMedium::unspecified};
    solver::FluidPhaseCapability fluid_phase_capability{
        solver::FluidPhaseCapability::none};
    std::shared_ptr<const thermo::PropertyBackend> property_backend;
    // Absolute offset in ModelState::device_values. This is used only by
    // engineering control measurements; the compiled residual block receives
    // its own location from the solver.
    std::size_t first_device_value{};
    // The generic control volume uses a signed external heat rate directly.
    // An electric heater uses a non-negative electrical-power input, limited
    // by its nameplate rating. This efficiency converts electrical input to
    // useful heat; the structured model deposits that heat in the heater
    // structure before it is transferred to the fluid.
    double input_heat_efficiency{1.0};
    double maximum_input_power_w{1.0e9};
    // A structured electric heater first stores electrical heat in its metal
    // structure and then transfers heat to the fluid. Zero values retain the
    // legacy direct-to-fluid energy path for old model packages.
    double structure_heat_capacity_j_k{};
    double structure_to_fluid_conductance_w_k{};
    // Optional design-point-normalized off-design correction. The mass flow
    // and transport properties are supplied from the preceding accepted state
    // of each internal substep. The structure/fluid temperature difference
    // remains implicit in the current Newton system.
    double design_mass_flow_kg_s{};
    std::optional<HeatExchangerSideCorrelation>
        structure_to_fluid_correlation;
    double minimum_structure_temperature_k{};
    double maximum_structure_temperature_k{};
    double nominal_structure_temperature_k{};
};

[[nodiscard]] bool electric_heater_has_independent_structure(
    const SinglePhaseCompressibleControlVolumeParameters& parameters) noexcept;

[[nodiscard]] SinglePhaseCompressibleStorageEvaluation
evaluate_single_phase_compressible_storage(
    const SinglePhaseCompressibleControlVolumeParameters& parameters,
    const SinglePhaseCompressibleState& previous,
    const SinglePhaseCompressibleState& candidate,
    double step_s,
    double external_heat_w = 0.0);

[[nodiscard]] ElectricHeaterThermalEvaluation
evaluate_electric_heater_thermal_storage(
    const SinglePhaseCompressibleControlVolumeParameters& parameters,
    const SinglePhaseCompressibleState& previous_fluid,
    const SinglePhaseCompressibleState& candidate_fluid,
    double previous_structure_temperature_k,
    double candidate_structure_temperature_k,
    double step_s,
    double electrical_power_w,
    std::optional<double> characteristic_mass_flow_kg_s = std::nullopt,
    const physics::SinglePhaseTransportState* operating_transport = nullptr,
    const physics::SinglePhaseTransportState* reference_transport = nullptr);

class SinglePhaseCompressibleControlVolumeEquationBlockDefinition final
    : public solver::EquationBlockDefinition {
public:
    explicit SinglePhaseCompressibleControlVolumeEquationBlockDefinition(
        SinglePhaseCompressibleControlVolumeParameters parameters);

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

    [[nodiscard]] const SinglePhaseCompressibleControlVolumeParameters&
    parameters() const noexcept {
        return parameters_;
    }

private:
    SinglePhaseCompressibleControlVolumeParameters parameters_;
    solver::EquationBlockDescriptor descriptor_;
};

[[nodiscard]] std::shared_ptr<const solver::EquationBlockDefinition>
make_single_phase_compressible_control_volume_equation_block(
    SinglePhaseCompressibleControlVolumeParameters parameters);

}  // namespace pts::devices
