#pragma once

#include "pts/devices/shell_and_tube_surface_condenser.hpp"
#include "pts/solver/equation_block.hpp"

#include <memory>
#include <optional>
#include <string>

namespace pts::devices {

enum class CondenserAirRemovalTechnology {
    steam_jet_air_ejector,
    liquid_ring_vacuum_pump,
};

struct IndependentCondenserAirRemovalDeviceParameters {
    std::string component_type_id;
    std::string condenser_id;
    CondenserAirRemovalTechnology technology{
        CondenserAirRemovalTechnology::steam_jet_air_ejector};
    ShellAndTubeSurfaceCondenserParameters condenser_parameters;
    // Steam-jet ejectors consume vapor from this water/steam endpoint.  A
    // liquid-ring vacuum pump does not define this endpoint.
    std::optional<TwoPhaseFluidEndpoint> motive_steam_in;
    std::string condensate_return_port_id;
    std::size_t condenser_mass_equation{};
    std::size_t condenser_energy_equation{};
    std::size_t condenser_noncondensable_mass_equation{};
    std::size_t extraction_mass_flow_device_value{};
    double default_command{1.0};
    double rated_extraction_mass_flow_kg_s{};
    double maximum_extraction_mass_flow_kg_s{};
    double reference_noncondensable_partial_pressure_pa{};
    double capacity_pressure_exponent{1.0};
    // Steam-jet ejector performance is rated at this motive-steam pressure.
    // The entrainment capacity is corrected once per outer cycle using the
    // last committed inlet pressure, then bounded by the two multipliers below.
    // Motive-steam consumption is commanded separately so this system-level
    // model does not invent a manufacturer nozzle-flow curve.
    double reference_motive_steam_pressure_pa{600000.0};
    double motive_steam_pressure_exponent{1.0};
    double minimum_motive_steam_capacity_multiplier{0.25};
    double maximum_motive_steam_capacity_multiplier{2.0};
    // Steam-jet ejector resource demand at a running command of one and at
    // the reference motive-steam pressure.
    double rated_motive_steam_mass_flow_kg_s{};
    // Liquid-ring vacuum-pump resource demand at rated extraction.
    double rated_electrical_power_w{};
    double minimum_running_power_fraction{};
    double rated_seal_water_mass_flow_kg_s{};
};

struct CondenserAirRemovalDeviceEvaluation {
    double command{};
    double suction_noncondensable_partial_pressure_pa{};
    double available_extraction_capacity_kg_s{};
    double extraction_mass_flow_kg_s{};
    double capacity_residual_kg_s{};
    double motive_steam_pressure_pa{};
    double motive_steam_capacity_multiplier{1.0};
    double motive_steam_mass_flow_kg_s{};
    double motive_steam_specific_enthalpy_j_kg{};
    double condensate_return_mass_flow_kg_s{};
    double condensate_return_specific_enthalpy_j_kg{};
    double ejector_heat_rejection_w{};
    double electrical_power_w{};
    double seal_water_mass_flow_kg_s{};
    double d_capacity_residual_d_steam_pressure{};
    double d_capacity_residual_d_hotwell_mass{};
    double d_capacity_residual_d_noncondensable_mass{};
};

[[nodiscard]] CondenserAirRemovalDeviceEvaluation
evaluate_condenser_air_removal_device(
    const IndependentCondenserAirRemovalDeviceParameters& parameters,
    const core::ModelState& candidate,
    double extraction_mass_flow_kg_s,
    double command,
    std::optional<double> frozen_motive_steam_pressure_pa = std::nullopt);

class CondenserAirRemovalDeviceEquationBlockDefinition final
    : public solver::EquationBlockDefinition {
public:
    explicit CondenserAirRemovalDeviceEquationBlockDefinition(
        IndependentCondenserAirRemovalDeviceParameters parameters);

    [[nodiscard]] const solver::EquationBlockDescriptor& descriptor()
        const noexcept override;
    void append_sparsity(
        solver::EquationBlockLocation location,
        const solver::DofLayout& layout,
        std::vector<solver::SparseEntry>& entries) const override;
    [[nodiscard]] std::unique_ptr<solver::CompiledEquationBlock> compile(
        solver::EquationBlockLocation location,
        const solver::CscPattern& pattern) const override;

    [[nodiscard]] const IndependentCondenserAirRemovalDeviceParameters& parameters()
        const noexcept {
        return parameters_;
    }

private:
    IndependentCondenserAirRemovalDeviceParameters parameters_;
    solver::EquationBlockDescriptor descriptor_;
};

[[nodiscard]] std::shared_ptr<const solver::EquationBlockDefinition>
make_condenser_air_removal_device_equation_block(
    IndependentCondenserAirRemovalDeviceParameters parameters);

}  // namespace pts::devices
