#pragma once

#include "pts/solver/equation_block.hpp"
#include "pts/thermo/phase_state.hpp"

#include <array>
#include <memory>
#include <optional>

namespace pts::devices {

inline constexpr std::size_t deaerator_coordinate_count = 6U;
inline constexpr std::size_t maximum_deaerator_coordinate_count = 7U;

enum class TwoPhaseVesselApplication {
    deaeration,
    drain_flash_separation,
};

struct DeaeratorParameters {
    double total_volume_m3{};
    double cross_section_area_m2{};
    double minimum_liquid_level_m{};
    double maximum_liquid_level_m{};
    double nominal_liquid_level_m{};
    double minimum_pressure_pa{};
    double maximum_pressure_pa{};
    double nominal_pressure_pa{};
    double liquid_subcooling_k{};
    double phase_equilibration_time_s{};
    double direct_contact_conductance_w_k{};
    double maximum_total_mass_flow_kg_s{};
    // Height above the vessel bottom. The outlet must remain submerged over
    // the complete declared liquid-level range. Omission retains bulk pressure
    // at every port and the original six-coordinate model.
    std::optional<double> liquid_outlet_elevation_m;
    TwoPhaseVesselApplication application{
        TwoPhaseVesselApplication::deaeration};
    std::size_t first_device_value{};
    std::shared_ptr<const thermo::PhasePropertyBackend>
        phase_property_backend;
};

[[nodiscard]] constexpr std::size_t deaerator_value_count(
    const DeaeratorParameters& parameters) noexcept {
    return deaerator_coordinate_count +
        (parameters.liquid_outlet_elevation_m.has_value() ? 1U : 0U);
}

struct DeaeratorEvaluation {
    double pressure_pa{};
    double liquid_outlet_pressure_pa{};
    double hydrostatic_pressure_pa{};
    double saturation_temperature_k{};
    double liquid_temperature_k{};
    double liquid_level_m{};
    double liquid_level_fraction{};
    double liquid_volume_m3{};
    double steam_volume_m3{};
    double liquid_mass_kg{};
    double steam_mass_kg{};
    double total_fluid_mass_kg{};
    double total_internal_energy_j{};
    double total_mass_storage_rate_kg_s{};
    double total_energy_storage_rate_w{};
    double liquid_mass_storage_rate_kg_s{};
    double steam_mass_storage_rate_kg_s{};
    double liquid_energy_storage_rate_w{};
    double steam_energy_storage_rate_w{};
    double phase_change_mass_flow_kg_s{};
    double direct_contact_heat_transfer_w{};
    double liquid_enthalpy_j_kg{};
    double vapor_enthalpy_j_kg{};
    double liquid_port_void_fraction{};
    double vapor_port_void_fraction{};
    double equilibrium_liquid_enthalpy_residual_j_kg{};
    double equilibrium_vapor_enthalpy_residual_j_kg{};
    std::array<double, maximum_deaerator_coordinate_count> residuals{};
    // Row-major, fixed maximum-coordinate stride. Only the optional outlet
    // pressure row is populated analytically; the original six rows are
    // differentiated by the compiled kernel as before.
    std::array<double, maximum_deaerator_coordinate_count *
        maximum_deaerator_coordinate_count> jacobian{};
};

[[nodiscard]] DeaeratorEvaluation evaluate_deaerator(
    const DeaeratorParameters& parameters,
    const core::ModelState& previous,
    const core::ModelState& candidate,
    double step_s);

class DeaeratorEquationBlockDefinition final
    : public solver::EquationBlockDefinition {
public:
    explicit DeaeratorEquationBlockDefinition(DeaeratorParameters parameters);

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

    [[nodiscard]] const DeaeratorParameters& parameters() const noexcept {
        return parameters_;
    }

private:
    DeaeratorParameters parameters_;
    solver::EquationBlockDescriptor descriptor_;
};

[[nodiscard]] std::shared_ptr<const solver::EquationBlockDefinition>
make_deaerator_equation_block(DeaeratorParameters parameters);

[[nodiscard]] std::shared_ptr<const solver::EquationBlockDefinition>
make_flash_tank_equation_block(DeaeratorParameters parameters);

}  // namespace pts::devices
