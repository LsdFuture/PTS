#pragma once

#include "pts/solver/equation_block.hpp"
#include "pts/thermo/phase_state.hpp"

#include <array>
#include <memory>
#include <string>
#include <vector>

namespace pts::devices {

inline constexpr std::size_t maximum_surge_tank_fluid_ports = 8U;
inline constexpr std::size_t maximum_surge_tank_coordinates =
    5U + maximum_surge_tank_fluid_ports;

struct SurgeTankFluidPortParameters {
    std::string id;
    double elevation_m{};
};

// A free-surface liquid tank with a sealed polytropic non-condensable-gas space.
// The non-condensable gas is a pressure boundary for the liquid and does not enter the
// water/steam fluid ports. Every fluid port therefore exposes a liquid-only
// p-h state at its own hydrostatic elevation.
struct SurgeTankParameters {
    double total_volume_m3{};
    double cross_section_area_m2{};
    double bottom_elevation_m{};
    double minimum_liquid_level_m{};
    double maximum_liquid_level_m{};
    double nominal_liquid_level_m{};
    double reference_cover_gas_pressure_pa{};
    double cover_gas_polytropic_exponent{1.2};
    double minimum_cover_gas_pressure_pa{};
    double maximum_cover_gas_pressure_pa{};
    // Runtime limits apply to temperature evaluated at the actual pressure.
    // Reference-pressure enthalpies below are scaling/nominal data only;
    // they must not constrain the pressure-dependent temperature domain.
    double minimum_liquid_temperature_k{};
    double maximum_liquid_temperature_k{};
    double nominal_liquid_temperature_k{};
    double minimum_internal_liquid_enthalpy_j_kg{};
    double maximum_internal_liquid_enthalpy_j_kg{};
    double nominal_internal_liquid_enthalpy_j_kg{};
    double port_protocol_vapor_enthalpy_j_kg{};
    double maximum_liquid_mass_flow_kg_s{};
    std::vector<SurgeTankFluidPortParameters> fluid_ports;
    std::size_t first_device_value{};
    std::shared_ptr<const thermo::PhasePropertyBackend>
        phase_property_backend;
};

struct SurgeTankEvaluation {
    std::size_t port_count{};
    std::size_t coordinate_count{};
    double cover_gas_pressure_pa{};
    double liquid_level_m{};
    double liquid_volume_m3{};
    double cover_gas_volume_m3{};
    double liquid_enthalpy_j_kg{};
    double liquid_temperature_k{};
    thermo::PhasePropertyStatus liquid_property_status{thermo::PhasePropertyStatus::ok};
    double liquid_density_kg_m3{};
    double liquid_mass_kg{};
    double liquid_internal_energy_j{};
    double liquid_mass_storage_rate_kg_s{};
    double liquid_energy_storage_rate_w{};
    double cover_gas_compression_power_w{};
    double cover_gas_law_residual_pa{};
    double minimum_port_pressure_pa{};
    double maximum_port_pressure_pa{};
    std::array<double, maximum_surge_tank_fluid_ports> port_pressures_pa{};
    std::array<double, maximum_surge_tank_coordinates> residuals{};
    std::array<
        double,
        maximum_surge_tank_coordinates * maximum_surge_tank_coordinates>
        jacobian{};
};

[[nodiscard]] std::size_t surge_tank_coordinate_count(
    const SurgeTankParameters& parameters) noexcept;

[[nodiscard]] SurgeTankEvaluation evaluate_surge_tank(
    const SurgeTankParameters& parameters,
    const core::ModelState& previous,
    const core::ModelState& candidate,
    double step_s);

class SurgeTankEquationBlockDefinition final
    : public solver::EquationBlockDefinition {
public:
    explicit SurgeTankEquationBlockDefinition(SurgeTankParameters parameters);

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

    [[nodiscard]] const SurgeTankParameters& parameters() const noexcept {
        return parameters_;
    }

private:
    SurgeTankParameters parameters_;
    solver::EquationBlockDescriptor descriptor_;
};

[[nodiscard]] std::shared_ptr<const solver::EquationBlockDefinition>
make_surge_tank_equation_block(SurgeTankParameters parameters);

}  // namespace pts::devices
