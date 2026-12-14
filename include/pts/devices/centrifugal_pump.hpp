#pragma once

#include "pts/devices/equipment_endpoints.hpp"
#include "pts/devices/rotating_hydraulic_characteristic.hpp"
#include "pts/devices/two_phase_flow_connection.hpp"
#include "pts/solver/equation_block.hpp"

#include <array>
#include <memory>

namespace pts::devices {

struct CentrifugalPumpParameters {
    TwoPhaseFluidEndpoint inlet;
    TwoPhaseFluidEndpoint outlet;
    ShaftPowerEndpoint shaft;
    QuadraticHydraulicCharacteristicParameters characteristic;
    double hydraulic_efficiency{};
    double minimum_liquid_mass_fraction{0.999};
    double maximum_mass_flow_kg_s{};
    double maximum_torque_nm{};
    double nominal_speed_rad_s{};
    // Zero disables cavitation degradation for backward compatibility.
    // When enabled, this is the required NPSH at design speed and flow.
    double design_required_npsh_m{};
    double minimum_cavitation_head_factor{0.1};
    // Explicit NPSHR reference; required for tabulated curves when cavitation
    // is enabled. Zero retains the design-point reference for estimated pumps.
    double npsh_reference_volume_flow_m3_s{};
    double npsh_reference_speed_rad_s{};
    std::size_t mass_flow_device_value{};
    std::size_t torque_device_value{};
};

inline constexpr std::size_t centrifugal_pump_derivative_count = 7U;

struct CentrifugalPumpEvaluation {
    double mass_flow_kg_s{};
    double volume_flow_m3_s{};
    double transmitted_torque_nm{};
    double shaft_speed_rad_s{};
    int operating_quadrant{};
    double uncavitated_head_m{};
    double developed_head_m{};
    double modeled_pressure_rise_pa{};
    double hydraulic_efficiency{};
    double inlet_liquid_enthalpy_j_kg{};
    double outlet_liquid_enthalpy_j_kg{};
    double inlet_liquid_enthalpy_flow_w{};
    double outlet_liquid_enthalpy_flow_w{};
    double hydraulic_power_w{};
    double fluid_energy_power_w{};
    double shaft_power_w{};
    // Unscaled physical power balance. power_residual_w below remains the
    // nominal-speed-scaled torque equation used by the nonlinear solver.
    double shaft_fluid_power_residual_w{};
    double efficiency_loss_w{};
    // Engineering diagnostic, not a hard state-domain predicate: the current
    // fixed-efficiency/low-speed closure is not a validated four-quadrant map.
    bool energy_conversion_valid{true};
    double head_residual_pa{};
    double power_residual_w{};
    double inlet_liquid_mass_fraction{};
    double outlet_liquid_mass_fraction{};
    double inlet_vapor_pressure_pa{};
    double available_npsh_m{};
    double required_npsh_m{};
    double cavitation_head_factor{1.0};
    bool cavitation_active{};
    // Column order: inlet p, inlet liquid h, outlet p, shaft speed,
    // mass flow, transmitted torque, outlet liquid h.
    std::array<double, centrifugal_pump_derivative_count> d_head_residual{};
    std::array<double, centrifugal_pump_derivative_count> d_power_residual{};
    std::array<double, centrifugal_pump_derivative_count>
        d_inlet_liquid_enthalpy_flow{};
    std::array<double, centrifugal_pump_derivative_count>
        d_outlet_liquid_enthalpy_flow{};
};

[[nodiscard]] CentrifugalPumpEvaluation evaluate_centrifugal_pump(
    const CentrifugalPumpParameters& parameters,
    const core::ModelState& candidate);

class CentrifugalPumpEquationBlockDefinition final
    : public solver::EquationBlockDefinition {
public:
    explicit CentrifugalPumpEquationBlockDefinition(
        CentrifugalPumpParameters parameters);

    [[nodiscard]] const solver::EquationBlockDescriptor& descriptor()
        const noexcept override;
    void append_sparsity(
        solver::EquationBlockLocation location,
        const solver::DofLayout& layout,
        std::vector<solver::SparseEntry>& entries) const override;
    [[nodiscard]] std::unique_ptr<solver::CompiledEquationBlock> compile(
        solver::EquationBlockLocation location,
        const solver::CscPattern& pattern) const override;

    [[nodiscard]] const CentrifugalPumpParameters& parameters() const noexcept {
        return parameters_;
    }

private:
    CentrifugalPumpParameters parameters_;
    solver::EquationBlockDescriptor descriptor_;
};

[[nodiscard]] std::shared_ptr<const solver::EquationBlockDefinition>
make_centrifugal_pump_equation_block(CentrifugalPumpParameters parameters);

}  // namespace pts::devices
