#pragma once

#include "pts/devices/compressible_rotating_machine_performance.hpp"
#include "pts/devices/equipment_endpoints.hpp"
#include "pts/devices/single_phase_compressible_flow_connection.hpp"
#include "pts/solver/equation_block.hpp"

#include <array>
#include <memory>

namespace pts::devices {

struct CompressibleGasTurbineParameters {
    SinglePhaseCompressibleFluidEndpoint inlet;
    SinglePhaseCompressibleFluidEndpoint outlet;
    ShaftPowerEndpoint shaft;
    CompressibleRotatingMachinePerformanceMap performance_map;
    CompressibleRotatingMachineReferenceState reference_state;
    double mechanical_efficiency{};
    double maximum_mass_flow_kg_s{};
    double maximum_torque_nm{};
    std::size_t mass_flow_device_value{};
    std::size_t torque_device_value{};
};

inline constexpr std::size_t compressible_gas_turbine_derivative_count = 6U;

struct CompressibleGasTurbineEvaluation {
    double mass_flow_kg_s{};
    double transmitted_torque_nm{};
    double shaft_speed_rad_s{};
    double inlet_pressure_pa{};
    double inlet_temperature_k{};
    double inlet_specific_enthalpy_j_kg{};
    double outlet_pressure_pa{};
    double modeled_pressure_ratio{};
    double modeled_outlet_pressure_pa{};
    double corrected_speed_ratio{};
    double corrected_mass_flow_ratio{};
    double isentropic_efficiency{};
    double isentropic_specific_work_j_kg{};
    double actual_specific_work_j_kg{};
    double modeled_outlet_specific_enthalpy_j_kg{};
    double inlet_enthalpy_flow_w{};
    double outlet_enthalpy_flow_w{};
    double fluid_power_w{};
    double delivered_shaft_power_w{};
    double shaft_power_w{};
    double mechanical_loss_w{};
    double pressure_ratio_residual_pa{};
    double shaft_power_residual_w{};
    // Column order: inlet p, inlet h, outlet p, shaft speed, mass flow,
    // transmitted torque.
    std::array<double, compressible_gas_turbine_derivative_count>
        d_pressure_ratio_residual{};
    std::array<double, compressible_gas_turbine_derivative_count>
        d_shaft_power_residual{};
    std::array<double, compressible_gas_turbine_derivative_count>
        d_inlet_enthalpy_flow{};
    std::array<double, compressible_gas_turbine_derivative_count>
        d_outlet_enthalpy_flow{};
};

// First executable gas-turbine scope: fixed-composition He-Xe, calorically
// perfect ideal gas, positive speed and positive inlet-to-outlet flow inside
// the supplied performance-map domain. It deliberately rejects startup,
// windmilling, reverse flow and map extrapolation.
[[nodiscard]] CompressibleGasTurbineEvaluation
evaluate_compressible_gas_turbine(
    const CompressibleGasTurbineParameters& parameters,
    const core::ModelState& candidate);

class CompressibleGasTurbineEquationBlockDefinition final
    : public solver::EquationBlockDefinition {
public:
    explicit CompressibleGasTurbineEquationBlockDefinition(
        CompressibleGasTurbineParameters parameters);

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

    [[nodiscard]] const CompressibleGasTurbineParameters& parameters()
        const noexcept {
        return parameters_;
    }

private:
    CompressibleGasTurbineParameters parameters_;
    solver::EquationBlockDescriptor descriptor_;
};

[[nodiscard]] std::shared_ptr<const solver::EquationBlockDefinition>
make_compressible_gas_turbine_equation_block(
    CompressibleGasTurbineParameters parameters);

}  // namespace pts::devices
