#pragma once

#include "pts/devices/single_phase_compressible_control_volume.hpp"
#include "pts/devices/connection_regulating_valve.hpp"
#include <optional>

#include <array>
#include <memory>
#include <string>

namespace pts::devices {

struct SinglePhaseCompressibleFluidEndpoint {
    std::string component_id;
    std::string port_id;
    std::string fluid_system_id;
    // Compiler-flattened coordinates in [pressure, specific enthalpy] and
    // receiving rows in [total mass, total internal energy] order.
    std::array<std::size_t, 2> device_value_indices{};
    std::array<std::size_t, 2> device_equation_indices{};
    // A liquid-only adapter into the four-coordinate water/steam kernel
    // receives fluxes in the liquid mass/energy rows.  The companion
    // vapor rows are recorded so phase-mode row combinations can reserve
    // the same sparse columns without introducing duplicate state.
    bool liquid_two_phase_adapter{};
    std::array<std::size_t, 2> companion_device_equation_indices{};
    double elevation_m{};
    solver::FluidMedium fluid_medium{solver::FluidMedium::unspecified};
    solver::FluidPhaseCapability fluid_phase_capability{
        solver::FluidPhaseCapability::none};
    std::shared_ptr<const thermo::PropertyBackend> property_backend;
};

struct SinglePhaseCompressibleFlowConnectionParameters {
    SinglePhaseCompressibleFluidEndpoint from;
    SinglePhaseCompressibleFluidEndpoint to;
    double flow_inertia_pa_s2_kg{};
    double linear_resistance_pa_s_kg{};
    double upwind_smoothing_mass_flow_kg_s{};
    double maximum_mass_flow_kg_s{};
    // Required positive flow area only when the optional valve is installed.
    double valve_flow_area_m2{};
    std::optional<ConnectionRegulatingValveParameters> regulating_valve;
    // Compiler-flattened coordinate of the connection mass-flow state.
    std::size_t mass_flow_device_value{};
};

struct SinglePhaseCompressibleFlowEvaluation {
    double mass_flow_kg_s{};
    double enthalpy_flow_w{};
    double momentum_residual_pa{};
    double valve_pressure_loss_pa{};
    // Derivatives use [from p, from h, to p, to h, mass flow].
    std::array<double, 5> d_mass_flow{};
    std::array<double, 5> d_enthalpy_flow{};
    std::array<double, 5> d_momentum_residual{};
};

[[nodiscard]] SinglePhaseCompressibleState
single_phase_compressible_endpoint_state(
    const SinglePhaseCompressibleFluidEndpoint& endpoint,
    const core::ModelState& state);

[[nodiscard]] SinglePhaseCompressibleFlowEvaluation
evaluate_single_phase_compressible_flow_connection(
    const SinglePhaseCompressibleFlowConnectionParameters& parameters,
    const core::ModelState& previous,
    const core::ModelState& candidate,
    double step_s,
    std::optional<double> regulating_valve_opening = std::nullopt);

class SinglePhaseCompressibleFlowConnectionEquationBlockDefinition final
    : public solver::EquationBlockDefinition {
public:
    explicit SinglePhaseCompressibleFlowConnectionEquationBlockDefinition(
        SinglePhaseCompressibleFlowConnectionParameters parameters);

    [[nodiscard]] const solver::EquationBlockDescriptor& descriptor()
        const noexcept override;
    void append_sparsity(
        solver::EquationBlockLocation location,
        const solver::DofLayout& layout,
        std::vector<solver::SparseEntry>& entries) const override;
    [[nodiscard]] std::unique_ptr<solver::CompiledEquationBlock> compile(
        solver::EquationBlockLocation location,
        const solver::CscPattern& pattern) const override;

    [[nodiscard]] const SinglePhaseCompressibleFlowConnectionParameters&
    parameters() const noexcept {
        return parameters_;
    }

private:
    SinglePhaseCompressibleFlowConnectionParameters parameters_;
    solver::EquationBlockDescriptor descriptor_;
};

[[nodiscard]] std::shared_ptr<const solver::EquationBlockDefinition>
make_single_phase_compressible_flow_connection_equation_block(
    SinglePhaseCompressibleFlowConnectionParameters parameters);

}  // namespace pts::devices
