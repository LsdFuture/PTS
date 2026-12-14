#pragma once

#include "pts/physics/homogeneous_flow.hpp"
#include "pts/physics/regulating_valve.hpp"
#include "pts/devices/connection_regulating_valve.hpp"
#include "pts/physics/vessel_port.hpp"
#include "pts/solver/equation_block.hpp"
#include "pts/thermo/property_backend.hpp"
#include "pts/thermo/phase_state.hpp"

#include <array>
#include <memory>
#include <optional>
#include <string>
#include <vector>

namespace pts::devices {

enum class TwoPhaseFluidEndpointKind {
    network_node,
    equation_block,
};

struct TwoPhaseFluidEndpoint {
    TwoPhaseFluidEndpointKind kind{TwoPhaseFluidEndpointKind::network_node};
    std::string component_id;
    std::string port_id;
    std::size_t node_index{};
    // Compiler-flattened device values and residual rows in
    // [p, alpha, h_g, h_l] / [M_g, M_l, U_g, U_l] order.
    std::array<std::size_t, 4> device_value_indices{};
    std::array<std::size_t, 4> device_equation_indices{};
    std::string fluid_system_id;
    double elevation_m{};
    solver::FluidMedium fluid_medium{solver::FluidMedium::water_steam};
    solver::FluidPhaseCapability fluid_phase_capability{
        solver::FluidPhaseCapability::liquid_vapor};
    // Runtime-only backend selected by this endpoint's fluid_system. It is
    // excluded from model serialization and defaults to SEUIF97 for direct
    // programmatic construction.
    std::shared_ptr<const thermo::PhasePropertyBackend>
        phase_property_backend;
    // General p-T/p-h backend for single-phase transport correlations. It is
    // selected from the same fluid_system and is not serialized separately.
    std::shared_ptr<const thermo::PropertyBackend> property_backend;
};

// Optional regulating-valve characteristic embedded in a physical fluid
// connection.  This is intended for equipment-port-to-equipment-port drain
// and vent lines where inserting artificial network nodes solely to attach a
// separate valve would add nonphysical storage and phase-mixing equations.
// The controller rate limit represents actuator travel; the connection itself
// remains an algebraic hydraulic element with no additional state variable.
struct TwoPhaseFlowConnectionParameters {
    TwoPhaseFluidEndpoint from;
    TwoPhaseFluidEndpoint to;
    physics::FlowPathGeometry geometry;
    physics::DriftFluxParameters drift_flux;
    std::optional<ConnectionRegulatingValveParameters>
        regulating_valve;
    // Compiler-flattened coordinate of this connection's mass-flow unknown.
    std::size_t mass_flow_device_value{};
    // Kernel capability for open nozzles on constant-area stratified vessels.
    // Endpoints map to BULK [p, alpha, hg, hl]; face states and derivatives are
    // computed, not additional unknowns. Source compilation derives this from
    // the vessel definition; packages reject inconsistent connection overrides.
    std::optional<physics::VesselPortGeometry> from_vessel_port;
    std::optional<physics::VesselPortGeometry> to_vessel_port;
    // Relative collection of vapor vs liquid at the from-side tap. 1 = bulk
    // sampling. One conservative flux is used on both ends; no added energy.
    double inlet_vapor_pickup_fraction{1.0};
};

[[nodiscard]] core::NodeState two_phase_fluid_endpoint_state(
    const TwoPhaseFluidEndpoint& endpoint,
    const core::ModelState& state,
    const std::optional<physics::VesselPortGeometry>& vessel_port = std::nullopt);

[[nodiscard]] physics::HomogeneousFlowEvaluation
evaluate_two_phase_flow_connection(
    const TwoPhaseFlowConnectionParameters& parameters,
    const core::ModelState& previous,
    const core::ModelState& candidate,
    double step_s,
    std::optional<double> regulating_valve_opening = std::nullopt);

[[nodiscard]] physics::RegulatingValveEvaluation
evaluate_two_phase_connection_regulating_valve(
    const ConnectionRegulatingValveParameters& parameters,
    double opening);

class TwoPhaseFlowConnectionEquationBlockDefinition final
    : public solver::EquationBlockDefinition {
public:
    explicit TwoPhaseFlowConnectionEquationBlockDefinition(
        TwoPhaseFlowConnectionParameters parameters);

    [[nodiscard]] const solver::EquationBlockDescriptor& descriptor()
        const noexcept override;
    void append_sparsity(
        solver::EquationBlockLocation location,
        const solver::DofLayout& layout,
        std::vector<solver::SparseEntry>& entries) const override;
    [[nodiscard]] std::unique_ptr<solver::CompiledEquationBlock> compile(
        solver::EquationBlockLocation location,
        const solver::CscPattern& pattern) const override;

    [[nodiscard]] const TwoPhaseFlowConnectionParameters& parameters()
        const noexcept {
        return parameters_;
    }

private:
    TwoPhaseFlowConnectionParameters parameters_;
    solver::EquationBlockDescriptor descriptor_;
};

[[nodiscard]] std::shared_ptr<const solver::EquationBlockDefinition>
make_two_phase_flow_connection_equation_block(
    TwoPhaseFlowConnectionParameters parameters);

}  // namespace pts::devices
