#pragma once

#include "pts/core/state.hpp"
#include "pts/solver/assembly.hpp"
#include "pts/thermo/phase_state.hpp"

#include <array>
#include <cstddef>

namespace pts::physics {

enum class DriftFluxMode {
    homogeneous,
    ishii_harmathy,
};

struct DriftFluxParameters {
    DriftFluxMode mode{DriftFluxMode::homogeneous};
};

enum class FlowVariable : std::size_t {
    left_pressure = 0,
    left_void_fraction = 1,
    left_vapor_enthalpy = 2,
    left_liquid_enthalpy = 3,
    right_pressure = 4,
    right_void_fraction = 5,
    right_vapor_enthalpy = 6,
    right_liquid_enthalpy = 7,
    mass_flow = 8,
};

struct FlowPathGeometry {
    double length_m{};
    double hydraulic_diameter_m{};
    double area_m2{};
    double roughness_m{};
    double local_loss_coefficient{};
    // Nominal scale for equation scaling and zero-flow smoothing, not the domain maximum.
    double design_mass_flux_kg_m2_s{5000.0};
    // Signed projection g dot s. For a path directed upward this is negative.
    double axial_gravity_m_s2{};
};

struct HomogeneousFlowInput {
    core::NodeState left;
    core::NodeState right;
    thermo::PhaseState left_vapor;
    thermo::PhaseState left_liquid;
    thermo::PhaseState right_vapor;
    thermo::PhaseState right_liquid;
    double mass_flow_kg_s{};
    double previous_mass_flow_kg_s{};
    double step_s{};
    DriftFluxParameters drift_flux;
    thermo::SaturationState left_saturation;
    thermo::SaturationState right_saturation;
};

struct HomogeneousFlowEvaluation {
    double vapor_mass_flow_kg_s{};
    double liquid_mass_flow_kg_s{};
    double vapor_enthalpy_flow_w{};
    double liquid_enthalpy_flow_w{};
    double pressure_loss_pa{};
    // Partial derivative of pressure loss with respect to the numeric local-loss
    // coefficient used for this evaluation. Device equation blocks use it to
    // assemble cross-Jacobian terms without reimplementing the flow closure.
    double d_pressure_loss_d_local_loss_coefficient{};
    double gravity_pressure_pa{};
    double momentum_residual_pa{};
    double distribution_parameter{1.0};
    double drift_velocity_m_s{};
    double mixture_volumetric_flux_m_s{};
    double vapor_velocity_m_s{};
    double liquid_velocity_m_s{};
    double mass_flux_kg_m2_s{};
    double mixture_density_kg_m3{};
    double mixture_dynamic_viscosity_pa_s{};
    double reynolds_number{};
    double darcy_friction_factor{};
    double inertia_pressure_pa{};

    // Derivatives follow FlowVariable order.
    std::array<double, 9> d_vapor_mass_flow{};
    std::array<double, 9> d_liquid_mass_flow{};
    std::array<double, 9> d_vapor_enthalpy_flow{};
    std::array<double, 9> d_liquid_enthalpy_flow{};
    std::array<double, 9> d_pressure_loss{};
    std::array<double, 9> d_gravity_pressure{};
    std::array<double, 9> d_momentum_residual{};
};

// Darcy-Weisbach distributed and local resistance evaluated from mass flow.
// The density/viscosity partial derivatives let equipment equation blocks
// chain the closure to their own pressure, enthalpy and void-fraction states.
struct DarcyWeisbachResistanceEvaluation {
    double pressure_loss_pa{};
    double reynolds_number{};
    double darcy_friction_factor{};
    double d_pressure_loss_d_density{};
    double d_pressure_loss_d_dynamic_viscosity{};
    double d_pressure_loss_d_mass_flow{};
    double d_pressure_loss_d_local_loss_coefficient{};
};

[[nodiscard]] DarcyWeisbachResistanceEvaluation
evaluate_darcy_weisbach_resistance(
    const FlowPathGeometry& geometry,
    double density_kg_m3,
    double dynamic_viscosity_pa_s,
    double mass_flow_kg_s);

[[nodiscard]] HomogeneousFlowEvaluation evaluate_homogeneous_flow(
    const FlowPathGeometry& geometry,
    const HomogeneousFlowInput& input);

class HomogeneousFlowStencil {
public:
    HomogeneousFlowStencil(
        std::size_t flow,
        solver::FlowConnection connection,
        const solver::CscPattern& pattern);

    // Positive flow is from connection.from_node to connection.to_node.
    void assemble(
        const HomogeneousFlowEvaluation& evaluation,
        solver::SparseSystem& system) const;

private:
    std::array<std::size_t, 4> left_rows_{};
    std::array<std::size_t, 4> right_rows_{};
    std::size_t momentum_row_{};
    std::array<std::size_t, 9> columns_{};
    std::array<std::size_t, 81> endpoint_slots_{};
    std::array<std::size_t, 9> momentum_slots_{};
};

}  // namespace pts::physics
