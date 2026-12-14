#pragma once

#include <cstddef>

namespace pts::physics {

enum class SinglePhaseHeatTransferModel {
    design_point_power_law,
    reynolds_prandtl,
};

// Transport properties and their pressure-enthalpy derivatives at the local
// bulk state.  The correlation remains independent of any particular fluid
// property backend.
struct SinglePhaseTransportState {
    double dynamic_viscosity_pa_s{};
    double thermal_conductivity_w_m_k{};
    double specific_heat_cp_j_kg_k{};
    double d_viscosity_d_pressure_at_enthalpy{};
    double d_viscosity_d_enthalpy_at_pressure{};
    double d_conductivity_d_pressure_at_enthalpy{};
    double d_conductivity_d_enthalpy_at_pressure{};
    double d_specific_heat_cp_d_pressure_at_enthalpy{};
    double d_specific_heat_cp_d_enthalpy_at_pressure{};
};

struct SinglePhaseForcedConvectionParameters {
    double design_mass_flow_kg_s{};
    double flow_area_m2{};
    double hydraulic_diameter_m{};
    double minimum_multiplier{0.05};
    double maximum_multiplier{5.0};
};

struct SinglePhaseForcedConvectionEvaluation {
    double reynolds_number{};
    double prandtl_number{};
    double nusselt_number{};
    double conductance_multiplier{1.0};
    double d_multiplier_d_mass_flow{};
    double d_multiplier_d_pressure_at_enthalpy{};
    double d_multiplier_d_enthalpy_at_pressure{};
    bool multiplier_limited{};
};

// Evaluates a smooth laminar-to-turbulent internal-flow correlation.  The
// returned multiplier is normalized to exactly one at the design mass flow
// and reference transport state, so an existing design conductance remains
// authoritative.
[[nodiscard]] SinglePhaseForcedConvectionEvaluation
evaluate_single_phase_forced_convection(
    const SinglePhaseForcedConvectionParameters& parameters,
    double mass_flow_kg_s,
    const SinglePhaseTransportState& current,
    const SinglePhaseTransportState& reference);

}  // namespace pts::physics
