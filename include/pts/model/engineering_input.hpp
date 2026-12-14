#pragma once

#include "pts/core/state.hpp"
#include "pts/thermo/phase_state.hpp"
#include "pts/thermo/property_backend.hpp"

#include <stdexcept>
#include <string_view>

#include <nlohmann/json.hpp>

namespace pts::model {

class EngineeringInputError : public std::runtime_error {
public:
    using std::runtime_error::runtime_error;
};

// Resolves one of the supported engineering input bases to the canonical
// five-equation node state (p, alpha, h_g, h_l). Supported bases are:
//   phase_ph                    : p, alpha, h_g, h_l
//   pressure_temperature        : p, T for a stable pure phase
//   pressure_void_fraction      : p, alpha at saturation equilibrium
//   pressure_void_phase_temperatures: p, alpha, T_g, T_l
//   pressure_equilibrium_quality: p, equilibrium vapor mass fraction x
// The state_basis field is optional for legacy phase_ph input and otherwise
// must agree with the supplied engineering fields.
[[nodiscard]] core::NodeState resolve_node_state_input(
    const nlohmann::json& input,
    std::string_view context);
[[nodiscard]] core::NodeState resolve_node_state_input(
    const nlohmann::json& input,
    std::string_view context,
    const thermo::PropertyBackend& properties,
    const thermo::PhasePropertyBackend& phase_properties);

// Resolves a single-phase engineering state to the pressure-enthalpy
// coordinates used by compressible equation blocks. New model sources should
// use pressure_temperature. pressure_specific_enthalpy remains available for
// imported or advanced initial states.
[[nodiscard]] thermo::PressureEnthalpyPoint resolve_single_phase_state_input(
    const nlohmann::json& input,
    std::string_view context,
    const thermo::PropertyBackend& properties);

// Converts a phase-qualified water/steam p-T state to the phase-specific
// enthalpy used by equipment internal coordinates. Unlike a generic p-T
// state, this remains unambiguous on the saturation line because the caller
// explicitly supplies the liquid or vapor phase.
[[nodiscard]] double resolve_phase_specific_enthalpy_input(
    double pressure_pa,
    double temperature_k,
    thermo::Phase phase,
    std::string_view context,
    const thermo::PhasePropertyBackend& properties);

// Engineering model files use rpm for rotational speed. The equation
// system remains in rad/s, so compile-time input conversion keeps the solver
// and serialized package contract unchanged.
[[nodiscard]] double rotational_speed_rpm_to_rad_s(double speed_rpm);
[[nodiscard]] double rotational_speed_rad_s_to_rpm(double speed_rad_s);
[[nodiscard]] double resolve_rotational_speed_rad_s_input(
    const nlohmann::json& input,
    std::string_view rpm_field,
    std::string_view legacy_rad_s_field,
    std::string_view context);

// Returns alpha*rho_g + (1-alpha)*rho_l for the canonical node state.
[[nodiscard]] double node_mixture_density_kg_m3(
    const core::NodeState& state);
[[nodiscard]] double node_mixture_density_kg_m3(
    const core::NodeState& state,
    const thermo::PhasePropertyBackend& properties);

// Accepts exactly one of mass_flow_kg_s or mixture_velocity_m_s. Velocity is
// the signed mixture volumetric-average velocity along the compiled flow-path
// direction and is converted using the supplied reference node density.
[[nodiscard]] double resolve_mass_flow_input(
    const nlohmann::json& input,
    double area_m2,
    const core::NodeState& reference_node_state,
    std::string_view context);
[[nodiscard]] double resolve_mass_flow_input(
    const nlohmann::json& input,
    double area_m2,
    const core::NodeState& reference_node_state,
    std::string_view context,
    const thermo::PhasePropertyBackend& properties);

}  // namespace pts::model
