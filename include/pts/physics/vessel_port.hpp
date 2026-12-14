#pragma once

#include "pts/core/state.hpp"
#include "pts/thermo/phase_state.hpp"

#include <array>

namespace pts::physics {

// Horizontal circular opening in a vertical constant-cross-section vessel.
// Height is measured from the vessel bottom. The whole opening must be inside
// the vessel. This is an OPEN nozzle, not a float trap or phase-selective valve.
struct VesselPortGeometry {
    double vessel_height_m{};
    double center_height_m{};
    double diameter_m{};
    bool operator==(const VesselPortGeometry&) const = default;
};

void validate_vessel_port_geometry(const VesselPortGeometry& geometry);

struct VesselPortEvaluation {
    double liquid_level_m{};
    double vapor_area_fraction{};
    double port_pressure_pa{};
    // Aperture-area average of max(level-z, 0), including the dry area.
    double liquid_head_integral_m{};
    // Derivatives against bulk [p, alpha, h_g, h_l]. Under the homogeneous
    // face approximation vapor area fraction is the port void fraction.
    std::array<double, 4> d_vapor_area_fraction{};
    std::array<double, 4> d_port_pressure{};
};

// Horizontal phase interface, no entrainment, no closure of the nozzle on
// uncovering. Uses existing phase properties; performs no property queries.
// Pressure is referenced to the phase interface and includes both phase heads.
[[nodiscard]] VesselPortEvaluation evaluate_vessel_port(
    const VesselPortGeometry& geometry,
    const core::NodeState& bulk,
    const thermo::PhaseState& vapor,
    const thermo::PhaseState& liquid);

} // namespace pts::physics
