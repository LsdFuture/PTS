#include "pts/physics/vessel_port.hpp"

#include <algorithm>
#include <cmath>
#include <numbers>
#include <stdexcept>

namespace pts::physics {

void validate_vessel_port_geometry(const VesselPortGeometry& geometry) {
    const double radius = geometry.diameter_m * 0.5;
    if (!std::isfinite(geometry.vessel_height_m) || geometry.vessel_height_m <= 0 ||
        !std::isfinite(radius) || radius <= 0 ||
        !std::isfinite(geometry.center_height_m) ||
        geometry.center_height_m < radius ||
        geometry.center_height_m + radius > geometry.vessel_height_m) {
        throw std::invalid_argument("vessel port opening must be inside a positive constant-area vessel");
    }
}

VesselPortEvaluation evaluate_vessel_port(
    const VesselPortGeometry& geometry, const core::NodeState& bulk,
    const thermo::PhaseState& vapor, const thermo::PhaseState& liquid) {
    validate_vessel_port_geometry(geometry);
    const double radius = geometry.diameter_m * 0.5;
    if (!std::isfinite(bulk.pressure_pa) || bulk.pressure_pa <= 0 ||
        !std::isfinite(bulk.void_fraction) || bulk.void_fraction < 0 || bulk.void_fraction > 1) {
        throw std::invalid_argument("vessel port geometry or bulk state is outside its domain");
    }
    for (const auto* phase : {&vapor, &liquid}) {
        if (!std::isfinite(phase->density_kg_m3) || phase->density_kg_m3 <= 0 ||
            !std::isfinite(phase->d_density_d_pressure) ||
            !std::isfinite(phase->d_density_d_enthalpy)) {
            throw std::invalid_argument("vessel port phase density or derivative is invalid");
        }
    }
    if (liquid.density_kg_m3 < vapor.density_kg_m3)
        throw std::invalid_argument("stratified vessel requires liquid density not below vapor density");
    const double level = geometry.vessel_height_m * (1.0 - bulk.void_fraction);
    const double offset = level - geometry.center_height_m;
    const double ratio = offset / radius;
    double liquid_fraction = 0, d_fraction_d_level = 0, liquid_head = 0;
    if (ratio >= 1.0) {
        liquid_fraction = 1.0;
        liquid_head = offset;
    } else if (ratio > -1.0) {
        const double chord = std::sqrt(std::max(0.0, 1.0 - ratio * ratio));
        // Exact circular-segment area and its first height moment. Clamping
        // protects roundoff in geometry, not inventory or transported mass.
        liquid_fraction = std::clamp(0.5 +
            (std::asin(ratio) + ratio * chord) / std::numbers::pi, 0.0, 1.0);
        d_fraction_d_level = 2.0 * chord / (std::numbers::pi * radius);
        liquid_head = std::max(0.0, radius * (ratio * liquid_fraction +
            2.0 * chord * chord * chord / (3.0 * std::numbers::pi)));
    }
    const double vapor_head = offset - liquid_head;
    constexpr double gravity = 9.80665;
    const double pressure = bulk.pressure_pa + gravity *
        (liquid.density_kg_m3 * liquid_head + vapor.density_kg_m3 * vapor_head);
    if (!std::isfinite(pressure) || pressure <= 0)
        throw std::out_of_range("vessel port hydrostatic pressure is not positive");
    return {
        .liquid_level_m = level,
        .vapor_area_fraction = 1.0 - liquid_fraction,
        .port_pressure_pa = pressure,
        .liquid_head_integral_m = liquid_head,
        .d_vapor_area_fraction = {0.0, geometry.vessel_height_m * d_fraction_d_level, 0.0, 0.0},
        .d_port_pressure = {
            1.0 + gravity * (liquid.d_density_d_pressure * liquid_head +
                            vapor.d_density_d_pressure * vapor_head),
            -gravity * geometry.vessel_height_m *
                (liquid.density_kg_m3 * liquid_fraction + vapor.density_kg_m3 * (1.0 - liquid_fraction)),
            gravity * vapor.d_density_d_enthalpy * vapor_head,
            gravity * liquid.d_density_d_enthalpy * liquid_head},
    };
}
} // namespace pts::physics
