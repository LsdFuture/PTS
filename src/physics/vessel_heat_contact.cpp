#include "pts/physics/vessel_heat_contact.hpp"

#include <cmath>
#include <stdexcept>

namespace pts::physics {

void validate_vessel_heat_contact(const VesselHeatContactGeometry& geometry) {
    if (!std::isfinite(geometry.vessel_height_m) || geometry.vessel_height_m <= 0 ||
        !std::isfinite(geometry.lower_height_m) || geometry.lower_height_m < 0 ||
        !std::isfinite(geometry.upper_height_m) ||
        geometry.upper_height_m <= geometry.lower_height_m ||
        geometry.upper_height_m > geometry.vessel_height_m) {
        throw std::invalid_argument("heat-contact band must lie inside a positive constant-area vessel");
    }
}

VesselHeatContactEvaluation evaluate_vessel_heat_contact(
    const VesselHeatContactGeometry& geometry, const double void_fraction) {
    validate_vessel_heat_contact(geometry);
    if (!std::isfinite(void_fraction) || void_fraction < 0 || void_fraction > 1)
        throw std::invalid_argument("heat-contact void fraction is outside [0,1]");
    const double level = geometry.vessel_height_m * (1 - void_fraction);
    if (level <= geometry.lower_height_m) return {0, 0};
    if (level >= geometry.upper_height_m) return {1, 0};
    const double span = geometry.upper_height_m - geometry.lower_height_m;
    return {(level - geometry.lower_height_m) / span, -geometry.vessel_height_m / span};
}

} // namespace pts::physics
