#pragma once

namespace pts::physics {

// Heat-transfer area is uniformly distributed over a vertical band. This is
// a geometric contact model, not a boiling/condensation coefficient correlation.
struct VesselHeatContactGeometry {
    double vessel_height_m{};
    double lower_height_m{};
    double upper_height_m{};
    bool operator==(const VesselHeatContactGeometry&) const = default;
};

struct VesselHeatContactEvaluation {
    double liquid_fraction{};
    double d_liquid_fraction_d_alpha{};
};

void validate_vessel_heat_contact(const VesselHeatContactGeometry& geometry);
[[nodiscard]] VesselHeatContactEvaluation evaluate_vessel_heat_contact(
    const VesselHeatContactGeometry& geometry, double void_fraction);

} // namespace pts::physics
