#pragma once

namespace pts::physics {

// Numerical admissibility bound, distinct from the model's design/smoothing scale.
inline constexpr double maximum_allowed_mass_flux_kg_m2_s = 1.0e6;

}  // namespace pts::physics
