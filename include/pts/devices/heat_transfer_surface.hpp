#pragma once

#include <cmath>
#include <cstddef>
#include <stdexcept>

namespace pts::devices {

// Optional engineering geometry for a two-sided heat-transfer device.
// The design conductances remain the effective fluid-to-wall values at the
// reference condition.  The clean-film conductance is reconstructed after
// subtracting fouling and one half of the wall resistance from each side, so
// enabling this model does not move the design point.
struct TwoSideHeatTransferGeometry {
    double first_side_area_m2{};
    double second_side_area_m2{};
    double first_side_fouling_resistance_m2_k_w{};
    double second_side_fouling_resistance_m2_k_w{};
    double wall_thermal_resistance_k_w{};
};

struct HeatTransferSurfaceEvaluation {
    double effective_segment_conductance_w_k{};
    double film_heat_transfer_coefficient_w_m2_k{};
    // Derivative of effective segment conductance with respect to the
    // correlation multiplier.
    double d_conductance_d_multiplier_w_k{};
};

inline void validate_two_side_heat_transfer_geometry(
    const TwoSideHeatTransferGeometry& geometry,
    const double first_design_conductance_w_k,
    const double second_design_conductance_w_k) {
    const auto finite_nonnegative = [](const double value) {
        return std::isfinite(value) && value >= 0.0;
    };
    if (!std::isfinite(geometry.first_side_area_m2) ||
        !std::isfinite(geometry.second_side_area_m2) ||
        geometry.first_side_area_m2 <= 0.0 ||
        geometry.second_side_area_m2 <= 0.0 ||
        !finite_nonnegative(
            geometry.first_side_fouling_resistance_m2_k_w) ||
        !finite_nonnegative(
            geometry.second_side_fouling_resistance_m2_k_w) ||
        !finite_nonnegative(geometry.wall_thermal_resistance_k_w)) {
        throw std::invalid_argument(
            "heat-transfer areas and thermal resistances are invalid");
    }
    const double first_extra_resistance =
        geometry.first_side_fouling_resistance_m2_k_w /
            geometry.first_side_area_m2 +
        0.5 * geometry.wall_thermal_resistance_k_w;
    const double second_extra_resistance =
        geometry.second_side_fouling_resistance_m2_k_w /
            geometry.second_side_area_m2 +
        0.5 * geometry.wall_thermal_resistance_k_w;
    if (!std::isfinite(first_design_conductance_w_k) ||
        !std::isfinite(second_design_conductance_w_k) ||
        first_design_conductance_w_k <= 0.0 ||
        second_design_conductance_w_k <= 0.0 ||
        first_extra_resistance >= 1.0 / first_design_conductance_w_k ||
        second_extra_resistance >= 1.0 / second_design_conductance_w_k) {
        throw std::invalid_argument(
            "configured wall and fouling resistance leaves no positive "
            "clean-film resistance at the design point");
    }
}

inline HeatTransferSurfaceEvaluation evaluate_heat_transfer_surface(
    const double design_effective_conductance_w_k,
    const std::size_t segment_count,
    const double multiplier,
    const double area_m2,
    const double fouling_resistance_m2_k_w,
    const double allocated_wall_thermal_resistance_k_w) {
    if (!std::isfinite(design_effective_conductance_w_k) ||
        design_effective_conductance_w_k <= 0.0 || segment_count == 0U ||
        !std::isfinite(multiplier) || multiplier <= 0.0 ||
        !std::isfinite(area_m2) || area_m2 <= 0.0 ||
        !std::isfinite(fouling_resistance_m2_k_w) ||
        fouling_resistance_m2_k_w < 0.0 ||
        !std::isfinite(allocated_wall_thermal_resistance_k_w) ||
        allocated_wall_thermal_resistance_k_w < 0.0) {
        throw std::invalid_argument(
            "heat-transfer surface evaluation parameters are invalid");
    }
    const double extra_total_resistance_k_w =
        fouling_resistance_m2_k_w / area_m2 +
        allocated_wall_thermal_resistance_k_w;
    const double clean_film_design_resistance_k_w =
        1.0 / design_effective_conductance_w_k -
        extra_total_resistance_k_w;
    if (!std::isfinite(clean_film_design_resistance_k_w) ||
        clean_film_design_resistance_k_w <= 0.0) {
        throw std::invalid_argument(
            "heat-transfer surface design resistance is not positive");
    }
    const double clean_film_design_conductance_w_k =
        1.0 / clean_film_design_resistance_k_w;
    const double segments = static_cast<double>(segment_count);
    const double clean_film_segment_conductance_w_k =
        clean_film_design_conductance_w_k * multiplier / segments;
    const double effective_segment_conductance_w_k = 1.0 /
        (1.0 / clean_film_segment_conductance_w_k +
         segments * extra_total_resistance_k_w);
    const double derivative_ratio =
        effective_segment_conductance_w_k /
        clean_film_segment_conductance_w_k;
    return {
        .effective_segment_conductance_w_k =
            effective_segment_conductance_w_k,
        .film_heat_transfer_coefficient_w_m2_k =
            clean_film_design_conductance_w_k * multiplier / area_m2,
        .d_conductance_d_multiplier_w_k =
            derivative_ratio * derivative_ratio *
            clean_film_design_conductance_w_k / segments,
    };
}

inline double segment_overall_conductance_w_k(
    const double first_side_conductance_w_k,
    const double second_side_conductance_w_k) {
    return 1.0 /
        (1.0 / first_side_conductance_w_k +
         1.0 / second_side_conductance_w_k);
}

}  // namespace pts::devices
