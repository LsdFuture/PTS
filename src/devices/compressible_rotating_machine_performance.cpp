#include "pts/devices/compressible_rotating_machine_performance.hpp"

#include <algorithm>
#include <cmath>
#include <stdexcept>
#include <utility>

namespace pts::devices {
namespace {

void validate_axis(const std::span<const double> values) {
    if (values.size() < 2U || !std::isfinite(values.front()) ||
        values.front() <= 0.0) {
        throw std::invalid_argument(
            "compressible rotating-machine map axis is invalid");
    }
    for (std::size_t index = 1U; index < values.size(); ++index) {
        if (!std::isfinite(values[index]) ||
            values[index] <= values[index - 1U]) {
            throw std::invalid_argument(
                "compressible rotating-machine map axis must be finite and "
                "strictly increasing");
        }
    }
}

std::size_t lower_cell(
    const std::span<const double> axis,
    const double coordinate) {
    const auto upper = std::upper_bound(axis.begin(), axis.end(), coordinate);
    if (upper == axis.begin() || upper == axis.end()) {
        return coordinate == axis.back() ? axis.size() - 2U : 0U;
    }
    return static_cast<std::size_t>(upper - axis.begin() - 1);
}

struct BilinearValue {
    double value{};
    double d_value_dx{};
    double d_value_dy{};
};

BilinearValue interpolate(
    const std::span<const double> x_axis,
    const std::span<const double> y_axis,
    const std::span<const double> values,
    const double x,
    const double y) {
    const std::size_t ix = lower_cell(x_axis, x);
    const std::size_t iy = lower_cell(y_axis, y);
    const double dx = x_axis[ix + 1U] - x_axis[ix];
    const double dy = y_axis[iy + 1U] - y_axis[iy];
    const double tx = (x - x_axis[ix]) / dx;
    const double ty = (y - y_axis[iy]) / dy;
    const auto at = [&](const std::size_t x_index,
                        const std::size_t y_index) {
        return values[x_index * y_axis.size() + y_index];
    };
    const double v00 = at(ix, iy);
    const double v01 = at(ix, iy + 1U);
    const double v10 = at(ix + 1U, iy);
    const double v11 = at(ix + 1U, iy + 1U);
    return {
        .value =
            (1.0 - tx) * ((1.0 - ty) * v00 + ty * v01) +
            tx * ((1.0 - ty) * v10 + ty * v11),
        .d_value_dx =
            ((1.0 - ty) * (v10 - v00) + ty * (v11 - v01)) / dx,
        .d_value_dy =
            ((1.0 - tx) * (v01 - v00) + tx * (v11 - v10)) / dy,
    };
}

}  // namespace

NormalizedCorrectedOperatingPoint
evaluate_normalized_corrected_operating_point(
    const CompressibleRotatingMachineReferenceState& reference,
    const double inlet_pressure_pa,
    const double inlet_temperature_k,
    const double mass_flow_kg_s,
    const double speed_rad_s) {
    if (!std::isfinite(reference.inlet_pressure_pa) ||
        reference.inlet_pressure_pa <= 0.0 ||
        !std::isfinite(reference.inlet_temperature_k) ||
        reference.inlet_temperature_k <= 0.0 ||
        !std::isfinite(reference.mass_flow_kg_s) ||
        reference.mass_flow_kg_s <= 0.0 ||
        !std::isfinite(reference.speed_rad_s) ||
        reference.speed_rad_s <= 0.0 ||
        !std::isfinite(inlet_pressure_pa) || inlet_pressure_pa <= 0.0 ||
        !std::isfinite(inlet_temperature_k) || inlet_temperature_k <= 0.0 ||
        !std::isfinite(mass_flow_kg_s) || mass_flow_kg_s <= 0.0 ||
        !std::isfinite(speed_rad_s) || speed_rad_s <= 0.0) {
        throw std::invalid_argument(
            "corrected operating-point state is outside the positive-flow "
            "domain");
    }

    const double speed_temperature_factor =
        std::sqrt(reference.inlet_temperature_k / inlet_temperature_k);
    const double flow_temperature_factor =
        std::sqrt(inlet_temperature_k / reference.inlet_temperature_k);
    NormalizedCorrectedOperatingPoint result{
        .corrected_speed_ratio =
            speed_rad_s / reference.speed_rad_s * speed_temperature_factor,
        .corrected_mass_flow_ratio =
            mass_flow_kg_s / reference.mass_flow_kg_s *
            flow_temperature_factor *
            reference.inlet_pressure_pa / inlet_pressure_pa,
    };
    result.d_corrected_speed_ratio[1] =
        -0.5 * result.corrected_speed_ratio / inlet_temperature_k;
    result.d_corrected_speed_ratio[3] =
        speed_temperature_factor / reference.speed_rad_s;
    result.d_corrected_mass_flow_ratio[0] =
        -result.corrected_mass_flow_ratio / inlet_pressure_pa;
    result.d_corrected_mass_flow_ratio[1] =
        0.5 * result.corrected_mass_flow_ratio / inlet_temperature_k;
    result.d_corrected_mass_flow_ratio[2] =
        flow_temperature_factor * reference.inlet_pressure_pa /
        (reference.mass_flow_kg_s * inlet_pressure_pa);
    return result;
}

CompressibleRotatingMachinePerformanceMap::
    CompressibleRotatingMachinePerformanceMap(
        std::vector<double> corrected_speed_ratios,
        std::vector<double> corrected_mass_flow_ratios,
        std::vector<double> pressure_ratios,
        std::vector<double> isentropic_efficiencies)
    : corrected_speed_ratios_(std::move(corrected_speed_ratios)),
      corrected_mass_flow_ratios_(std::move(corrected_mass_flow_ratios)),
      pressure_ratios_(std::move(pressure_ratios)),
      isentropic_efficiencies_(std::move(isentropic_efficiencies)) {
    validate_axis(corrected_speed_ratios_);
    validate_axis(corrected_mass_flow_ratios_);
    const std::size_t expected =
        corrected_speed_ratios_.size() * corrected_mass_flow_ratios_.size();
    if (pressure_ratios_.size() != expected ||
        isentropic_efficiencies_.size() != expected) {
        throw std::invalid_argument(
            "compressible rotating-machine map table shape is invalid");
    }
    for (const double ratio : pressure_ratios_) {
        if (!std::isfinite(ratio) || ratio <= 0.0) {
            throw std::invalid_argument(
                "compressible rotating-machine pressure ratio is invalid");
        }
    }
    for (const double efficiency : isentropic_efficiencies_) {
        if (!std::isfinite(efficiency) || efficiency <= 0.0 ||
            efficiency > 1.0) {
            throw std::invalid_argument(
                "compressible rotating-machine efficiency is invalid");
        }
    }
}

bool CompressibleRotatingMachinePerformanceMap::contains(
    const double corrected_speed_ratio,
    const double corrected_mass_flow_ratio) const noexcept {
    return std::isfinite(corrected_speed_ratio) &&
        std::isfinite(corrected_mass_flow_ratio) &&
        corrected_speed_ratio >= corrected_speed_ratios_.front() &&
        corrected_speed_ratio <= corrected_speed_ratios_.back() &&
        corrected_mass_flow_ratio >= corrected_mass_flow_ratios_.front() &&
        corrected_mass_flow_ratio <= corrected_mass_flow_ratios_.back();
}

CompressibleRotatingMachineMapEvaluation
CompressibleRotatingMachinePerformanceMap::evaluate(
    const double corrected_speed_ratio,
    const double corrected_mass_flow_ratio) const {
    if (!contains(corrected_speed_ratio, corrected_mass_flow_ratio)) {
        throw std::out_of_range(
            "compressible rotating-machine operating point is outside the "
            "tabulated map domain");
    }
    const BilinearValue pressure = interpolate(
        corrected_speed_ratios_, corrected_mass_flow_ratios_,
        pressure_ratios_, corrected_speed_ratio, corrected_mass_flow_ratio);
    const BilinearValue efficiency = interpolate(
        corrected_speed_ratios_, corrected_mass_flow_ratios_,
        isentropic_efficiencies_, corrected_speed_ratio,
        corrected_mass_flow_ratio);
    return {
        .pressure_ratio = pressure.value,
        .isentropic_efficiency = efficiency.value,
        .d_pressure_ratio_d_corrected_speed_ratio = pressure.d_value_dx,
        .d_pressure_ratio_d_corrected_mass_flow_ratio = pressure.d_value_dy,
        .d_efficiency_d_corrected_speed_ratio = efficiency.d_value_dx,
        .d_efficiency_d_corrected_mass_flow_ratio = efficiency.d_value_dy,
    };
}

}  // namespace pts::devices
