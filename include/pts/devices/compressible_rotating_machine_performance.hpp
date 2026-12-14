#pragma once

#include <array>
#include <cstddef>
#include <span>
#include <vector>

namespace pts::devices {

// The lumped compressor/turbine port state represents the map inlet total
// state. Positive speed and mass flow both follow the declared inlet-to-outlet
// direction. Pressure ratio is always outlet pressure divided by inlet
// pressure; the equipment model, rather than the map, defines the shaft-work
// sign.
struct CompressibleRotatingMachineReferenceState {
    double inlet_pressure_pa{};
    double inlet_temperature_k{};
    double mass_flow_kg_s{};
    double speed_rad_s{};
};

struct NormalizedCorrectedOperatingPoint {
    double corrected_speed_ratio{};
    double corrected_mass_flow_ratio{};
    // Coordinate order: inlet pressure, inlet temperature, mass flow, speed.
    std::array<double, 4> d_corrected_speed_ratio{};
    std::array<double, 4> d_corrected_mass_flow_ratio{};
};

[[nodiscard]] NormalizedCorrectedOperatingPoint
evaluate_normalized_corrected_operating_point(
    const CompressibleRotatingMachineReferenceState& reference,
    double inlet_pressure_pa,
    double inlet_temperature_k,
    double mass_flow_kg_s,
    double speed_rad_s);

struct CompressibleRotatingMachineMapEvaluation {
    double pressure_ratio{};
    double isentropic_efficiency{};
    double d_pressure_ratio_d_corrected_speed_ratio{};
    double d_pressure_ratio_d_corrected_mass_flow_ratio{};
    double d_efficiency_d_corrected_speed_ratio{};
    double d_efficiency_d_corrected_mass_flow_ratio{};
};

// A strict rectilinear performance map. Values are row-major with corrected
// speed as the outer axis and corrected mass flow as the inner axis. The map
// rejects extrapolation so surge, choke and low-speed behavior cannot be
// silently invented from the nearest tabulated cell.
class CompressibleRotatingMachinePerformanceMap {
public:
    CompressibleRotatingMachinePerformanceMap(
        std::vector<double> corrected_speed_ratios,
        std::vector<double> corrected_mass_flow_ratios,
        std::vector<double> pressure_ratios,
        std::vector<double> isentropic_efficiencies);

    [[nodiscard]] CompressibleRotatingMachineMapEvaluation evaluate(
        double corrected_speed_ratio,
        double corrected_mass_flow_ratio) const;
    [[nodiscard]] bool contains(
        double corrected_speed_ratio,
        double corrected_mass_flow_ratio) const noexcept;

    [[nodiscard]] std::span<const double> corrected_speed_ratios()
        const noexcept {
        return corrected_speed_ratios_;
    }
    [[nodiscard]] std::span<const double> corrected_mass_flow_ratios()
        const noexcept {
        return corrected_mass_flow_ratios_;
    }
    [[nodiscard]] std::span<const double> pressure_ratios() const noexcept {
        return pressure_ratios_;
    }
    [[nodiscard]] std::span<const double> isentropic_efficiencies()
        const noexcept {
        return isentropic_efficiencies_;
    }

private:
    std::vector<double> corrected_speed_ratios_;
    std::vector<double> corrected_mass_flow_ratios_;
    std::vector<double> pressure_ratios_;
    std::vector<double> isentropic_efficiencies_;
};

}  // namespace pts::devices
