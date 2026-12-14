#pragma once

#include <vector>

namespace pts::devices {

enum class PumpCharacteristicMode { design_point, single_speed_curve, multi_speed_curves };

struct PumpSpeedCurve {
    double speed_rad_s{};
    std::vector<double> volume_flow_m3_s;
    std::vector<double> head_m;
    std::vector<double> hydraulic_efficiency;
    // Prepared once when the equation block is constructed, not per cycle.
    std::vector<double> head_slopes;
    std::vector<double> efficiency_slopes;
};

// Minimal differentiable four-quadrant affinity-law characteristic shared by
// centrifugal pumps. Positive speed/flow denotes the declared pump direction;
// negative values cover reverse rotation and reverse flow. At nominal speed
// and design volume flow the returned head equals the design head. The shutoff
// ratio controls the zero-flow head in either direction of rotation.
struct QuadraticHydraulicCharacteristicParameters {
    double design_volume_flow_m3_s{};
    double design_head_m{};
    double design_speed_rad_s{};
    double shutoff_head_ratio{};
    PumpCharacteristicMode mode{PumpCharacteristicMode::design_point};
    bool affinity_scaling{true};
    std::vector<PumpSpeedCurve> curves;
};

struct QuadraticHydraulicCharacteristicEvaluation {
    double speed_ratio{};
    double volume_flow_ratio{};
    double head_m{};
    double d_head_d_volume_flow_s_m2{};
    double d_head_d_speed_m_s_rad{};
    double hydraulic_efficiency{}; // Zero means use the pump's fixed efficiency.
    double d_efficiency_d_volume_flow_s_m3{};
    double d_efficiency_d_speed_s_rad{};
};

// Validate table shape/domain and prepare shape-preserving cubic slopes.
// Reference values used for scaling/NPSH are derived from the highest-speed
// curve; they do not override its measured head data.
void prepare_pump_characteristic(QuadraticHydraulicCharacteristicParameters& parameters);

[[nodiscard]] QuadraticHydraulicCharacteristicEvaluation evaluate_pump_characteristic(
    const QuadraticHydraulicCharacteristicParameters& parameters,
    double volume_flow_m3_s, double speed_rad_s);

[[nodiscard]] QuadraticHydraulicCharacteristicEvaluation
evaluate_quadratic_hydraulic_characteristic(
    const QuadraticHydraulicCharacteristicParameters& parameters,
    double volume_flow_m3_s,
    double speed_rad_s);

}  // namespace pts::devices
