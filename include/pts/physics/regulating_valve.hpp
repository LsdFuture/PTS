#pragma once

#include <span>

namespace pts::physics {

enum class RegulatingValveCharacteristic {
    linear,
    equal_percentage,
    tabulated,
};

struct RegulatingValvePoint {
    double opening{};
    double relative_flow_coefficient{};
};

struct RegulatingValveParameters {
    RegulatingValveCharacteristic characteristic{
        RegulatingValveCharacteristic::linear};
    // Local-loss coefficient at fully open position.
    double full_open_loss_coefficient{};
    // Finite lower bound for Cv/Cv_100. This represents declared closed leakage
    // and prevents a singular momentum equation at zero opening.
    double leakage_relative_flow_coefficient{};
    // Used only by equal-percentage characteristics.
    double rangeability{1.0};
    // Used only by tabulated characteristics. Opening must run strictly from
    // zero to one and relative coefficient must be monotone to a final value 1.
    std::span<const RegulatingValvePoint> table;
};

struct RegulatingValveEvaluation {
    double opening{};
    double inherent_relative_flow_coefficient{};
    double effective_relative_flow_coefficient{};
    double local_loss_coefficient{};
    double d_relative_flow_coefficient_d_opening{};
    double d_local_loss_coefficient_d_opening{};
    bool leakage_limited{};
};

// Evaluates an inherent valve characteristic and its piecewise analytic opening
// derivative. Static callers may latch the resulting loss outside the solve;
// device equation blocks may evaluate it at the Newton candidate opening.
[[nodiscard]] RegulatingValveEvaluation evaluate_regulating_valve(
    const RegulatingValveParameters& parameters,
    double opening);

}  // namespace pts::physics
