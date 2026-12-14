#include "pts/physics/regulating_valve.hpp"

#include <algorithm>
#include <cmath>
#include <stdexcept>

namespace pts::physics {
namespace {

// A turbine stop valve needs to represent seat-tight isolation without using
// an infinite momentum-loss coefficient.  Keep a small, finite lower bound so
// the hydraulic equation remains numerically evaluable while allowing the
// residual admission flow to become negligible during rotor coastdown.
constexpr double minimum_leakage_coefficient = 1.0e-8;
constexpr double maximum_rangeability = 1.0e6;

void validate_common(const RegulatingValveParameters& parameters) {
    if (!std::isfinite(parameters.full_open_loss_coefficient) ||
        parameters.full_open_loss_coefficient <= 0.0 ||
        !std::isfinite(parameters.leakage_relative_flow_coefficient) ||
        parameters.leakage_relative_flow_coefficient < minimum_leakage_coefficient ||
        parameters.leakage_relative_flow_coefficient > 1.0) {
        throw std::invalid_argument(
            "regulating-valve loss or leakage parameter is outside its domain");
    }
}

struct TableEvaluation {
    double value{};
    double derivative{};
};

TableEvaluation evaluate_table(
    const std::span<const RegulatingValvePoint> table,
    const double opening) {
    if (table.size() < 2U || table.front().opening != 0.0 ||
        table.back().opening != 1.0 ||
        table.back().relative_flow_coefficient != 1.0) {
        throw std::invalid_argument(
            "tabulated valve characteristic must span opening zero to one and end at one");
    }
    for (std::size_t index = 0; index < table.size(); ++index) {
        const RegulatingValvePoint point = table[index];
        if (!std::isfinite(point.opening) ||
            !std::isfinite(point.relative_flow_coefficient) ||
            point.relative_flow_coefficient < 0.0 ||
            point.relative_flow_coefficient > 1.0 ||
            (index > 0U &&
             (point.opening <= table[index - 1U].opening ||
              point.relative_flow_coefficient <
                  table[index - 1U].relative_flow_coefficient))) {
            throw std::invalid_argument(
                "tabulated valve characteristic is not finite and monotone");
        }
    }

    const auto right = std::ranges::upper_bound(
        table, opening, {}, &RegulatingValvePoint::opening);
    if (right == table.begin()) {
        const double slope =
            (table[1].relative_flow_coefficient -
             table[0].relative_flow_coefficient) /
            (table[1].opening - table[0].opening);
        return {table.front().relative_flow_coefficient, slope};
    }
    if (right == table.end()) {
        const RegulatingValvePoint left = table[table.size() - 2U];
        const RegulatingValvePoint last = table.back();
        return {
            last.relative_flow_coefficient,
            (last.relative_flow_coefficient - left.relative_flow_coefficient) /
                (last.opening - left.opening),
        };
    }
    const RegulatingValvePoint left = *(right - 1);
    const double fraction =
        (opening - left.opening) / (right->opening - left.opening);
    const double slope =
        (right->relative_flow_coefficient - left.relative_flow_coefficient) /
        (right->opening - left.opening);
    return {
        left.relative_flow_coefficient +
            fraction * (right->relative_flow_coefficient -
                        left.relative_flow_coefficient),
        slope,
    };
}

}  // namespace

RegulatingValveEvaluation evaluate_regulating_valve(
    const RegulatingValveParameters& parameters,
    const double opening) {
    validate_common(parameters);
    if (!std::isfinite(opening) || opening < 0.0 || opening > 1.0) {
        throw std::invalid_argument("regulating-valve opening is outside [0,1]");
    }

    double inherent = 0.0;
    double inherent_derivative = 0.0;
    switch (parameters.characteristic) {
    case RegulatingValveCharacteristic::linear:
        inherent = opening;
        inherent_derivative = 1.0;
        break;
    case RegulatingValveCharacteristic::equal_percentage:
        if (!std::isfinite(parameters.rangeability) ||
            parameters.rangeability <= 1.0 ||
            parameters.rangeability > maximum_rangeability) {
            throw std::invalid_argument(
                "equal-percentage valve rangeability is outside its domain");
        }
        // Use the seated, normalized equal-percentage characteristic.  The
        // former R^(opening-1) relation evaluates to 1/R at zero travel, so a
        // nominally shut valve bypassed the separately declared seat-leakage
        // coefficient.  Shifting and normalizing the exponential preserves a
        // smooth equal-percentage-shaped curve while making zero travel an
        // actual seated position and full travel exactly one.
        {
            const double exponential =
                std::pow(parameters.rangeability, opening);
            const double denominator = parameters.rangeability - 1.0;
            inherent = (exponential - 1.0) / denominator;
            inherent_derivative =
                std::log(parameters.rangeability) * exponential /
                denominator;
        }
        break;
    case RegulatingValveCharacteristic::tabulated: {
        const TableEvaluation table = evaluate_table(parameters.table, opening);
        inherent = table.value;
        inherent_derivative = table.derivative;
        break;
    }
    default:
        throw std::invalid_argument("unknown regulating-valve characteristic");
    }

    // Regularize the transition from seat leakage to the inherent
    // characteristic. A hard max() has a discontinuous derivative exactly
    // where a tightly shut valve first starts to open. In a coupled implicit
    // solve that kink can turn a very small operator command into many rejected
    // line-search trials. The normalized smooth maximum retains the exact
    // closed and full-open coefficients while changing the characteristic only
    // in a narrow band around the declared leakage coefficient.
    const double leakage = parameters.leakage_relative_flow_coefficient;
    const bool seat_tight_transition = leakage <= 1.0e-3;
    double effective = std::max(inherent, leakage);
    double effective_derivative =
        inherent < leakage ? 0.0 : inherent_derivative;
    if (seat_tight_transition) {
        const double transition_width = 0.25 * leakage;
        const auto smooth_max = [leakage, transition_width](
                                    const double value) {
            return 0.5 * (
                value + leakage +
                std::hypot(value - leakage, transition_width));
        };
        const double smooth_at_closed = smooth_max(0.0);
        const double smooth_at_open = smooth_max(1.0);
        const double normalization =
            (1.0 - leakage) / (smooth_at_open - smooth_at_closed);
        effective =
            leakage + (smooth_max(inherent) - smooth_at_closed) *
                normalization;
        const double transition_distance = inherent - leakage;
        const double smooth_derivative = 0.5 * (
            1.0 + transition_distance /
                std::hypot(transition_distance, transition_width));
        effective_derivative =
            normalization * smooth_derivative * inherent_derivative;
    }
    const bool leakage_limited =
        inherent < parameters.leakage_relative_flow_coefficient;
    const double loss = parameters.full_open_loss_coefficient /
        (effective * effective);
    const double loss_derivative =
        -2.0 * loss * effective_derivative / effective;
    if (!std::isfinite(loss)) {
        throw std::invalid_argument(
            "regulating-valve effective local loss is not finite");
    }
    return {
        .opening = opening,
        .inherent_relative_flow_coefficient = inherent,
        .effective_relative_flow_coefficient = effective,
        .local_loss_coefficient = loss,
        .d_relative_flow_coefficient_d_opening = effective_derivative,
        .d_local_loss_coefficient_d_opening = loss_derivative,
        .leakage_limited = leakage_limited,
    };
}

}  // namespace pts::physics
