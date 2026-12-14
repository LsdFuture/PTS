#pragma once

#include "pts/physics/regulating_valve.hpp"
#include <cmath>
#include <stdexcept>
#include <vector>

namespace pts::devices {

// Shared by water/steam and single-phase compressible connections. Opening is
// a held input; a scenario/controller supplies actuator travel rate limits.
struct ConnectionRegulatingValveParameters {
    physics::RegulatingValveCharacteristic characteristic{
        physics::RegulatingValveCharacteristic::linear};
    double full_open_loss_coefficient{};
    double leakage_relative_flow_coefficient{};
    double rangeability{1.0};
    std::vector<physics::RegulatingValvePoint> table;
    double minimum_opening{};
    double maximum_opening{1.0};
    double default_opening{1.0};
};

inline physics::RegulatingValveEvaluation evaluate_connection_regulating_valve(
    const ConnectionRegulatingValveParameters& p, const double opening) {
    if (!std::isfinite(p.minimum_opening) || !std::isfinite(p.maximum_opening) ||
        !std::isfinite(p.default_opening) || p.minimum_opening < 0.0 ||
        p.maximum_opening > 1.0 || p.minimum_opening >= p.maximum_opening ||
        p.default_opening < p.minimum_opening || p.default_opening > p.maximum_opening ||
        !std::isfinite(opening) || opening < p.minimum_opening || opening > p.maximum_opening) {
        throw std::invalid_argument("connection regulating-valve opening is outside its travel");
    }
    return physics::evaluate_regulating_valve({
        .characteristic=p.characteristic,
        .full_open_loss_coefficient=p.full_open_loss_coefficient,
        .leakage_relative_flow_coefficient=p.leakage_relative_flow_coefficient,
        .rangeability=p.rangeability, .table=p.table}, opening);
}

} // namespace pts::devices
