#include "pts/devices/rotating_hydraulic_characteristic.hpp"

#include <cmath>
#include <algorithm>
#include <limits>
#include <stdexcept>

namespace pts::devices {
namespace {

// Keeps the homologous signed-square terms differentiable as speed or flow
// changes direction. The band is 0.1 % of the corresponding design value.
constexpr double zero_coordinate_regularization_ratio = 1.0e-3;

struct SignedSquareEvaluation {
    double value{};
    double derivative{};
};

SignedSquareEvaluation signed_square(const double value) {
    const double magnitude = std::hypot(
        value, zero_coordinate_regularization_ratio);
    const double normalization = std::hypot(
        1.0, zero_coordinate_regularization_ratio);
    return {
        .value = value * magnitude / normalization,
        .derivative =
            (magnitude + value * value / magnitude) / normalization,
    };
}

}  // namespace

namespace {
std::vector<double> pchip_slopes(const std::vector<double>& x, const std::vector<double>& y) {
    const auto n = x.size();
    std::vector<double> h(n - 1U), d(n - 1U), m(n);
    for (std::size_t i = 0; i + 1U < n; ++i) {
        h[i] = x[i + 1U] - x[i];
        d[i] = (y[i + 1U] - y[i]) / h[i];
    }
    if (n == 2U) return {d[0], d[0]};
    for (std::size_t i = 1U; i + 1U < n; ++i) {
        if (d[i - 1U] * d[i] <= 0.0) m[i] = 0.0;
        else {
            const double w1 = 2.0 * h[i] + h[i - 1U];
            const double w2 = h[i] + 2.0 * h[i - 1U];
            m[i] = (w1 + w2) / (w1 / d[i - 1U] + w2 / d[i]);
        }
    }
    const auto endpoint = [](double a, double b, double da, double db) {
        double v = ((2.0 * a + b) * da - a * db) / (a + b);
        if (v * da <= 0.0) v = 0.0;
        else if (da * db < 0.0 && std::abs(v) > 3.0 * std::abs(da)) v = 3.0 * da;
        return v;
    };
    m[0] = endpoint(h[0], h[1], d[0], d[1]);
    m[n - 1U] = endpoint(h[n - 2U], h[n - 3U], d[n - 2U], d[n - 3U]);
    return m;
}

double bounded_coordinate(const double x, const double lo, const double hi, const char* message) {
    const double tolerance = 1.0e-10 * std::max({std::abs(lo), std::abs(hi), 1.0e-6});
    if (!std::isfinite(x) || x < lo - tolerance || x > hi + tolerance)
        throw std::invalid_argument(message);
    return std::clamp(x, lo, hi);
}

struct Interpolated { double value; double derivative; };
Interpolated interpolate(const PumpSpeedCurve& curve, const std::vector<double>& y,
                         const std::vector<double>& m, const double q) {
    const auto& x = curve.volume_flow_m3_s;
    const double v = bounded_coordinate(q, x.front(), x.back(),
        "pump curve flow is outside supplied data range (no extrapolation)");
    const auto upper = std::upper_bound(x.begin(), x.end(), v);
    const auto i = std::min(static_cast<std::size_t>(upper - x.begin() - 1), x.size() - 2U);
    const double h = x[i + 1U] - x[i], t = (v - x[i]) / h;
    return {
        (2*t*t*t-3*t*t+1)*y[i] + (t*t*t-2*t*t+t)*h*m[i] +
        (-2*t*t*t+3*t*t)*y[i+1U] + (t*t*t-t*t)*h*m[i+1U],
        (6*t*t-6*t)*(y[i]-y[i+1U])/h + (3*t*t-4*t+1)*m[i] + (3*t*t-2*t)*m[i+1U],
    };
}

QuadraticHydraulicCharacteristicEvaluation curve_value(const PumpSpeedCurve& curve, double q) {
    const auto head = interpolate(curve, curve.head_m, curve.head_slopes, q);
    QuadraticHydraulicCharacteristicEvaluation result{.head_m = head.value,
        .d_head_d_volume_flow_s_m2 = head.derivative};
    if (!curve.hydraulic_efficiency.empty()) {
        const auto eta = interpolate(curve, curve.hydraulic_efficiency, curve.efficiency_slopes, q);
        result.hydraulic_efficiency = eta.value;
        result.d_efficiency_d_volume_flow_s_m3 = eta.derivative;
    }
    return result;
}
} // namespace

void prepare_pump_characteristic(QuadraticHydraulicCharacteristicParameters& p) {
    if (p.mode == PumpCharacteristicMode::design_point) {
        if (!p.curves.empty()) throw std::invalid_argument("design-point pump must not contain curve data");
        static_cast<void>(evaluate_quadratic_hydraulic_characteristic(p, p.design_volume_flow_m3_s, p.design_speed_rad_s));
        return;
    }
    if ((p.mode == PumpCharacteristicMode::single_speed_curve && p.curves.size() != 1U) ||
        (p.mode == PumpCharacteristicMode::multi_speed_curves && p.curves.size() < 2U) || p.curves.size() > 100U)
        throw std::invalid_argument("single-speed pump needs one curve; multi-speed pump needs 2..100 curves");
    const bool efficiency_table = !p.curves.front().hydraulic_efficiency.empty();
    double previous_speed = 0.0;
    for (auto& curve : p.curves) {
        const auto n = curve.volume_flow_m3_s.size();
        if (!std::isfinite(curve.speed_rad_s) || curve.speed_rad_s <= previous_speed ||
            n < 2U || n > 10000U || curve.head_m.size() != n ||
            efficiency_table != !curve.hydraulic_efficiency.empty() ||
            (efficiency_table && curve.hydraulic_efficiency.size() != n))
            throw std::invalid_argument("pump curves require increasing positive speeds and matching flow/head/efficiency arrays (2..10000 points)");
        double previous_flow = -1.0;
        for (std::size_t i = 0; i < n; ++i) {
            if (!std::isfinite(curve.volume_flow_m3_s[i]) || curve.volume_flow_m3_s[i] < 0.0 ||
                curve.volume_flow_m3_s[i] <= previous_flow || !std::isfinite(curve.head_m[i]) || curve.head_m[i] < 0.0 ||
                (efficiency_table && (!std::isfinite(curve.hydraulic_efficiency[i]) ||
                    curve.hydraulic_efficiency[i] <= 0.0 || curve.hydraulic_efficiency[i] > 1.0)))
                throw std::invalid_argument("pump curve points need strictly increasing nonnegative flow, nonnegative head and efficiency in (0,1]");
            previous_flow = curve.volume_flow_m3_s[i];
        }
        curve.head_slopes = pchip_slopes(curve.volume_flow_m3_s, curve.head_m);
        if (efficiency_table) curve.efficiency_slopes = pchip_slopes(curve.volume_flow_m3_s, curve.hydraulic_efficiency);
        previous_speed = curve.speed_rad_s;
    }
    for (std::size_t i = 1; i < p.curves.size(); ++i) {
        if (std::max(p.curves[i-1].volume_flow_m3_s.front(), p.curves[i].volume_flow_m3_s.front()) >=
            std::min(p.curves[i-1].volume_flow_m3_s.back(), p.curves[i].volume_flow_m3_s.back()))
            throw std::invalid_argument("adjacent pump speed curves need an overlapping flow range");
    }
    const auto& reference = p.curves.back();
    double reference_flow = 0.5 * (reference.volume_flow_m3_s.front() + reference.volume_flow_m3_s.back());
    double reference_head = interpolate(reference, reference.head_m, reference.head_slopes, reference_flow).value;
    if (reference_head <= 0.0) {
        for (std::size_t i=0; i+1U<reference.head_m.size(); ++i) {
            if (std::max(reference.head_m[i],reference.head_m[i+1U]) > 0.0) {
                reference_flow = 0.5*(reference.volume_flow_m3_s[i]+reference.volume_flow_m3_s[i+1U]);
                reference_head = interpolate(reference,reference.head_m,reference.head_slopes,reference_flow).value;
                break;
            }
        }
    }
    if (reference_head <= 0.0) throw std::invalid_argument("pump reference curve needs some positive head");
    p.design_volume_flow_m3_s = reference_flow;
    p.design_head_m = reference_head;
    p.design_speed_rad_s = reference.speed_rad_s;
    p.shutoff_head_ratio = std::max(1.01, *std::max_element(reference.head_m.begin(), reference.head_m.end()) / p.design_head_m);
}

QuadraticHydraulicCharacteristicEvaluation evaluate_pump_characteristic(
    const QuadraticHydraulicCharacteristicParameters& p, const double q, const double speed) {
    if (p.mode == PumpCharacteristicMode::design_point)
        return evaluate_quadratic_hydraulic_characteristic(p, q, speed);
    if (p.curves.empty() || p.curves.front().head_slopes.size() != p.curves.front().head_m.size())
        throw std::invalid_argument("pump curve was not prepared");
    if (!std::isfinite(q) || !std::isfinite(speed) || q < 0.0 || speed <= 0.0)
        throw std::invalid_argument("supplied pump curves only support positive speed and nonnegative flow; no four-quadrant extrapolation");
    QuadraticHydraulicCharacteristicEvaluation result;
    if (p.mode == PumpCharacteristicMode::single_speed_curve) {
        const auto& curve = p.curves.front();
        if (!p.affinity_scaling) {
            static_cast<void>(bounded_coordinate(speed, curve.speed_rad_s, curve.speed_rad_s,
                "pump speed differs from supplied fixed-speed curve; enable affinity scaling or supply multiple speed curves"));
            result = curve_value(curve, q);
        } else {
            const double r = speed / curve.speed_rad_s;
            result = curve_value(curve, q / r);
            result.d_head_d_speed_m_s_rad = (2*r*result.head_m - q*result.d_head_d_volume_flow_s_m2) / curve.speed_rad_s;
            result.head_m *= r*r;
            result.d_head_d_volume_flow_s_m2 *= r;
            result.d_efficiency_d_speed_s_rad = -result.d_efficiency_d_volume_flow_s_m3*q/(r*r*curve.speed_rad_s);
            result.d_efficiency_d_volume_flow_s_m3 /= r;
        }
    } else {
        const double n = bounded_coordinate(speed, p.curves.front().speed_rad_s, p.curves.back().speed_rad_s,
            "pump speed is outside supplied speed range (no extrapolation)");
        const auto upper = std::upper_bound(p.curves.begin(), p.curves.end(), n,
            [](double v, const PumpSpeedCurve& c) { return v < c.speed_rad_s; });
        const auto i = std::min(static_cast<std::size_t>(upper - p.curves.begin() - 1), p.curves.size() - 2U);
        const auto a = curve_value(p.curves[i], q), b = curve_value(p.curves[i+1U], q);
        const double dn = p.curves[i+1U].speed_rad_s - p.curves[i].speed_rad_s;
        const double t = (n - p.curves[i].speed_rad_s) / dn;
        result.head_m = (1-t)*a.head_m + t*b.head_m;
        result.d_head_d_volume_flow_s_m2 = (1-t)*a.d_head_d_volume_flow_s_m2 + t*b.d_head_d_volume_flow_s_m2;
        result.d_head_d_speed_m_s_rad = (b.head_m-a.head_m)/dn;
        result.hydraulic_efficiency = (1-t)*a.hydraulic_efficiency+t*b.hydraulic_efficiency;
        result.d_efficiency_d_volume_flow_s_m3 = (1-t)*a.d_efficiency_d_volume_flow_s_m3+t*b.d_efficiency_d_volume_flow_s_m3;
        result.d_efficiency_d_speed_s_rad = (b.hydraulic_efficiency-a.hydraulic_efficiency)/dn;
    }
    result.speed_ratio = speed / p.design_speed_rad_s;
    result.volume_flow_ratio = q / p.design_volume_flow_m3_s;
    return result;
}

QuadraticHydraulicCharacteristicEvaluation
evaluate_quadratic_hydraulic_characteristic(
    const QuadraticHydraulicCharacteristicParameters& parameters,
    const double volume_flow_m3_s,
    const double speed_rad_s) {
    if (!std::isfinite(parameters.design_volume_flow_m3_s) ||
        parameters.design_volume_flow_m3_s <= 0.0 ||
        !std::isfinite(parameters.design_head_m) ||
        parameters.design_head_m <= 0.0 ||
        !std::isfinite(parameters.design_speed_rad_s) ||
        parameters.design_speed_rad_s <= 0.0 ||
        !std::isfinite(parameters.shutoff_head_ratio) ||
        parameters.shutoff_head_ratio <= 1.0 ||
        !std::isfinite(volume_flow_m3_s) ||
        !std::isfinite(speed_rad_s)) {
        throw std::invalid_argument(
            "quadratic hydraulic characteristic is outside its domain");
    }

    const double speed_ratio =
        speed_rad_s / parameters.design_speed_rad_s;
    const double volume_flow_ratio =
        volume_flow_m3_s / parameters.design_volume_flow_m3_s;
    const double curvature = parameters.shutoff_head_ratio - 1.0;
    const SignedSquareEvaluation signed_speed = signed_square(speed_ratio);
    const SignedSquareEvaluation signed_flow = signed_square(volume_flow_ratio);
    return {
        .speed_ratio = speed_ratio,
        .volume_flow_ratio = volume_flow_ratio,
        .head_m = parameters.design_head_m *
            (parameters.shutoff_head_ratio * signed_speed.value -
             curvature * signed_flow.value),
        .d_head_d_volume_flow_s_m2 =
            -parameters.design_head_m * curvature *
            signed_flow.derivative /
            parameters.design_volume_flow_m3_s,
        .d_head_d_speed_m_s_rad =
            parameters.design_head_m * parameters.shutoff_head_ratio *
            signed_speed.derivative /
            parameters.design_speed_rad_s,
    };
}

}  // namespace pts::devices
