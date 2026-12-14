#pragma once

#include <algorithm>
#include <cmath>

namespace pts::solver::detail {

// The transient solver requires BOTH residual and increment convergence.
// A small residual alone must not bypass merit descent while Newton updates
// are still large (otherwise a two-cycle oscillation can consume the budget).
// Use the undamped correction here: shrinking damping is not convergence.
constexpr bool accept_transient_newton_trial(
    double trial_residual, double current_residual, double damping,
    double residual_tolerance, double full_increment, double increment_tolerance) {
    return trial_residual <= (1.0 - 1.0e-4 * damping) * current_residual ||
        (trial_residual <= residual_tolerance && full_increment <= increment_tolerance);
}

// Estimate a smaller step from measured residual growth after a rejected trial.
// The square root reflects the leading second-order error of a Newton step;
// aim for half the current residual, then safeguard the reduction. This is a
// step proposal, not a claim that the residual norm is globally quadratic.
// Only propose a step: the caller still checks its domain and original merit
// descent/convergence criteria. Invalid evaluations retain ordinary halving.
inline double next_transient_newton_damping(
    double damping, double current_norm, double trial_norm) noexcept {
    const double half = 0.5 * damping;
    if (!(current_norm > 0.0) || !std::isfinite(current_norm) ||
        !std::isfinite(trial_norm) || trial_norm <= 0.0) {
        return half;
    }
    const double factor = std::sqrt(0.5 * (current_norm / trial_norm));
    return damping * std::clamp(factor, 0.01, 0.5);
}

}  // namespace pts::solver::detail
