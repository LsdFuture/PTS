#include "pts/runtime/simulation_speed.hpp"

#include <array>
#include <cstddef>
#include <cmath>
#include <stdexcept>
#include <string>

namespace pts::runtime {
namespace {

constexpr std::array<SimulationSpeedMode, 5U> speed_levels{
    SimulationSpeedMode::realtime,
    SimulationSpeedMode::x2,
    SimulationSpeedMode::x5,
    SimulationSpeedMode::x10,
    SimulationSpeedMode::x20,
};

std::size_t speed_index(const SimulationSpeedMode mode) {
    for (std::size_t index = 0U; index < speed_levels.size(); ++index) {
        if (speed_levels[index] == mode) {
            return index;
        }
    }
    throw std::invalid_argument("unsupported simulation speed mode");
}

SimulationSpeedMode lower_speed(const SimulationSpeedMode mode) {
    const std::size_t index = speed_index(mode);
    return index == 0U ? speed_levels.front() : speed_levels[index - 1U];
}

SimulationSpeedMode higher_speed(
    const SimulationSpeedMode mode,
    const SimulationSpeedMode requested) {
    const std::size_t index = speed_index(mode);
    const std::size_t requested_index = speed_index(requested);
    return index >= requested_index ? mode : speed_levels[index + 1U];
}

void record_fallback(SimulationSpeedState& state) {
    state.operator_ramp_active = false;
    const SimulationSpeedMode next = lower_speed(state.active);
    if (next == state.active) {
        return;
    }
    state.active = next;
    if (speed_multiplier(state.active) <
        speed_multiplier(state.minimum_active)) {
        state.minimum_active = state.active;
    }
    state.consecutive_recovery_eligible_steps = 0U;
    ++state.fallback_count;
}

}  // namespace

std::string_view to_string(const SimulationSpeedMode mode) noexcept {
    switch (mode) {
        case SimulationSpeedMode::realtime:
            return "realtime";
        case SimulationSpeedMode::x2:
            return "2x";
        case SimulationSpeedMode::x5:
            return "5x";
        case SimulationSpeedMode::x10:
            return "10x";
        case SimulationSpeedMode::x20:
            return "20x";
    }
    return "unknown";
}

SimulationSpeedMode parse_simulation_speed_mode(const std::string_view text) {
    if (text == "realtime" || text == "1" || text == "1x") {
        return SimulationSpeedMode::realtime;
    }
    if (text == "2" || text == "2x") {
        return SimulationSpeedMode::x2;
    }
    if (text == "5" || text == "5x") {
        return SimulationSpeedMode::x5;
    }
    if (text == "10" || text == "10x") {
        return SimulationSpeedMode::x10;
    }
    if (text == "20" || text == "20x") {
        return SimulationSpeedMode::x20;
    }
    throw std::invalid_argument(
        "simulation speed must be realtime, 2x, 5x, 10x, or 20x");
}

SimulationSpeedMode simulation_speed_mode_from_multiplier(
    const double multiplier) {
    if (!std::isfinite(multiplier)) {
        throw std::invalid_argument(
            "simulation speed multiplier must be finite");
    }
    if (multiplier == 1.0) {
        return SimulationSpeedMode::realtime;
    }
    if (multiplier == 2.0) {
        return SimulationSpeedMode::x2;
    }
    if (multiplier == 5.0) {
        return SimulationSpeedMode::x5;
    }
    if (multiplier == 10.0) {
        return SimulationSpeedMode::x10;
    }
    if (multiplier == 20.0) {
        return SimulationSpeedMode::x20;
    }
    throw std::invalid_argument(
        "simulation speed multiplier must be 1, 2, 5, 10, or 20");
}

double simulation_step_s(
    const SimulationSpeedMode mode,
    const double base_step_s) {
    if (!std::isfinite(base_step_s) || base_step_s <= 0.0) {
        throw std::invalid_argument(
            "simulation speed base step must be positive and finite");
    }
    return base_step_s * static_cast<double>(speed_multiplier(mode));
}

SimulationSpeedController::SimulationSpeedController(
    const SimulationSpeedMode requested,
    const std::uint32_t recovery_steps)
    : state_{
          .requested = requested,
          .active = requested,
          .minimum_active = requested,
      },
      recovery_steps_(recovery_steps) {
    static_cast<void>(speed_index(requested));
    if (recovery_steps_ == 0U) {
        throw std::invalid_argument(
            "simulation speed recovery dwell must be positive");
    }
}

const SimulationSpeedState& SimulationSpeedController::state() const noexcept {
    return state_;
}

void SimulationSpeedController::set_requested(
    const SimulationSpeedMode requested) noexcept {
    const std::uint32_t previous_requested_multiplier =
        speed_multiplier(state_.requested);
    const std::uint32_t active_multiplier =
        speed_multiplier(state_.active);
    const std::uint32_t requested_multiplier =
        speed_multiplier(requested);
    state_.requested = requested;
    state_.consecutive_recovery_eligible_steps = 0U;
    if (active_multiplier > requested_multiplier) {
        state_.active = requested;
        state_.operator_ramp_active = false;
    } else if (requested_multiplier > active_multiplier &&
               requested_multiplier >= previous_requested_multiplier) {
        state_.operator_ramp_active = true;
    } else if (requested_multiplier == active_multiplier) {
        state_.operator_ramp_active = false;
    }
    if (speed_multiplier(requested) <
        speed_multiplier(state_.minimum_active)) {
        state_.minimum_active = requested;
    }
}

bool SimulationSpeedController::reject_step() noexcept {
    if (state_.active == SimulationSpeedMode::realtime) {
        state_.operator_ramp_active = false;
        state_.consecutive_recovery_eligible_steps = 0U;
        return false;
    }
    record_fallback(state_);
    return true;
}

void SimulationSpeedController::accept_strained_step() noexcept {
    if (state_.active == SimulationSpeedMode::realtime) {
        // There is no lower physical step to select. A single strained base
        // cycle should delay an operator-requested ramp, not cancel it and
        // strand the controller at the real-time floor indefinitely.
        state_.consecutive_recovery_eligible_steps = 0U;
        return;
    }
    record_fallback(state_);
}

void SimulationSpeedController::accept_stable_step(
    const bool recovery_eligible) noexcept {
    if (!recovery_eligible || state_.active == state_.requested) {
        if (state_.active == state_.requested) {
            state_.operator_ramp_active = false;
        }
        state_.consecutive_recovery_eligible_steps = 0U;
        return;
    }
    ++state_.consecutive_recovery_eligible_steps;
    if (state_.consecutive_recovery_eligible_steps < recovery_steps_) {
        return;
    }
    state_.active = higher_speed(state_.active, state_.requested);
    if (state_.active == state_.requested) {
        state_.operator_ramp_active = false;
    }
    state_.consecutive_recovery_eligible_steps = 0U;
    ++state_.recovery_count;
}

}  // namespace pts::runtime
