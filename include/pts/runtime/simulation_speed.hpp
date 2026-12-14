#pragma once

#include <cstdint>
#include <string_view>

namespace pts::runtime {

enum class SimulationSpeedMode : std::uint32_t {
    realtime = 1U,
    x2 = 2U,
    x5 = 5U,
    x10 = 10U,
    x20 = 20U,
};

[[nodiscard]] constexpr std::uint32_t speed_multiplier(
    const SimulationSpeedMode mode) noexcept {
    return static_cast<std::uint32_t>(mode);
}

[[nodiscard]] std::string_view to_string(SimulationSpeedMode mode) noexcept;
[[nodiscard]] SimulationSpeedMode parse_simulation_speed_mode(
    std::string_view text);
[[nodiscard]] SimulationSpeedMode simulation_speed_mode_from_multiplier(
    double multiplier);
[[nodiscard]] double simulation_step_s(
    SimulationSpeedMode mode,
    double base_step_s = 0.02);

struct SimulationSpeedState {
    SimulationSpeedMode requested{SimulationSpeedMode::realtime};
    SimulationSpeedMode active{SimulationSpeedMode::realtime};
    SimulationSpeedMode minimum_active{SimulationSpeedMode::realtime};
    bool operator_ramp_active{};
    std::uint32_t consecutive_recovery_eligible_steps{};
    std::uint64_t fallback_count{};
    std::uint64_t recovery_count{};
};

class SimulationSpeedController {
public:
    explicit SimulationSpeedController(
        SimulationSpeedMode requested,
        std::uint32_t recovery_steps = 3U);

    [[nodiscard]] const SimulationSpeedState& state() const noexcept;

    // A lower operator request takes effect on the next macro step. A higher
    // request starts a distinct operator ramp; easy committed steps then
    // increase the active speed one level at a time. A later numerical
    // fallback leaves that ramp and returns to the stricter recovery rules.
    // This avoids both an abrupt macro-step jump and repeated speed hunting.
    void set_requested(SimulationSpeedMode requested) noexcept;

    // A rejected nonlinear step is retried at the next lower speed. Returning
    // false means that the real-time level was already active.
    [[nodiscard]] bool reject_step() noexcept;

    // A committed but numerically strained step is kept, while the following
    // step uses the next lower speed.
    void accept_strained_step() noexcept;

    // Easy committed steps recover one level after a short dwell. The active
    // level never exceeds the operator-requested mode.
    void accept_stable_step(bool recovery_eligible) noexcept;

private:
    SimulationSpeedState state_;
    std::uint32_t recovery_steps_{};
};

}  // namespace pts::runtime
