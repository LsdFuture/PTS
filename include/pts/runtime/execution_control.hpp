#pragma once

#include <chrono>
#include <atomic>
#include <cstdint>
#include <filesystem>
#include <thread>
#include <string_view>

namespace pts::runtime {

enum class RunStatusCode : std::uint32_t {
    running = 0,
    completed = 1,
    stopped_solver_failure = 2,
    stopped_deadline = 3,
};

[[nodiscard]] std::string_view to_string(RunStatusCode status) noexcept;

struct WallClockCycleSchedule {
    std::chrono::steady_clock::time_point release;
    std::chrono::steady_clock::time_point publication;
    std::chrono::steady_clock::time_point deadline;
};

[[nodiscard]] WallClockCycleSchedule make_wall_clock_cycle_schedule(
    std::chrono::steady_clock::time_point epoch,
    std::chrono::nanoseconds period,
    std::chrono::nanoseconds deadline,
    std::uint64_t relative_cycle);

// Uses absolute release/publication instants so scheduler delays do not
// accumulate into a drifting relative sleep.
class WallClockPacer {
public:
    WallClockPacer(
        std::chrono::nanoseconds period,
        std::chrono::nanoseconds deadline);

    [[nodiscard]] WallClockCycleSchedule schedule(
        std::uint64_t relative_cycle) const;

    void rebase(std::uint64_t next_relative_cycle);

    void wait_for_release(const WallClockCycleSchedule& cycle) const;
    void wait_for_publication(const WallClockCycleSchedule& cycle) const;

    [[nodiscard]] std::chrono::steady_clock::time_point epoch() const noexcept {
        return epoch_;
    }

private:
    std::chrono::steady_clock::time_point epoch_;
    std::chrono::nanoseconds period_;
    std::chrono::nanoseconds deadline_;
};

struct ExecutionControlInboxStatistics {
    std::uint64_t accepted_updates{};
    std::uint64_t malformed_updates{};
};

// Watches the small pause/resume control document away from the real-time
// coordination thread. The solver cycle only reads atomics; filesystem
// metadata queries, file reads, and JSON parsing remain on the worker thread.
class ExecutionControlInbox {
public:
    explicit ExecutionControlInbox(
        std::filesystem::path control_file,
        std::uint64_t worker_affinity_mask = 0U);
    ~ExecutionControlInbox();

    ExecutionControlInbox(const ExecutionControlInbox&) = delete;
    ExecutionControlInbox& operator=(const ExecutionControlInbox&) = delete;

    void start();
    void stop();

    [[nodiscard]] bool paused() const noexcept {
        return paused_.load(std::memory_order_acquire);
    }

    [[nodiscard]] std::uint64_t revision() const noexcept {
        return revision_.load(std::memory_order_acquire);
    }

    [[nodiscard]] ExecutionControlInboxStatistics statistics() const noexcept;

private:
    void worker_loop() noexcept;

    std::filesystem::path control_file_;
    std::uint64_t worker_affinity_mask_{};
    std::atomic_bool paused_{false};
    std::atomic<std::uint64_t> revision_{0U};
    std::atomic<std::uint64_t> accepted_updates_{0U};
    std::atomic<std::uint64_t> malformed_updates_{0U};
    std::atomic_bool initial_scan_complete_{false};
    std::atomic_bool stop_requested_{false};
    std::thread worker_;
};

}  // namespace pts::runtime
