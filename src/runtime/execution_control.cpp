#include "pts/runtime/execution_control.hpp"
#include "pts/runtime/windows_scheduling.hpp"

#include <Windows.h>

#include <limits>
#include <fstream>
#include <optional>
#include <stdexcept>
#include <thread>
#include <utility>

#include <nlohmann/json.hpp>

namespace pts::runtime {
namespace {

class ThreadWaitableTimer {
public:
    ThreadWaitableTimer()
        : handle_(CreateWaitableTimerExW(
              nullptr,
              nullptr,
              create_waitable_timer_high_resolution,
              TIMER_MODIFY_STATE | SYNCHRONIZE)) {}

    ~ThreadWaitableTimer() {
        if (handle_ != nullptr) {
            CloseHandle(handle_);
        }
    }

    ThreadWaitableTimer(const ThreadWaitableTimer&) = delete;
    ThreadWaitableTimer& operator=(const ThreadWaitableTimer&) = delete;

    [[nodiscard]] HANDLE handle() const noexcept {
        return handle_;
    }

private:
    static constexpr DWORD create_waitable_timer_high_resolution =
        0x00000002;
    HANDLE handle_{};
};

void wait_until(const std::chrono::steady_clock::time_point target) {
    auto now = std::chrono::steady_clock::now();
    if (target <= now) {
        return;
    }

    // Windows can occasionally dispatch a signaled waitable timer several
    // milliseconds late even when the process is high priority. Wake before
    // the release instant, then keep the coordination thread runnable for a
    // short bounded tail. This spends at most 10% of one logical processor for
    // a 20 ms period and avoids making the physical step or deadline looser.
    constexpr auto spin_guard = std::chrono::milliseconds(2);
    const auto timer_target = target - spin_guard;
    if (timer_target > now) {
        thread_local ThreadWaitableTimer timer;
        bool waited = false;
        if (timer.handle() != nullptr) {
            const auto remaining_100ns = std::max<std::int64_t>(
                1,
                std::chrono::duration_cast<
                    std::chrono::duration<
                        std::int64_t,
                        std::ratio<1, 10000000>>>(
                    timer_target - now).count());
            LARGE_INTEGER due_time{};
            due_time.QuadPart = -remaining_100ns;
            if (SetWaitableTimer(
                    timer.handle(),
                    &due_time,
                    0,
                    nullptr,
                    nullptr,
                    FALSE) != FALSE) {
                waited =
                    WaitForSingleObject(timer.handle(), INFINITE) ==
                    WAIT_OBJECT_0;
            }
        }
        if (!waited) {
            std::this_thread::sleep_until(timer_target);
        }
    }
    while ((now = std::chrono::steady_clock::now()) < target) {
        YieldProcessor();
    }
}

}  // namespace

std::string_view to_string(const RunStatusCode status) noexcept {
    switch (status) {
    case RunStatusCode::running:
        return "RUNNING";
    case RunStatusCode::completed:
        return "COMPLETED";
    case RunStatusCode::stopped_solver_failure:
        return "STOPPED_SOLVER_FAILURE";
    case RunStatusCode::stopped_deadline:
        return "STOPPED_DEADLINE";
    }
    return "UNKNOWN";
}

WallClockCycleSchedule make_wall_clock_cycle_schedule(
    const std::chrono::steady_clock::time_point epoch,
    const std::chrono::nanoseconds period,
    const std::chrono::nanoseconds deadline,
    const std::uint64_t relative_cycle) {
    if (period <= std::chrono::nanoseconds::zero() ||
        deadline <= std::chrono::nanoseconds::zero()) {
        throw std::invalid_argument(
            "wall-clock period and deadline must be positive");
    }
    using Representation = std::chrono::nanoseconds::rep;
    const auto maximum_cycle = static_cast<std::uint64_t>(
        std::numeric_limits<Representation>::max() / period.count());
    if (relative_cycle > maximum_cycle) {
        throw std::overflow_error("wall-clock cycle schedule overflows");
    }
    const auto release_offset =
        period * static_cast<Representation>(relative_cycle);
    return WallClockCycleSchedule{
        .release = epoch + release_offset,
        .publication = epoch + release_offset + period,
        .deadline = epoch + release_offset + deadline,
    };
}

WallClockPacer::WallClockPacer(
    const std::chrono::nanoseconds period,
    const std::chrono::nanoseconds deadline)
    : epoch_(std::chrono::steady_clock::now()),
      period_(period),
      deadline_(deadline) {
    if (period_ <= std::chrono::nanoseconds::zero() ||
        deadline_ <= std::chrono::nanoseconds::zero()) {
        throw std::invalid_argument(
            "wall-clock period and deadline must be positive");
    }
}

WallClockCycleSchedule WallClockPacer::schedule(
    const std::uint64_t relative_cycle) const {
    return make_wall_clock_cycle_schedule(
        epoch_, period_, deadline_, relative_cycle);
}

void WallClockPacer::rebase(const std::uint64_t next_relative_cycle) {
    using Representation = std::chrono::nanoseconds::rep;
    const auto maximum_cycle = static_cast<std::uint64_t>(
        std::numeric_limits<Representation>::max() / period_.count());
    if (next_relative_cycle > maximum_cycle) {
        throw std::overflow_error("wall-clock cycle rebase overflows");
    }
    epoch_ =
        std::chrono::steady_clock::now() -
        period_ * static_cast<Representation>(next_relative_cycle);
}

void WallClockPacer::wait_for_release(
    const WallClockCycleSchedule& cycle) const {
    wait_until(cycle.release);
}

void WallClockPacer::wait_for_publication(
    const WallClockCycleSchedule& cycle) const {
    wait_until(cycle.publication);
}

ExecutionControlInbox::ExecutionControlInbox(
    std::filesystem::path control_file,
    const std::uint64_t worker_affinity_mask)
    : control_file_(std::move(control_file)),
      worker_affinity_mask_(worker_affinity_mask) {
    if (control_file_.empty()) {
        throw std::invalid_argument(
            "execution control file must not be empty");
    }
}

ExecutionControlInbox::~ExecutionControlInbox() {
    stop();
}

void ExecutionControlInbox::start() {
    if (worker_.joinable()) {
        return;
    }
    stop_requested_.store(false, std::memory_order_release);
    initial_scan_complete_.store(false, std::memory_order_release);
    worker_ = std::thread([this] { worker_loop(); });
    // This wait happens before fixed-cycle execution begins. It guarantees
    // that a session created in the paused state cannot advance one cycle
    // merely because the background watcher had not run yet.
    while (!initial_scan_complete_.load(std::memory_order_acquire)) {
        std::this_thread::sleep_for(std::chrono::milliseconds(1));
    }
}

void ExecutionControlInbox::stop() {
    stop_requested_.store(true, std::memory_order_release);
    if (worker_.joinable()) {
        worker_.join();
    }
}

ExecutionControlInboxStatistics ExecutionControlInbox::statistics()
    const noexcept {
    return {
        .accepted_updates =
            accepted_updates_.load(std::memory_order_relaxed),
        .malformed_updates =
            malformed_updates_.load(std::memory_order_relaxed),
    };
}

void ExecutionControlInbox::worker_loop() noexcept {
    static_cast<void>(try_set_current_thread_affinity(
        worker_affinity_mask_));
    static_cast<void>(SetThreadPriority(
        GetCurrentThread(), THREAD_PRIORITY_BELOW_NORMAL));
    std::optional<std::filesystem::file_time_type> observed_write_time;
    bool first_scan = true;
    while (!stop_requested_.load(std::memory_order_acquire)) {
        std::error_code timestamp_error;
        const auto write_time = std::filesystem::last_write_time(
            control_file_, timestamp_error);
        if (!timestamp_error &&
            (!observed_write_time.has_value() ||
             *observed_write_time != write_time)) {
            // Remember the version even when malformed so a bad document does
            // not get reparsed every 5 ms. A subsequent atomic replacement or
            // rewrite has a new timestamp and is considered normally.
            observed_write_time = write_time;
            try {
                std::ifstream stream(control_file_);
                if (!stream) {
                    throw std::runtime_error(
                        "cannot open execution control document");
                }
                const auto document = nlohmann::json::parse(stream);
                if (!document.is_object() ||
                    !document.contains("schema_version") ||
                    document.at("schema_version") != 1 ||
                    !document.contains("paused") ||
                    !document.at("paused").is_boolean()) {
                    throw std::invalid_argument(
                        "execution control document has an invalid shape");
                }
                const std::uint64_t revision =
                    document.contains("revision") &&
                            document.at("revision").is_number_unsigned()
                        ? document.at("revision").get<std::uint64_t>()
                        : revision_.load(std::memory_order_relaxed) + 1U;
                revision_.store(revision, std::memory_order_release);
                paused_.store(
                    document.at("paused").get<bool>(),
                    std::memory_order_release);
                accepted_updates_.fetch_add(1U, std::memory_order_relaxed);
            } catch (const std::exception&) {
                malformed_updates_.fetch_add(1U, std::memory_order_relaxed);
            }
        }
        if (first_scan) {
            initial_scan_complete_.store(true, std::memory_order_release);
            first_scan = false;
        }
        std::this_thread::sleep_for(std::chrono::milliseconds(5));
    }
}

}  // namespace pts::runtime
