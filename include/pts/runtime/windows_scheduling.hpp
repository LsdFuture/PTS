#pragma once

#include <cstdint>
#include <string>
#include <string_view>
#include <vector>

namespace pts::runtime {

enum class WindowsPriorityClass {
    normal,
    high,
};

enum class WindowsCoreAllocationPolicy {
    shared,
    role_based,
};

struct WindowsSchedulingRequest {
    WindowsPriorityClass priority_class{WindowsPriorityClass::normal};
    std::uint32_t pinned_physical_cores{};
    WindowsCoreAllocationPolicy core_allocation_policy{
        WindowsCoreAllocationPolicy::shared};
};

struct WindowsSchedulingReport {
    std::uint32_t physical_core_count{};
    std::uint32_t available_group0_physical_core_count{};
    std::uint32_t pinned_physical_cores{};
    std::uint64_t affinity_mask{};
    std::uint64_t coordinator_affinity_mask{};
    std::vector<std::uint64_t> compute_affinity_masks;
    std::uint64_t background_affinity_mask{};
    WindowsPriorityClass priority_class{WindowsPriorityClass::normal};
    WindowsCoreAllocationPolicy core_allocation_policy{
        WindowsCoreAllocationPolicy::shared};
    std::string_view thread_priority{"normal"};
};

class ScopedWindowsScheduling final {
public:
    explicit ScopedWindowsScheduling(const WindowsSchedulingRequest& request);
    ~ScopedWindowsScheduling();

    ScopedWindowsScheduling(const ScopedWindowsScheduling&) = delete;
    ScopedWindowsScheduling& operator=(const ScopedWindowsScheduling&) = delete;
    ScopedWindowsScheduling(ScopedWindowsScheduling&&) = delete;
    ScopedWindowsScheduling& operator=(ScopedWindowsScheduling&&) = delete;

    [[nodiscard]] const WindowsSchedulingReport& report() const noexcept {
        return report_;
    }

private:
    void restore() noexcept;

    WindowsSchedulingReport report_{};
    std::uintptr_t previous_affinity_mask_{};
    std::uintptr_t previous_thread_affinity_mask_{};
    std::uint32_t previous_process_priority_{};
    int previous_thread_priority_{};
    bool affinity_changed_{};
    bool thread_affinity_changed_{};
    bool priority_changed_{};
};

[[nodiscard]] std::string_view to_string(WindowsPriorityClass value) noexcept;
[[nodiscard]] std::string_view to_string(
    WindowsCoreAllocationPolicy value) noexcept;

// Applies one already validated group-0 affinity mask to the calling worker.
// Worker loops use the non-throwing form so thread setup cannot terminate a
// real-time run after construction has completed.
[[nodiscard]] bool try_set_current_thread_affinity(
    std::uint64_t affinity_mask) noexcept;

// Gives a compute worker a preferred physical core while retaining Windows'
// ability to migrate it when that processor is briefly unavailable. This is
// used for latency-sensitive shared compute pools; hard affinity is reserved
// for the coordinator and low-priority background workers.
[[nodiscard]] bool try_set_current_thread_ideal_processor(
    std::uint64_t preferred_affinity_mask) noexcept;

[[nodiscard]] std::uint64_t current_thread_cpu_time_100ns();

// Returns the processor-cycle count consumed by every thread in the current
// process. Per-cycle deltas separate actual multi-threaded compute growth from
// wall-clock preemption without assuming a fixed CPU frequency.
[[nodiscard]] std::uint64_t current_process_cpu_cycle_time();

// Diagnostic-only anchor for correlating existing steady-clock intervals with
// ETW's UTC timestamps. Capture outside the periodic loop; no scheduling changes.
struct WindowsTraceClockAnchor {
    std::uint32_t process_id{};
    std::uint32_t coordination_thread_id{};
    std::int64_t steady_clock_ns{};
    std::uint64_t utc_filetime_100ns{};
    std::uint64_t capture_uncertainty_ns{};
};

[[nodiscard]] WindowsTraceClockAnchor capture_windows_trace_clock_anchor();

}  // namespace pts::runtime
