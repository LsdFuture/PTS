#include "pts/runtime/windows_scheduling.hpp"

#include <Windows.h>

#include <cstddef>
#include <chrono>
#include <bit>
#include <sstream>
#include <stdexcept>
#include <string>
#include <vector>

namespace pts::runtime {

WindowsTraceClockAnchor capture_windows_trace_clock_anchor() {
    const auto before = std::chrono::steady_clock::now();
    FILETIME utc{};
    GetSystemTimePreciseAsFileTime(&utc);
    const auto after = std::chrono::steady_clock::now();
    const auto midpoint = before + (after - before) / 2;
    return {
        .process_id = GetCurrentProcessId(),
        .coordination_thread_id = GetCurrentThreadId(),
        .steady_clock_ns = std::chrono::duration_cast<std::chrono::nanoseconds>(
            midpoint.time_since_epoch()).count(),
        .utc_filetime_100ns =
            (static_cast<std::uint64_t>(utc.dwHighDateTime) << 32U) |
            utc.dwLowDateTime,
        .capture_uncertainty_ns = static_cast<std::uint64_t>(
            std::chrono::duration_cast<std::chrono::nanoseconds>(after - before).count()),
    };
}

namespace {

struct ProcessorTopology {
    std::uint32_t physical_core_count{};
    std::vector<std::uintptr_t> available_group0_core_masks;
};

std::runtime_error windows_error(
    const std::string_view operation,
    const DWORD error = GetLastError()) {
    std::ostringstream message;
    message << operation << " failed with Windows error " << error;
    return std::runtime_error(message.str());
}

ProcessorTopology processor_topology(
    const std::uintptr_t allowed_group0_affinity) {
    DWORD bytes = 0U;
    if (GetLogicalProcessorInformationEx(
            RelationProcessorCore, nullptr, &bytes) == FALSE &&
        GetLastError() != ERROR_INSUFFICIENT_BUFFER) {
        throw windows_error("GetLogicalProcessorInformationEx size query");
    }
    if (bytes == 0U) {
        throw std::runtime_error(
            "Windows returned an empty processor-topology buffer");
    }

    std::vector<std::byte> buffer(bytes);
    if (GetLogicalProcessorInformationEx(
            RelationProcessorCore,
            reinterpret_cast<PSYSTEM_LOGICAL_PROCESSOR_INFORMATION_EX>(
                buffer.data()),
            &bytes) == FALSE) {
        throw windows_error("GetLogicalProcessorInformationEx");
    }

    ProcessorTopology result;
    DWORD offset = 0U;
    while (offset < bytes) {
        const auto* const entry =
            reinterpret_cast<const SYSTEM_LOGICAL_PROCESSOR_INFORMATION_EX*>(
                buffer.data() + offset);
        if (entry->Size == 0U || entry->Size > bytes - offset) {
            throw std::runtime_error(
                "Windows returned an invalid processor-topology record");
        }
        if (entry->Relationship == RelationProcessorCore) {
            ++result.physical_core_count;
            const PROCESSOR_RELATIONSHIP& core = entry->Processor;
            for (WORD group_index = 0U;
                 group_index < core.GroupCount;
                 ++group_index) {
                const GROUP_AFFINITY& group = core.GroupMask[group_index];
                if (group.Group != 0U) {
                    continue;
                }
                const std::uintptr_t allowed_siblings =
                    static_cast<std::uintptr_t>(group.Mask) &
                    allowed_group0_affinity;
                if (allowed_siblings == 0U) {
                    continue;
                }
                const std::uintptr_t one_logical_processor =
                    allowed_siblings &
                    (~allowed_siblings + static_cast<std::uintptr_t>(1U));
                result.available_group0_core_masks.push_back(
                    one_logical_processor);
                break;
            }
        }
        offset += entry->Size;
    }
    return result;
}

std::uintptr_t selected_affinity_mask(
    const ProcessorTopology& topology,
    const std::uint32_t requested_cores) {
    if (requested_cores == 0U) {
        return 0U;
    }
    if (requested_cores > topology.available_group0_core_masks.size()) {
        std::ostringstream message;
        message << "requested " << requested_cores
                << " pinned physical cores, but only "
                << topology.available_group0_core_masks.size()
                << " distinct group-0 physical cores are available to this process";
        throw std::invalid_argument(message.str());
    }

    std::uintptr_t selected = 0U;
    for (std::uint32_t core = 0U; core < requested_cores; ++core) {
        selected |= topology.available_group0_core_masks[core];
    }
    return selected;
}

}  // namespace

ScopedWindowsScheduling::ScopedWindowsScheduling(
    const WindowsSchedulingRequest& request) {
    DWORD_PTR process_affinity = 0U;
    DWORD_PTR system_affinity = 0U;
    if (GetProcessAffinityMask(
            GetCurrentProcess(),
            &process_affinity,
            &system_affinity) == FALSE) {
        throw windows_error("GetProcessAffinityMask");
    }
    static_cast<void>(system_affinity);
    previous_affinity_mask_ =
        static_cast<std::uintptr_t>(process_affinity);
    previous_process_priority_ =
        static_cast<std::uint32_t>(GetPriorityClass(GetCurrentProcess()));
    previous_thread_priority_ =
        GetThreadPriority(GetCurrentThread());
    if (previous_process_priority_ == 0U) {
        throw windows_error("GetPriorityClass");
    }
    if (previous_thread_priority_ == THREAD_PRIORITY_ERROR_RETURN) {
        throw windows_error("GetThreadPriority");
    }

    const ProcessorTopology topology =
        processor_topology(previous_affinity_mask_);
    const std::uintptr_t affinity_mask =
        selected_affinity_mask(topology, request.pinned_physical_cores);
    if (request.core_allocation_policy ==
            WindowsCoreAllocationPolicy::role_based &&
        request.pinned_physical_cores < 4U) {
        throw std::invalid_argument(
            "role-based core allocation requires at least 4 pinned physical cores");
    }
    std::uintptr_t coordinator_affinity_mask = 0U;
    std::uintptr_t background_affinity_mask = 0U;
    std::vector<std::uint64_t> compute_affinity_masks;
    if (request.core_allocation_policy ==
        WindowsCoreAllocationPolicy::role_based) {
        // The first group-0 logical processor commonly receives more Windows
        // timer, driver and DPC activity. Keep the serial real-time
        // coordinator off that processor; compute workers merely prefer the
        // remaining cores and can migrate if one is briefly unavailable.
        constexpr std::uint32_t coordinator_core = 1U;
        coordinator_affinity_mask =
            topology.available_group0_core_masks[coordinator_core];
        background_affinity_mask =
            topology.available_group0_core_masks[
                request.pinned_physical_cores - 1U];
        compute_affinity_masks.reserve(
            request.pinned_physical_cores - 2U);
        for (std::uint32_t core = 0U;
             core + 1U < request.pinned_physical_cores;
             ++core) {
            if (core == coordinator_core) {
                continue;
            }
            compute_affinity_masks.push_back(
                static_cast<std::uint64_t>(
                    topology.available_group0_core_masks[core]));
        }
    }
    report_ = WindowsSchedulingReport{
        .physical_core_count = topology.physical_core_count,
        .available_group0_physical_core_count =
            static_cast<std::uint32_t>(
                topology.available_group0_core_masks.size()),
        .pinned_physical_cores = request.pinned_physical_cores,
        .affinity_mask = static_cast<std::uint64_t>(affinity_mask),
        .coordinator_affinity_mask =
            static_cast<std::uint64_t>(coordinator_affinity_mask),
        .compute_affinity_masks = std::move(compute_affinity_masks),
        .background_affinity_mask =
            static_cast<std::uint64_t>(background_affinity_mask),
        .priority_class = request.priority_class,
        .core_allocation_policy = request.core_allocation_policy,
        .thread_priority = request.priority_class == WindowsPriorityClass::high
            ? std::string_view{"highest"}
            : std::string_view{"normal"},
    };

    try {
        if (request.priority_class == WindowsPriorityClass::high) {
            if (SetPriorityClass(
                    GetCurrentProcess(), HIGH_PRIORITY_CLASS) == FALSE) {
                throw windows_error(
                    "SetPriorityClass(HIGH_PRIORITY_CLASS)");
            }
            priority_changed_ = true;
            if (SetThreadPriority(
                    GetCurrentThread(), THREAD_PRIORITY_HIGHEST) == FALSE) {
                throw windows_error(
                    "SetThreadPriority(THREAD_PRIORITY_HIGHEST)");
            }
        }
        if (affinity_mask != 0U) {
            if (SetProcessAffinityMask(
                    GetCurrentProcess(),
                    static_cast<DWORD_PTR>(affinity_mask)) == FALSE) {
                throw windows_error("SetProcessAffinityMask");
            }
            affinity_changed_ = true;
        }
        if (coordinator_affinity_mask != 0U) {
            const DWORD_PTR previous = SetThreadAffinityMask(
                GetCurrentThread(),
                static_cast<DWORD_PTR>(coordinator_affinity_mask));
            if (previous == 0U) {
                throw windows_error(
                    "SetThreadAffinityMask(coordinator)");
            }
            previous_thread_affinity_mask_ =
                static_cast<std::uintptr_t>(previous);
            thread_affinity_changed_ = true;
        }
    } catch (...) {
        restore();
        throw;
    }
}

ScopedWindowsScheduling::~ScopedWindowsScheduling() {
    restore();
}

void ScopedWindowsScheduling::restore() noexcept {
    if (affinity_changed_) {
        static_cast<void>(SetProcessAffinityMask(
            GetCurrentProcess(),
            static_cast<DWORD_PTR>(previous_affinity_mask_)));
        affinity_changed_ = false;
    }
    // Restore the broader process mask before restoring the coordinator's
    // previous thread mask; Windows rejects a thread mask containing CPUs not
    // yet present in the process mask.
    if (thread_affinity_changed_) {
        static_cast<void>(SetThreadAffinityMask(
            GetCurrentThread(),
            static_cast<DWORD_PTR>(previous_thread_affinity_mask_)));
        thread_affinity_changed_ = false;
    }
    if (priority_changed_) {
        static_cast<void>(SetThreadPriority(
            GetCurrentThread(), previous_thread_priority_));
        static_cast<void>(SetPriorityClass(
            GetCurrentProcess(),
            static_cast<DWORD>(previous_process_priority_)));
        priority_changed_ = false;
    }
}

std::string_view to_string(const WindowsPriorityClass value) noexcept {
    switch (value) {
    case WindowsPriorityClass::normal:
        return "normal";
    case WindowsPriorityClass::high:
        return "high";
    }
    return "unknown";
}

std::string_view to_string(
    const WindowsCoreAllocationPolicy value) noexcept {
    switch (value) {
    case WindowsCoreAllocationPolicy::shared:
        return "shared";
    case WindowsCoreAllocationPolicy::role_based:
        return "role-based";
    }
    return "unknown";
}

bool try_set_current_thread_affinity(
    const std::uint64_t affinity_mask) noexcept {
    if (affinity_mask == 0U) {
        return true;
    }
    return SetThreadAffinityMask(
        GetCurrentThread(),
        static_cast<DWORD_PTR>(affinity_mask)) != 0U;
}

bool try_set_current_thread_ideal_processor(
    const std::uint64_t preferred_affinity_mask) noexcept {
    if (preferred_affinity_mask == 0U) {
        return true;
    }
    const unsigned long processor_number =
        static_cast<unsigned long>(
            std::countr_zero(preferred_affinity_mask));
    if (processor_number >
        static_cast<unsigned long>(MAXIMUM_PROCESSORS - 1U)) {
        return false;
    }
    PROCESSOR_NUMBER preferred{
        .Group = 0U,
        .Number = static_cast<BYTE>(processor_number),
        .Reserved = 0U,
    };
    return SetThreadIdealProcessorEx(
        GetCurrentThread(), &preferred, nullptr) != FALSE;
}

std::uint64_t current_thread_cpu_time_100ns() {
    FILETIME creation{};
    FILETIME exit{};
    FILETIME kernel{};
    FILETIME user{};
    if (GetThreadTimes(
            GetCurrentThread(),
            &creation,
            &exit,
            &kernel,
            &user) == FALSE) {
        throw windows_error("GetThreadTimes");
    }
    const auto to_uint64 = [](const FILETIME& value) {
        ULARGE_INTEGER converted{};
        converted.LowPart = value.dwLowDateTime;
        converted.HighPart = value.dwHighDateTime;
        return converted.QuadPart;
    };
    return to_uint64(kernel) + to_uint64(user);
}

std::uint64_t current_process_cpu_cycle_time() {
    ULONG64 cycles{};
    if (QueryProcessCycleTime(GetCurrentProcess(), &cycles) == FALSE) {
        throw windows_error("QueryProcessCycleTime");
    }
    return static_cast<std::uint64_t>(cycles);
}

}  // namespace pts::runtime
