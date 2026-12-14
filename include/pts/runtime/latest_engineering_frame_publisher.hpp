#pragma once

#include <condition_variable>
#include <cstdint>
#include <mutex>
#include <optional>
#include <string>
#include <string_view>
#include <thread>

namespace pts::runtime {

struct LatestEngineeringFramePublisherStatistics {
    bool connected{};
    bool failed{};
    std::uint64_t published_frames{};
    std::uint64_t overwritten_frames{};
    std::uint64_t sent_frames{};
    std::uint64_t rejected_after_failure{};
    std::uint64_t bytes_sent{};
    std::uint64_t last_sequence_sent{};
};

// Sends a latest-only engineering-result stream to a loopback consumer. The
// producer only replaces one pending frame; socket waits occur on a dedicated
// low-priority thread and therefore cannot backpressure the solver or archive
// writer. Construction performs the loopback connection and protocol hello
// before the real-time loop starts.
class LatestEngineeringFramePublisher {
public:
    LatestEngineeringFramePublisher(
        std::string endpoint,
        std::string token,
        std::string csv_header,
        std::uint64_t worker_affinity_mask = 0U);
    ~LatestEngineeringFramePublisher();

    LatestEngineeringFramePublisher(
        const LatestEngineeringFramePublisher&) = delete;
    LatestEngineeringFramePublisher& operator=(
        const LatestEngineeringFramePublisher&) = delete;

    [[nodiscard]] bool publish(
        std::uint64_t sequence,
        std::string_view csv_row);
    void close() noexcept;

    [[nodiscard]] LatestEngineeringFramePublisherStatistics statistics()
        const;

private:
    void worker_loop() noexcept;
    void send_all(std::string_view message);

    std::uintptr_t socket_handle_{};
    bool winsock_started_{};
    mutable std::mutex mutex_;
    std::condition_variable changed_;
    std::optional<std::string> pending_;
    std::uint64_t pending_sequence_{};
    bool closing_{};
    bool closed_{};
    LatestEngineeringFramePublisherStatistics statistics_;
    std::uint64_t worker_affinity_mask_{};
    std::thread worker_;
};

}  // namespace pts::runtime
