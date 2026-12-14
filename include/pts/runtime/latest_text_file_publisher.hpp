#pragma once

#include <condition_variable>
#include <cstdint>
#include <exception>
#include <filesystem>
#include <mutex>
#include <optional>
#include <string>
#include <thread>

namespace pts::runtime {

struct LatestTextFilePublisherStatistics {
    std::uint64_t published_updates{};
    std::uint64_t overwritten_updates{};
    std::uint64_t written_updates{};
    std::uint64_t bytes_written{};
    std::uint64_t atomic_replace_retries{};
};

// Publishes status-like text documents on a low-priority worker. Only the
// newest pending document is retained, so a slow filesystem cannot apply
// backpressure to the real-time coordination thread. Each visible update is
// installed by an atomic Windows file replacement.
class LatestTextFilePublisher {
public:
    explicit LatestTextFilePublisher(
        std::filesystem::path output_file,
        std::uint64_t worker_affinity_mask = 0U);
    ~LatestTextFilePublisher();

    LatestTextFilePublisher(const LatestTextFilePublisher&) = delete;
    LatestTextFilePublisher& operator=(const LatestTextFilePublisher&) = delete;

    void publish(std::string document);
    void close();

    [[nodiscard]] LatestTextFilePublisherStatistics statistics() const;

private:
    void worker_loop() noexcept;
    void rethrow_worker_failure_locked() const;

    std::filesystem::path output_file_;
    mutable std::mutex mutex_;
    std::condition_variable changed_;
    std::optional<std::string> pending_;
    bool closing_{};
    bool closed_{};
    std::exception_ptr worker_failure_;
    LatestTextFilePublisherStatistics statistics_;
    std::uint64_t worker_affinity_mask_{};
    std::thread worker_;
};

}  // namespace pts::runtime
