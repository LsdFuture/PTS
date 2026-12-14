#pragma once

#include <atomic>
#include <cstddef>
#include <cstdint>
#include <filesystem>
#include <mutex>
#include <string>
#include <thread>
#include <unordered_map>
#include <vector>

namespace pts::runtime {

struct OperatorInputCommand {
    std::string input_id;
    double value{};
    std::uint64_t sequence{};
};

struct OperatorCommandInboxStatistics {
    std::uint64_t parsed_commands{};
    std::uint64_t malformed_lines{};
    std::uint64_t stale_commands{};
    std::uint64_t overwritten_commands{};
    std::uint64_t capacity_rejections{};
};

// Reads local operator commands away from the real-time coordination thread.
// At most one newest command is retained for each input ID. File polling,
// JSON parsing, and text allocation never occur in the solver cycle.
class OperatorCommandInbox {
public:
    OperatorCommandInbox(
        std::filesystem::path command_file,
        std::size_t maximum_distinct_inputs = 256U,
        std::uint64_t worker_affinity_mask = 0U);
    ~OperatorCommandInbox();

    OperatorCommandInbox(const OperatorCommandInbox&) = delete;
    OperatorCommandInbox& operator=(const OperatorCommandInbox&) = delete;

    void start();
    void stop();
    [[nodiscard]] std::vector<OperatorInputCommand> drain();
    [[nodiscard]] OperatorCommandInboxStatistics statistics() const;
    [[nodiscard]] const std::filesystem::path& command_file() const noexcept {
        return command_file_;
    }

private:
    void worker_loop() noexcept;

    std::filesystem::path command_file_;
    std::size_t maximum_distinct_inputs_{};
    std::uint64_t worker_affinity_mask_{};
    mutable std::mutex mutex_;
    std::unordered_map<std::string, OperatorInputCommand> pending_;
    OperatorCommandInboxStatistics statistics_;
    std::atomic_bool stop_requested_{false};
    std::thread worker_;
};

}  // namespace pts::runtime
