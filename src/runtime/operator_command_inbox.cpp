#include "pts/runtime/operator_command_inbox.hpp"
#include "pts/runtime/windows_scheduling.hpp"

#include <Windows.h>

#include <chrono>
#include <fstream>
#include <stdexcept>
#include <utility>

#include <nlohmann/json.hpp>

namespace pts::runtime {

namespace {

using Json = nlohmann::json;

}  // namespace

OperatorCommandInbox::OperatorCommandInbox(
    std::filesystem::path command_file,
    const std::size_t maximum_distinct_inputs,
    const std::uint64_t worker_affinity_mask)
    : command_file_(std::move(command_file)),
      maximum_distinct_inputs_(maximum_distinct_inputs),
      worker_affinity_mask_(worker_affinity_mask) {
    if (command_file_.empty()) {
        throw std::invalid_argument("operator command file must not be empty");
    }
    if (maximum_distinct_inputs_ == 0U) {
        throw std::invalid_argument(
            "operator command inbox capacity must be positive");
    }
}

OperatorCommandInbox::~OperatorCommandInbox() {
    stop();
}

void OperatorCommandInbox::start() {
    if (worker_.joinable()) {
        return;
    }
    std::error_code error;
    if (command_file_.has_parent_path()) {
        std::filesystem::create_directories(
            command_file_.parent_path(), error);
        if (error) {
            throw std::runtime_error(
                "cannot create operator control directory: " +
                error.message());
        }
    }
    {
        std::ofstream reset(command_file_, std::ios::trunc);
        if (!reset) {
            throw std::runtime_error(
                "cannot create operator command file: " +
                command_file_.string());
        }
    }
    stop_requested_.store(false, std::memory_order_release);
    worker_ = std::thread([this] { worker_loop(); });
}

void OperatorCommandInbox::stop() {
    stop_requested_.store(true, std::memory_order_release);
    if (worker_.joinable()) {
        worker_.join();
    }
}

std::vector<OperatorInputCommand> OperatorCommandInbox::drain() {
    std::lock_guard lock(mutex_);
    std::vector<OperatorInputCommand> commands;
    commands.reserve(pending_.size());
    for (auto& [input_id, command] : pending_) {
        (void)input_id;
        commands.push_back(std::move(command));
    }
    pending_.clear();
    return commands;
}

OperatorCommandInboxStatistics OperatorCommandInbox::statistics() const {
    const std::lock_guard lock(mutex_);
    return statistics_;
}

void OperatorCommandInbox::worker_loop() noexcept {
    try {
        static_cast<void>(try_set_current_thread_affinity(
            worker_affinity_mask_));
        static_cast<void>(SetThreadPriority(
            GetCurrentThread(), THREAD_PRIORITY_BELOW_NORMAL));
        std::ifstream stream(command_file_);
        if (!stream) {
            throw std::runtime_error("cannot open operator command inbox");
        }
        while (!stop_requested_.load(std::memory_order_acquire)) {
            std::string line;
            if (!std::getline(stream, line)) {
                stream.clear();
                std::this_thread::sleep_for(std::chrono::milliseconds(5));
                continue;
            }
            try {
                const Json document = Json::parse(line);
                if (!document.is_object() ||
                    !document.contains("input_id") ||
                    !document.at("input_id").is_string() ||
                    !document.contains("value") ||
                    !document.at("value").is_number() ||
                    !document.contains("sequence") ||
                    (!document.at("sequence").is_number_unsigned() &&
                     !document.at("sequence").is_number_integer())) {
                    throw std::invalid_argument(
                        "operator command has an invalid shape");
                }
                OperatorInputCommand command{
                    .input_id =
                        document.at("input_id").get<std::string>(),
                    .value = document.at("value").get<double>(),
                    .sequence =
                        document.at("sequence").get<std::uint64_t>(),
                };
                std::lock_guard lock(mutex_);
                ++statistics_.parsed_commands;
                const auto found = pending_.find(command.input_id);
                if (found != pending_.end()) {
                    if (command.sequence <= found->second.sequence) {
                        ++statistics_.stale_commands;
                        continue;
                    }
                    found->second = std::move(command);
                    ++statistics_.overwritten_commands;
                    continue;
                }
                if (pending_.size() >= maximum_distinct_inputs_) {
                    ++statistics_.capacity_rejections;
                    continue;
                }
                pending_.emplace(command.input_id, std::move(command));
            } catch (const std::exception&) {
                std::lock_guard lock(mutex_);
                ++statistics_.malformed_lines;
            }
        }
    } catch (...) {
        std::lock_guard lock(mutex_);
        ++statistics_.malformed_lines;
    }
}

}  // namespace pts::runtime
