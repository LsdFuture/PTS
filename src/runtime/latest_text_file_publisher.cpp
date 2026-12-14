#include "pts/runtime/latest_text_file_publisher.hpp"
#include "pts/runtime/windows_scheduling.hpp"

#include <Windows.h>

#include <chrono>
#include <fstream>
#include <stdexcept>
#include <system_error>
#include <utility>

namespace pts::runtime {
namespace {

std::filesystem::path temporary_path_for(
    const std::filesystem::path& output_file) {
    std::filesystem::path temporary = output_file;
    temporary +=
        ".tmp-" + std::to_string(GetCurrentProcessId()) + "-" +
        std::to_string(
            std::chrono::steady_clock::now().time_since_epoch().count());
    return temporary;
}

bool is_transient_replace_error(const DWORD error) noexcept {
    return error == ERROR_ACCESS_DENIED ||
        error == ERROR_SHARING_VIOLATION ||
        error == ERROR_LOCK_VIOLATION;
}

std::uint64_t write_atomically(
    const std::filesystem::path& output_file,
    const std::string& document) {
    std::error_code directory_error;
    if (output_file.has_parent_path()) {
        std::filesystem::create_directories(
            output_file.parent_path(), directory_error);
        if (directory_error) {
            throw std::runtime_error(
                "cannot create status output directory: " +
                directory_error.message());
        }
    }
    const auto temporary = temporary_path_for(output_file);
    {
        std::ofstream stream(temporary, std::ios::binary | std::ios::trunc);
        if (!stream) {
            throw std::runtime_error(
                "cannot create temporary status document: " +
                temporary.string());
        }
        stream.write(
            document.data(), static_cast<std::streamsize>(document.size()));
        stream.flush();
        if (!stream) {
            throw std::runtime_error(
                "cannot write temporary status document: " +
                temporary.string());
        }
    }
    // A desktop host may have an asynchronous read outstanding while its
    // event loop is busy rendering a result frame. Keep retrying on the
    // background publisher long enough to outlive that bounded reader hold;
    // this delay never enters the solver or coordination thread.
    constexpr std::uint32_t maximum_attempts = 12U;
    std::uint64_t retries = 0U;
    DWORD last_error = ERROR_SUCCESS;
    for (std::uint32_t attempt = 0U; attempt < maximum_attempts; ++attempt) {
        if (MoveFileExW(
                temporary.c_str(),
                output_file.c_str(),
                MOVEFILE_REPLACE_EXISTING | MOVEFILE_WRITE_THROUGH) != FALSE) {
            return retries;
        }
        last_error = GetLastError();
        if (!is_transient_replace_error(last_error) ||
            attempt + 1U == maximum_attempts) {
            break;
        }
        ++retries;
        std::this_thread::sleep_for(
            std::chrono::milliseconds(1U << attempt));
    }
    std::error_code ignored;
    std::filesystem::remove(temporary, ignored);
    throw std::system_error(
        static_cast<int>(last_error),
        std::system_category(),
        "cannot atomically publish status document after " +
            std::to_string(retries) + " transient retries");
}

}  // namespace

LatestTextFilePublisher::LatestTextFilePublisher(
    std::filesystem::path output_file,
    const std::uint64_t worker_affinity_mask)
    : output_file_(std::move(output_file)),
      worker_affinity_mask_(worker_affinity_mask) {
    if (output_file_.empty()) {
        throw std::invalid_argument(
            "latest text file publisher output must not be empty");
    }
    worker_ = std::thread([this] { worker_loop(); });
}

LatestTextFilePublisher::~LatestTextFilePublisher() {
    try {
        close();
    } catch (...) {
        // Destructors cannot report an output failure. Production call sites
        // explicitly close the publisher on terminal run paths.
    }
}

void LatestTextFilePublisher::publish(std::string document) {
    std::lock_guard lock(mutex_);
    rethrow_worker_failure_locked();
    if (closing_ || closed_) {
        throw std::logic_error(
            "cannot publish after latest text file publisher close");
    }
    ++statistics_.published_updates;
    if (pending_.has_value()) {
        ++statistics_.overwritten_updates;
    }
    pending_ = std::move(document);
    changed_.notify_one();
}

void LatestTextFilePublisher::close() {
    {
        std::lock_guard lock(mutex_);
        if (closed_) {
            rethrow_worker_failure_locked();
            return;
        }
        closing_ = true;
    }
    changed_.notify_one();
    if (worker_.joinable()) {
        worker_.join();
    }
    std::lock_guard lock(mutex_);
    closed_ = true;
    rethrow_worker_failure_locked();
}

LatestTextFilePublisherStatistics LatestTextFilePublisher::statistics() const {
    std::lock_guard lock(mutex_);
    return statistics_;
}

void LatestTextFilePublisher::worker_loop() noexcept {
    try {
        static_cast<void>(try_set_current_thread_affinity(
            worker_affinity_mask_));
        static_cast<void>(SetThreadPriority(
            GetCurrentThread(), THREAD_PRIORITY_BELOW_NORMAL));
        while (true) {
            std::string document;
            {
                std::unique_lock lock(mutex_);
                changed_.wait(lock, [this] {
                    return pending_.has_value() || closing_;
                });
                if (!pending_.has_value() && closing_) {
                    break;
                }
                document = std::move(*pending_);
                pending_.reset();
            }
            const std::uint64_t replacement_retries =
                write_atomically(output_file_, document);
            {
                std::lock_guard lock(mutex_);
                ++statistics_.written_updates;
                statistics_.bytes_written +=
                    static_cast<std::uint64_t>(document.size());
                statistics_.atomic_replace_retries += replacement_retries;
            }
        }
    } catch (...) {
        std::lock_guard lock(mutex_);
        worker_failure_ = std::current_exception();
        pending_.reset();
        closing_ = true;
    }
}

void LatestTextFilePublisher::rethrow_worker_failure_locked() const {
    if (worker_failure_) {
        std::rethrow_exception(worker_failure_);
    }
}

}  // namespace pts::runtime
