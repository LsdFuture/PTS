#include "pts/runtime/async_text_writer.hpp"
#include "pts/runtime/windows_scheduling.hpp"

#include <Windows.h>

#include <algorithm>
#include <stdexcept>
#include <utility>

namespace pts::runtime {

BoundedAsyncTextWriter::BoundedAsyncTextWriter(
    std::ostream& stream,
    const std::size_t capacity_rows,
    const std::size_t reserved_bytes_per_row,
    const std::size_t flush_every_rows,
    const std::uint64_t worker_affinity_mask)
    : stream_(stream),
      rows_(capacity_rows),
      producers_(capacity_rows),
      flush_every_rows_(flush_every_rows),
      worker_affinity_mask_(worker_affinity_mask) {
    if (capacity_rows == 0U) {
        throw std::invalid_argument(
            "async text writer queue capacity must be positive");
    }
    for (std::string& row : rows_) {
        row.reserve(reserved_bytes_per_row);
    }
    statistics_.capacity_rows = capacity_rows;
    worker_ = std::thread([this] { worker_loop(); });
}

BoundedAsyncTextWriter::~BoundedAsyncTextWriter() {
    try {
        close();
    } catch (...) {
        // Destructors cannot report an output failure. Explicit close() is
        // required on every normal and diagnosed model-run path.
    }
}

void BoundedAsyncTextWriter::write(std::string row) {
    std::unique_lock lock(mutex_);
    rethrow_worker_failure_locked();
    if (closing_) {
        throw std::logic_error("cannot write after async text writer close");
    }
    if (queued_ == rows_.size()) {
        const auto wait_started = std::chrono::steady_clock::now();
        ++statistics_.enqueue_wait_count;
        not_full_.wait(lock, [this] {
            return queued_ < rows_.size() || worker_failure_ || closing_;
        });
        statistics_.enqueue_wait_time +=
            std::chrono::steady_clock::now() - wait_started;
        rethrow_worker_failure_locked();
        if (closing_) {
            throw std::logic_error(
                "async text writer closed while waiting for queue space");
        }
    }
    rows_[tail_] = std::move(row);
    producers_[tail_] = {};
    tail_ = (tail_ + 1U) % rows_.size();
    ++queued_;
    statistics_.peak_queued_rows =
        std::max(statistics_.peak_queued_rows, queued_);
    lock.unlock();
    not_empty_.notify_one();
}

void BoundedAsyncTextWriter::write_deferred(RowProducer producer) {
    if (!producer) {
        throw std::invalid_argument(
            "async text writer row producer must be callable");
    }
    std::unique_lock lock(mutex_);
    rethrow_worker_failure_locked();
    if (closing_) {
        throw std::logic_error("cannot write after async text writer close");
    }
    if (queued_ == rows_.size()) {
        const auto wait_started = std::chrono::steady_clock::now();
        ++statistics_.enqueue_wait_count;
        not_full_.wait(lock, [this] {
            return queued_ < rows_.size() || worker_failure_ || closing_;
        });
        statistics_.enqueue_wait_time +=
            std::chrono::steady_clock::now() - wait_started;
        rethrow_worker_failure_locked();
        if (closing_) {
            throw std::logic_error(
                "async text writer closed while waiting for queue space");
        }
    }
    rows_[tail_].clear();
    producers_[tail_] = std::move(producer);
    tail_ = (tail_ + 1U) % rows_.size();
    ++queued_;
    statistics_.peak_queued_rows =
        std::max(statistics_.peak_queued_rows, queued_);
    lock.unlock();
    not_empty_.notify_one();
}

void BoundedAsyncTextWriter::close() {
    {
        std::lock_guard lock(mutex_);
        if (closed_) {
            rethrow_worker_failure_locked();
            return;
        }
        closing_ = true;
    }
    not_empty_.notify_one();
    not_full_.notify_all();
    if (worker_.joinable()) {
        worker_.join();
    }
    {
        std::lock_guard lock(mutex_);
        closed_ = true;
        rethrow_worker_failure_locked();
    }
}

AsyncTextWriterStatistics BoundedAsyncTextWriter::statistics() const {
    const std::lock_guard lock(mutex_);
    return statistics_;
}

void BoundedAsyncTextWriter::worker_loop() noexcept {
    try {
        static_cast<void>(try_set_current_thread_affinity(
            worker_affinity_mask_));
        if (SetThreadPriority(
                GetCurrentThread(),
                THREAD_PRIORITY_BELOW_NORMAL) == FALSE) {
            throw std::runtime_error(
                "cannot lower asynchronous output thread priority");
        }
        std::size_t rows_since_flush = 0U;
        while (true) {
            std::size_t row_index = 0U;
            RowProducer producer;
            {
                std::unique_lock lock(mutex_);
                not_empty_.wait(lock, [this] {
                    return queued_ > 0U || closing_;
                });
                if (queued_ == 0U && closing_) {
                    break;
                }
                row_index = head_;
                if (producers_[row_index]) {
                    producer = std::move(producers_[row_index]);
                }
            }

            const std::string deferred_row =
                producer ? producer() : std::string{};
            const std::string& row =
                producer ? deferred_row : rows_[row_index];
            stream_.write(
                row.data(),
                static_cast<std::streamsize>(row.size()));
            if (!stream_) {
                throw std::runtime_error("asynchronous text output write failed");
            }
            ++rows_since_flush;
            if (flush_every_rows_ > 0U &&
                rows_since_flush >= flush_every_rows_) {
                stream_.flush();
                if (!stream_) {
                    throw std::runtime_error(
                        "asynchronous text output periodic flush failed");
                }
                rows_since_flush = 0U;
            }

            {
                const std::lock_guard lock(mutex_);
                ++statistics_.rows_written;
                statistics_.bytes_written +=
                    static_cast<std::uint64_t>(row.size());
                rows_[row_index].clear();
                producers_[row_index] = {};
                head_ = (head_ + 1U) % rows_.size();
                --queued_;
            }
            not_full_.notify_one();
        }
        stream_.flush();
        if (!stream_) {
            throw std::runtime_error("asynchronous text output flush failed");
        }
    } catch (...) {
        {
            const std::lock_guard lock(mutex_);
            worker_failure_ = std::current_exception();
            closing_ = true;
        }
        not_full_.notify_all();
        not_empty_.notify_all();
    }
}

void BoundedAsyncTextWriter::rethrow_worker_failure_locked() const {
    if (worker_failure_) {
        std::rethrow_exception(worker_failure_);
    }
}

}  // namespace pts::runtime
