#pragma once

#include <chrono>
#include <condition_variable>
#include <cstddef>
#include <cstdint>
#include <exception>
#include <functional>
#include <mutex>
#include <ostream>
#include <string>
#include <thread>
#include <vector>

namespace pts::runtime {

struct AsyncTextWriterStatistics {
    std::size_t capacity_rows{};
    std::size_t peak_queued_rows{};
    std::uint64_t enqueue_wait_count{};
    std::chrono::nanoseconds enqueue_wait_time{};
    std::uint64_t rows_written{};
    std::uint64_t bytes_written{};
};

// Moves prepared text or deferred result production away from the real-time
// coordination thread. The queue has a fixed row count. If the writer cannot
// keep up, write() waits for space instead of dropping data; the wall-clock
// pacer will then expose the delay as a release/deadline failure.
class BoundedAsyncTextWriter {
public:
    using RowProducer = std::function<std::string()>;

    BoundedAsyncTextWriter(
        std::ostream& stream,
        std::size_t capacity_rows,
        std::size_t reserved_bytes_per_row,
        std::size_t flush_every_rows = 0U,
        std::uint64_t worker_affinity_mask = 0U);
    ~BoundedAsyncTextWriter();

    BoundedAsyncTextWriter(const BoundedAsyncTextWriter&) = delete;
    BoundedAsyncTextWriter& operator=(const BoundedAsyncTextWriter&) = delete;

    void write(std::string row);
    void write_deferred(RowProducer producer);
    void close();

    [[nodiscard]] AsyncTextWriterStatistics statistics() const;

private:
    void worker_loop() noexcept;
    void rethrow_worker_failure_locked() const;

    std::ostream& stream_;
    std::vector<std::string> rows_;
    std::vector<RowProducer> producers_;
    mutable std::mutex mutex_;
    std::condition_variable not_empty_;
    std::condition_variable not_full_;
    std::thread worker_;
    std::size_t head_{};
    std::size_t tail_{};
    std::size_t queued_{};
    std::size_t flush_every_rows_{};
    std::uint64_t worker_affinity_mask_{};
    bool closing_{};
    bool closed_{};
    std::exception_ptr worker_failure_;
    AsyncTextWriterStatistics statistics_;
};

}  // namespace pts::runtime
