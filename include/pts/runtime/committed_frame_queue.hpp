#pragma once

#include "pts/core/state.hpp"
#include "pts/runtime/execution_control.hpp"
#include "pts/solver/five_equation_network.hpp"

#include <chrono>
#include <condition_variable>
#include <cstddef>
#include <cstdint>
#include <exception>
#include <functional>
#include <mutex>
#include <span>
#include <thread>
#include <vector>

namespace pts::runtime {

enum class FrameOverflowPolicy : std::uint32_t {
    block = 0,
    reject_newest = 1,
};

struct CommittedResultFrame {
    double time_s{};
    core::ModelState current_state;
    core::ModelState previous_state;
    std::vector<double> equation_block_inputs;
    std::vector<solver::ThermalObservation> thermal_observations;
    solver::NetworkStepResult step_result;
    RunStatusCode runtime_status{RunStatusCode::running};
    double interval_s{};
    bool sample_fresh{};
    bool write_engineering{};
};

struct CommittedResultFrameView {
    double time_s{};
    const core::ModelState* current_state{};
    const core::ModelState* previous_state{};
    std::span<const double> equation_block_inputs;
    std::span<const solver::ThermalObservation> thermal_observations;
    const solver::NetworkStepResult* step_result{};
    RunStatusCode runtime_status{RunStatusCode::running};
    double interval_s{};
    bool sample_fresh{};
    bool write_engineering{};
    bool delivery_required{};
};

struct CommittedFrameQueueStatistics {
    std::size_t capacity_frames{};
    std::size_t peak_queued_frames{};
    std::uint64_t published_frames{};
    std::uint64_t consumed_frames{};
    std::uint64_t rejected_frames{};
    std::uint64_t enqueue_wait_count{};
    std::chrono::nanoseconds enqueue_wait_time{};
};

// Preallocates all model-sized frame storage before fixed-cycle execution.
// The producer copies a committed state into an available slot without text
// formatting or heap growth. In real-time mode reject_newest prevents a slow
// recorder from applying backpressure; offline mode may select block to retain
// every requested sample.
class CommittedFrameQueue {
public:
    using Consumer = std::function<void(const CommittedResultFrame&)>;

    CommittedFrameQueue(
        std::size_t capacity_frames,
        const core::ModelState& state_shape,
        std::size_t equation_block_input_count,
        FrameOverflowPolicy overflow_policy,
        Consumer consumer,
        std::uint64_t worker_affinity_mask = 0U,
        std::size_t thermal_observation_count = 0U);
    ~CommittedFrameQueue();

    CommittedFrameQueue(const CommittedFrameQueue&) = delete;
    CommittedFrameQueue& operator=(const CommittedFrameQueue&) = delete;

    [[nodiscard]] bool publish(const CommittedResultFrameView& frame);
    void close();

    [[nodiscard]] CommittedFrameQueueStatistics statistics() const;

private:
    void worker_loop() noexcept;
    void rethrow_worker_failure_locked() const;

    std::vector<CommittedResultFrame> frames_;
    FrameOverflowPolicy overflow_policy_{};
    Consumer consumer_;
    std::uint64_t worker_affinity_mask_{};
    mutable std::mutex mutex_;
    std::condition_variable not_empty_;
    std::condition_variable not_full_;
    std::thread worker_;
    std::size_t head_{};
    std::size_t tail_{};
    std::size_t queued_{};
    bool closing_{};
    bool closed_{};
    std::exception_ptr worker_failure_;
    CommittedFrameQueueStatistics statistics_;
};

}  // namespace pts::runtime
