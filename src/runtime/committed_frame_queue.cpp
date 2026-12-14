#include "pts/runtime/committed_frame_queue.hpp"
#include "pts/runtime/windows_scheduling.hpp"

#include <Windows.h>

#include <algorithm>
#include <stdexcept>
#include <utility>

namespace pts::runtime {
namespace {

void copy_state_in_place(
    core::ModelState& destination,
    const core::ModelState& source) {
    if (destination.nodes.size() != source.nodes.size() ||
        destination.flows.size() != source.flows.size() ||
        destination.walls.size() != source.walls.size() ||
        destination.device_values.size() != source.device_values.size()) {
        throw std::invalid_argument(
            "committed result frame state shape changed during execution");
    }
    std::copy(source.nodes.begin(), source.nodes.end(), destination.nodes.begin());
    std::copy(source.flows.begin(), source.flows.end(), destination.flows.begin());
    std::copy(source.walls.begin(), source.walls.end(), destination.walls.begin());
    std::copy(
        source.device_values.begin(),
        source.device_values.end(),
        destination.device_values.begin());
    destination.committed_cycle = source.committed_cycle;
}

}  // namespace

CommittedFrameQueue::CommittedFrameQueue(
    const std::size_t capacity_frames,
    const core::ModelState& state_shape,
    const std::size_t equation_block_input_count,
    const FrameOverflowPolicy overflow_policy,
    Consumer consumer,
    const std::uint64_t worker_affinity_mask,
    const std::size_t thermal_observation_count)
    : frames_(capacity_frames),
      overflow_policy_(overflow_policy),
      consumer_(std::move(consumer)),
      worker_affinity_mask_(worker_affinity_mask) {
    if (capacity_frames == 0U) {
        throw std::invalid_argument(
            "committed frame queue capacity must be positive");
    }
    if (!consumer_) {
        throw std::invalid_argument(
            "committed frame queue consumer must be callable");
    }
    for (CommittedResultFrame& frame : frames_) {
        frame.current_state = state_shape;
        frame.previous_state = state_shape;
        frame.equation_block_inputs.resize(equation_block_input_count);
        frame.thermal_observations.resize(thermal_observation_count);
    }
    statistics_.capacity_frames = capacity_frames;
    worker_ = std::thread([this] { worker_loop(); });
}

CommittedFrameQueue::~CommittedFrameQueue() {
    try {
        close();
    } catch (...) {
        // Explicit close reports recorder failures on terminal run paths.
    }
}

bool CommittedFrameQueue::publish(
    const CommittedResultFrameView& frame) {
    if (frame.current_state == nullptr ||
        frame.previous_state == nullptr ||
        frame.step_result == nullptr) {
        throw std::invalid_argument(
            "committed result frame view is incomplete");
    }
    std::unique_lock lock(mutex_);
    rethrow_worker_failure_locked();
    if (closing_) {
        throw std::logic_error(
            "cannot publish after committed frame queue close");
    }
    if (queued_ == frames_.size()) {
        if (overflow_policy_ == FrameOverflowPolicy::reject_newest &&
            !frame.delivery_required) {
            ++statistics_.rejected_frames;
            return false;
        }
        const auto wait_started = std::chrono::steady_clock::now();
        ++statistics_.enqueue_wait_count;
        not_full_.wait(lock, [this] {
            return queued_ < frames_.size() || worker_failure_ || closing_;
        });
        statistics_.enqueue_wait_time +=
            std::chrono::steady_clock::now() - wait_started;
        rethrow_worker_failure_locked();
        if (closing_) {
            throw std::logic_error(
                "committed frame queue closed while waiting for space");
        }
    }

    CommittedResultFrame& destination = frames_[tail_];
    if (destination.equation_block_inputs.size() !=
        frame.equation_block_inputs.size()) {
        throw std::invalid_argument(
            "committed result frame input shape changed during execution");
    }
    destination.time_s = frame.time_s;
    if (destination.thermal_observations.size() != frame.thermal_observations.size()) {
        throw std::invalid_argument("committed thermal observation shape changed during execution");
    }
    std::copy(frame.thermal_observations.begin(), frame.thermal_observations.end(),
        destination.thermal_observations.begin());
    copy_state_in_place(destination.current_state, *frame.current_state);
    copy_state_in_place(destination.previous_state, *frame.previous_state);
    std::copy(
        frame.equation_block_inputs.begin(),
        frame.equation_block_inputs.end(),
        destination.equation_block_inputs.begin());
    destination.step_result = *frame.step_result;
    destination.runtime_status = frame.runtime_status;
    destination.interval_s = frame.interval_s;
    destination.sample_fresh = frame.sample_fresh;
    destination.write_engineering = frame.write_engineering;

    tail_ = (tail_ + 1U) % frames_.size();
    ++queued_;
    ++statistics_.published_frames;
    statistics_.peak_queued_frames =
        std::max(statistics_.peak_queued_frames, queued_);
    lock.unlock();
    not_empty_.notify_one();
    return true;
}

void CommittedFrameQueue::close() {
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
    std::lock_guard lock(mutex_);
    closed_ = true;
    rethrow_worker_failure_locked();
}

CommittedFrameQueueStatistics CommittedFrameQueue::statistics() const {
    std::lock_guard lock(mutex_);
    return statistics_;
}

void CommittedFrameQueue::worker_loop() noexcept {
    try {
        static_cast<void>(try_set_current_thread_affinity(
            worker_affinity_mask_));
        static_cast<void>(SetThreadPriority(
            GetCurrentThread(), THREAD_PRIORITY_BELOW_NORMAL));
        while (true) {
            std::size_t frame_index = 0U;
            {
                std::unique_lock lock(mutex_);
                not_empty_.wait(lock, [this] {
                    return queued_ > 0U || closing_;
                });
                if (queued_ == 0U && closing_) {
                    break;
                }
                frame_index = head_;
            }

            consumer_(frames_[frame_index]);

            {
                std::lock_guard lock(mutex_);
                head_ = (head_ + 1U) % frames_.size();
                --queued_;
                ++statistics_.consumed_frames;
            }
            not_full_.notify_one();
        }
    } catch (...) {
        {
            std::lock_guard lock(mutex_);
            worker_failure_ = std::current_exception();
            closing_ = true;
        }
        not_full_.notify_all();
        not_empty_.notify_all();
    }
}

void CommittedFrameQueue::rethrow_worker_failure_locked() const {
    if (worker_failure_) {
        std::rethrow_exception(worker_failure_);
    }
}

}  // namespace pts::runtime
