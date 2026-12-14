#include "pts/solver/five_equation_network.hpp"
#include "newton_trial_acceptance.hpp"

#include "pts/physics/flow_domain.hpp"
#include "pts/runtime/windows_scheduling.hpp"

#include "pts/solver/network_equation_assembly.hpp"
#include "pts/thermo/seuif97_phase_backend.hpp"

#include "pts/solver/static_condensation_solver.hpp"
#include <algorithm>
#include <array>
#include <cmath>
#include <condition_variable>
#include <exception>
#include <iomanip>
#include <limits>
#include <mutex>
#include <sstream>
#include <stdexcept>
#include <string_view>
#include <thread>
#include <utility>

namespace pts::solver {
namespace {

constexpr double thermal_appearance_enthalpy_gap_j_kg = 2'000.0;

std::string block_validation_detail(
    const CompiledEquationBlock& block,
    const core::ModelState& candidate) {
    try {
        return block.state_validation_detail(candidate);
    } catch (const std::exception& error) {
        return std::string("validation explanation unavailable: ") + error.what();
    } catch (...) {
        return "validation explanation unavailable";
    }
}

std::size_t limited_lane_count(
    const std::size_t requested,
    const SolverParallelExecutionConfig& config) {
    if (config.maximum_lanes == 0U) {
        return requested;
    }
    return std::min(requested, std::max<std::size_t>(1U, config.maximum_lanes));
}

bool solve_dense_system_in_place(
    const std::span<double> matrix,
    const std::span<double> right_hand_side,
    const std::size_t size) {
    if (size == 0U || matrix.size() < size * size ||
        right_hand_side.size() < size) {
        return false;
    }
    double matrix_norm = 0.0;
    for (std::size_t index = 0U; index < size * size; ++index) {
        if (!std::isfinite(matrix[index])) {
            return false;
        }
        matrix_norm = std::max(matrix_norm, std::abs(matrix[index]));
    }
    const double pivot_tolerance =
        std::max(1.0e-14 * matrix_norm, 1.0e-15);
    for (std::size_t pivot = 0U; pivot < size; ++pivot) {
        std::size_t pivot_row = pivot;
        double pivot_magnitude =
            std::abs(matrix[pivot * size + pivot]);
        for (std::size_t row = pivot + 1U; row < size; ++row) {
            const double magnitude =
                std::abs(matrix[row * size + pivot]);
            if (magnitude > pivot_magnitude) {
                pivot_magnitude = magnitude;
                pivot_row = row;
            }
        }
        if (!std::isfinite(pivot_magnitude) ||
            pivot_magnitude <= pivot_tolerance) {
            return false;
        }
        if (pivot_row != pivot) {
            for (std::size_t column = pivot; column < size; ++column) {
                std::swap(
                    matrix[pivot * size + column],
                    matrix[pivot_row * size + column]);
            }
            std::swap(right_hand_side[pivot], right_hand_side[pivot_row]);
        }
        for (std::size_t row = pivot + 1U; row < size; ++row) {
            const double factor =
                matrix[row * size + pivot] /
                matrix[pivot * size + pivot];
            matrix[row * size + pivot] = 0.0;
            for (std::size_t column = pivot + 1U;
                 column < size; ++column) {
                matrix[row * size + column] -=
                    factor * matrix[pivot * size + column];
            }
            right_hand_side[row] -= factor * right_hand_side[pivot];
        }
    }
    for (std::size_t reverse = size; reverse > 0U; --reverse) {
        const std::size_t row = reverse - 1U;
        double value = right_hand_side[row];
        for (std::size_t column = row + 1U; column < size; ++column) {
            value -= matrix[row * size + column] *
                right_hand_side[column];
        }
        const double diagonal = matrix[row * size + row];
        if (!std::isfinite(diagonal) ||
            std::abs(diagonal) <= pivot_tolerance) {
            return false;
        }
        right_hand_side[row] = value / diagonal;
        if (!std::isfinite(right_hand_side[row])) {
            return false;
        }
    }
    return true;
}

std::vector<FlowConnection> extract_connections(const BasicNetworkModel& model) {
    std::vector<FlowConnection> result;
    result.reserve(model.flows.size());
    for (const FlowPathModel& flow : model.flows) {
        result.push_back(flow.connection);
    }
    return result;
}

std::vector<WallConnection> extract_wall_connections(const BasicNetworkModel& model) {
    std::vector<WallConnection> result;
    result.reserve(model.heat_walls.size());
    for (const BasicHeatWallModel& wall : model.heat_walls) {
        result.push_back(WallConnection{.node = wall.node_index});
    }
    return result;
}

std::optional<double> characteristic_mass_flow(
    const BasicNetworkModel& model,
    const std::size_t block,
    const core::ModelState& committed) {
    if (model.equation_block_characteristic_mass_flow_device_values.empty()) {
        return std::nullopt;
    }
    const auto coordinate =
        model.equation_block_characteristic_mass_flow_device_values.at(block);
    if (!coordinate.has_value()) {
        return std::nullopt;
    }
    if (*coordinate >= committed.device_values.size()) {
        throw std::logic_error(
            "equation-block characteristic flow coordinate is outside the state");
    }
    return committed.device_values[*coordinate];
}

CscPattern make_system_pattern(
    const BasicNetworkModel& model,
    const DofLayout& layout,
    const std::span<const FlowConnection> connections) {
    const std::vector<WallConnection> walls = extract_wall_connections(model);
    std::vector<SparseEntry> device_entries =
        make_equation_block_sparsity(model.equation_blocks, layout);
    // A single-phase node solves total mass/energy while the missing-phase
    // rows impose alpha and seed enthalpy. Compile their row unions once.
    const std::size_t original_size = device_entries.size();
    for (std::size_t index = 0; index < original_size; ++index) {
        const auto entry = device_entries[index];
        if (entry.row < layout.node_count() * DofLayout::node_width) {
            device_entries.push_back({entry.row ^ 1U, entry.column});
        }
    }
    return CscPattern(layout, connections, walls, device_entries);
}

physics::DensityState density_state(const thermo::PhaseState& state) {
    return physics::DensityState{
        .density_kg_m3 = state.density_kg_m3,
        .d_density_d_pressure = state.d_density_d_pressure,
        .d_density_d_enthalpy = state.d_density_d_enthalpy,
    };
}

PhaseMode prescribed_boundary_phase_mode(const double void_fraction) noexcept {
    constexpr double phase_mode_tolerance = 1.0e-10;
    if (void_fraction <= phase_mode_tolerance) {
        return PhaseMode::liquid_only;
    }
    if (1.0 - void_fraction <= phase_mode_tolerance) {
        return PhaseMode::vapor_only;
    }
    return PhaseMode::two_phase;
}

void assign_state_vector(
    core::ModelState& target,
    const core::ModelState& source) {
    if (target.nodes.size() != source.nodes.size() ||
        target.flows.size() != source.flows.size() ||
        target.walls.size() != source.walls.size() ||
        target.device_values.size() != source.device_values.size()) {
        throw std::logic_error("preallocated model-state shape changed");
    }
    std::ranges::copy(source.nodes, target.nodes.begin());
    std::ranges::copy(source.flows, target.flows.begin());
    std::ranges::copy(source.walls, target.walls.begin());
    std::ranges::copy(source.device_values, target.device_values.begin());
    target.committed_cycle = source.committed_cycle;
}

}  // namespace

class PhasePropertyBatchEvaluator {
public:
    PhasePropertyBatchEvaluator(
        const std::vector<std::shared_ptr<const thermo::PhasePropertyBackend>>&
            backends,
        const std::size_t node_count,
        const SolverParallelExecutionConfig& parallel_execution)
        : backends_(backends),
          node_count_(node_count),
          // Keep small systems serial, use one persistent worker for the
          // medium system class, and retain the six-lane cap for large models.
          lane_count_(limited_lane_count(
              std::ranges::all_of(
                  backends,
                  [](const auto& backend) {
                      return backend->supports_concurrent_evaluation();
                  }) && node_count >= 32
                  ? std::min<std::size_t>(6, node_count)
                  : (std::ranges::all_of(
                         backends,
                         [](const auto& backend) {
                             return backend->supports_concurrent_evaluation();
                         }) && node_count >= 12
                         ? 2U
                         : 1U), parallel_execution)),
          worker_affinity_masks_(
              parallel_execution.worker_affinity_masks),
          errors_(lane_count_) {
        workers_.reserve(lane_count_ - 1);
        for (std::size_t lane = 1; lane < lane_count_; ++lane) {
            workers_.emplace_back([this, lane] { worker_loop(lane); });
        }
    }

    ~PhasePropertyBatchEvaluator() {
        {
            const std::lock_guard lock(mutex_);
            stopping_ = true;
            ++generation_;
        }
        start_.notify_all();
        for (std::thread& worker : workers_) {
            if (worker.joinable()) {
                worker.join();
            }
        }
    }

    PhasePropertyBatchEvaluator(const PhasePropertyBatchEvaluator&) = delete;
    PhasePropertyBatchEvaluator& operator=(const PhasePropertyBatchEvaluator&) = delete;

    [[nodiscard]] std::size_t lane_count() const noexcept {
        return lane_count_;
    }

    void evaluate(
        const std::vector<core::NodeState>& nodes,
        std::vector<thermo::PhaseState>& vapor,
        std::vector<thermo::PhaseState>& liquid) {
        if (nodes.size() != node_count_ || vapor.size() != node_count_ ||
            liquid.size() != node_count_) {
            throw std::invalid_argument("property batch shape does not match prepared model");
        }
        if (lane_count_ == 1) {
            evaluate_lane(0, nodes, vapor, liquid);
            return;
        }

        {
            const std::lock_guard lock(mutex_);
            nodes_ = &nodes;
            vapor_ = &vapor;
            liquid_ = &liquid;
            std::ranges::fill(errors_, std::exception_ptr{});
            pending_workers_ = workers_.size();
            ++generation_;
        }
        start_.notify_all();
        try {
            evaluate_lane(0, nodes, vapor, liquid);
        } catch (...) {
            errors_[0] = std::current_exception();
        }
        {
            std::unique_lock lock(mutex_);
            done_.wait(lock, [this] { return pending_workers_ == 0; });
        }
        for (const std::exception_ptr& error : errors_) {
            if (error) {
                std::rethrow_exception(error);
            }
        }
    }

private:
    void evaluate_lane(
        const std::size_t lane,
        const std::vector<core::NodeState>& nodes,
        std::vector<thermo::PhaseState>& vapor,
        std::vector<thermo::PhaseState>& liquid) const {
        const std::size_t begin = node_count_ * lane / lane_count_;
        const std::size_t end = node_count_ * (lane + 1) / lane_count_;
        for (std::size_t node = begin; node < end; ++node) {
            const core::NodeState& state = nodes[node];
            const thermo::PhasePropertyBackend& backend = *backends_[node];
            try {
                vapor[node] = backend.evaluate({
                    thermo::Phase::vapor,
                    state.pressure_pa,
                    state.vapor_enthalpy_j_kg});
            } catch (const std::exception& error) {
                throw std::runtime_error(
                    "node " + std::to_string(node) +
                    " vapor property evaluation failed at p=" +
                    std::to_string(state.pressure_pa) + " Pa, h=" +
                    std::to_string(state.vapor_enthalpy_j_kg) +
                    " J/kg: " + error.what());
            }
            try {
                liquid[node] = backend.evaluate({
                    thermo::Phase::liquid,
                    state.pressure_pa,
                    state.liquid_enthalpy_j_kg});
            } catch (const std::exception& error) {
                throw std::runtime_error(
                    "node " + std::to_string(node) +
                    " liquid property evaluation failed at p=" +
                    std::to_string(state.pressure_pa) + " Pa, h=" +
                    std::to_string(state.liquid_enthalpy_j_kg) +
                    " J/kg: " + error.what());
            }
        }
    }

    void worker_loop(const std::size_t lane) {
        if (lane > 0U &&
            lane - 1U < worker_affinity_masks_.size()) {
            static_cast<void>(runtime::try_set_current_thread_ideal_processor(
                worker_affinity_masks_[lane - 1U]));
        }
        std::uint64_t observed_generation = 0;
        while (true) {
            const std::vector<core::NodeState>* nodes = nullptr;
            std::vector<thermo::PhaseState>* vapor = nullptr;
            std::vector<thermo::PhaseState>* liquid = nullptr;
            {
                std::unique_lock lock(mutex_);
                start_.wait(lock, [this, observed_generation] {
                    return stopping_ || generation_ != observed_generation;
                });
                if (stopping_) {
                    return;
                }
                observed_generation = generation_;
                nodes = nodes_;
                vapor = vapor_;
                liquid = liquid_;
            }
            try {
                evaluate_lane(lane, *nodes, *vapor, *liquid);
            } catch (...) {
                errors_[lane] = std::current_exception();
            }
            {
                const std::lock_guard lock(mutex_);
                --pending_workers_;
                if (pending_workers_ == 0) {
                    done_.notify_one();
                }
            }
        }
    }

    const std::vector<std::shared_ptr<const thermo::PhasePropertyBackend>>&
        backends_;
    std::size_t node_count_{};
    std::size_t lane_count_{};
    std::vector<std::exception_ptr> errors_;
    std::mutex mutex_;
    std::condition_variable start_;
    std::condition_variable done_;
    const std::vector<core::NodeState>* nodes_{};
    std::vector<thermo::PhaseState>* vapor_{};
    std::vector<thermo::PhaseState>* liquid_{};
    std::size_t pending_workers_{};
    std::uint64_t generation_{};
    bool stopping_{};
    std::vector<std::uint64_t> worker_affinity_masks_;
    std::vector<std::thread> workers_;
};

// Device-domain checks are independent until their results are combined. Keep
// a small persistent worker set so large systems can validate expensive
// equipment candidates concurrently without changing equation-assembly order.
// A round-robin assignment distributes isolated expensive blocks more evenly
// than contiguous ranges while preserving deterministic result aggregation.
class EquationBlockValidityEvaluator {
public:
    explicit EquationBlockValidityEvaluator(
        const std::vector<std::unique_ptr<CompiledEquationBlock>>& blocks,
        const bool parallel_safe,
        const SolverParallelExecutionConfig& parallel_execution)
        : blocks_(blocks),
          block_count_(blocks.size()),
          lane_count_(limited_lane_count(
              parallel_safe && block_count_ >= 24U ? 4U :
              (parallel_safe && block_count_ >= 12U ? 2U : 1U),
              parallel_execution)),
          worker_affinity_masks_(
              parallel_execution.worker_affinity_masks),
          validity_(block_count_, 0U),
          elapsed_ns_(block_count_, 0U) {
        workers_.reserve(lane_count_ - 1U);
        for (std::size_t lane = 1U; lane < lane_count_; ++lane) {
            workers_.emplace_back([this, lane] { worker_loop(lane); });
        }
    }

    ~EquationBlockValidityEvaluator() {
        {
            const std::lock_guard lock(mutex_);
            stopping_ = true;
            ++generation_;
        }
        start_.notify_all();
        for (std::thread& worker : workers_) {
            if (worker.joinable()) {
                worker.join();
            }
        }
    }

    EquationBlockValidityEvaluator(
        const EquationBlockValidityEvaluator&) = delete;
    EquationBlockValidityEvaluator& operator=(
        const EquationBlockValidityEvaluator&) = delete;

    [[nodiscard]] std::size_t lane_count() const noexcept {
        return lane_count_;
    }

    [[nodiscard]] bool evaluate(
        const core::ModelState& previous,
        const core::ModelState& candidate,
        const double step_s,
        const bool collect_timings) noexcept {
        if (lane_count_ == 1U) {
            evaluate_lane(
                0U, previous, candidate, step_s, collect_timings);
            return all_valid();
        }

        {
            const std::lock_guard lock(mutex_);
            previous_ = &previous;
            candidate_ = &candidate;
            step_s_ = step_s;
            collect_timings_ = collect_timings;
            pending_workers_ = workers_.size();
            ++generation_;
        }
        start_.notify_all();
        evaluate_lane(
            0U, previous, candidate, step_s, collect_timings);
        {
            std::unique_lock lock(mutex_);
            done_.wait(lock, [this] { return pending_workers_ == 0U; });
        }
        return all_valid();
    }

    [[nodiscard]] std::span<const std::uint64_t> elapsed_ns() const noexcept {
        return elapsed_ns_;
    }

private:
    void evaluate_lane(
        const std::size_t lane,
        const core::ModelState& previous,
        const core::ModelState& candidate,
        const double step_s,
        const bool collect_timings) noexcept {
        for (std::size_t block = lane; block < block_count_;
             block += lane_count_) {
            const auto started = collect_timings
                ? std::chrono::steady_clock::now()
                : std::chrono::steady_clock::time_point{};
            validity_[block] = static_cast<std::uint8_t>(
                blocks_[block]->state_is_valid_for_step(
                    previous, candidate, step_s));
            elapsed_ns_[block] = collect_timings
                ? static_cast<std::uint64_t>(
                      std::chrono::duration_cast<std::chrono::nanoseconds>(
                          std::chrono::steady_clock::now() - started)
                          .count())
                : 0U;
        }
    }

    [[nodiscard]] bool all_valid() const noexcept {
        return std::ranges::all_of(
            validity_, [](const std::uint8_t valid) { return valid != 0U; });
    }

    void worker_loop(const std::size_t lane) noexcept {
        if (lane > 0U &&
            lane - 1U < worker_affinity_masks_.size()) {
            static_cast<void>(runtime::try_set_current_thread_ideal_processor(
                worker_affinity_masks_[lane - 1U]));
        }
        std::uint64_t observed_generation = 0U;
        while (true) {
            const core::ModelState* previous = nullptr;
            const core::ModelState* candidate = nullptr;
            double step_s = 0.0;
            bool collect_timings = false;
            {
                std::unique_lock lock(mutex_);
                start_.wait(lock, [this, observed_generation] {
                    return stopping_ || generation_ != observed_generation;
                });
                if (stopping_) {
                    return;
                }
                observed_generation = generation_;
                previous = previous_;
                candidate = candidate_;
                step_s = step_s_;
                collect_timings = collect_timings_;
            }
            evaluate_lane(
                lane, *previous, *candidate, step_s, collect_timings);
            {
                const std::lock_guard lock(mutex_);
                --pending_workers_;
                if (pending_workers_ == 0U) {
                    done_.notify_one();
                }
            }
        }
    }

    const std::vector<std::unique_ptr<CompiledEquationBlock>>& blocks_;
    std::size_t block_count_{};
    std::size_t lane_count_{};
    std::vector<std::uint8_t> validity_;
    std::vector<std::uint64_t> elapsed_ns_;
    std::mutex mutex_;
    std::condition_variable start_;
    std::condition_variable done_;
    const core::ModelState* previous_{};
    const core::ModelState* candidate_{};
    double step_s_{};
    bool collect_timings_{};
    std::size_t pending_workers_{};
    std::uint64_t generation_{};
    bool stopping_{};
    std::vector<std::uint64_t> worker_affinity_masks_;
    std::vector<std::thread> workers_;
};

std::size_t FiveEquationNetworkStepper::property_evaluation_lane_count()
    const noexcept {
    return property_batch_ != nullptr ? property_batch_->lane_count() : 0U;
}

std::size_t FiveEquationNetworkStepper::device_validation_lane_count()
    const noexcept {
    return equation_block_validity_ != nullptr
        ? equation_block_validity_->lane_count()
        : 0U;
}

std::size_t FiveEquationNetworkStepper::device_assembly_lane_count()
    const noexcept {
    return equation_assembly_ != nullptr
        ? equation_assembly_->device_assembly_lane_count()
        : 0U;
}

FiveEquationNetworkStepper::FiveEquationNetworkStepper(
    BasicNetworkModel model,
    SolverParallelExecutionConfig parallel_execution)
    : parallel_execution_(std::move(parallel_execution)),
      model_(std::move(model)),
      layout_(
          model_.nodes.size(), model_.flows.size(), model_.heat_walls.size(),
          equation_block_value_count(model_.equation_blocks)),
      connections_(extract_connections(model_)),
      system_(make_system_pattern(model_, layout_, connections_)),
      equation_assembly_(
          std::make_unique<NetworkEquationAssembly>(
              *this,
              parallel_execution_.maximum_lanes,
              parallel_execution_.worker_affinity_masks)),
      linear_solver_(system_.pattern()),
      active_flow_local_loss_coefficients_(
          equation_assembly_->workspace().active_flow_local_loss_coefficients),
      latest_flow_evaluations_(
          equation_assembly_->workspace().latest_flow_evaluations),
      vapor_properties_(equation_assembly_->workspace().vapor_properties),
      liquid_properties_(equation_assembly_->workspace().liquid_properties),
      saturation_properties_(
          equation_assembly_->workspace().saturation_properties),
      previous_inventories_(
          equation_assembly_->workspace().previous_inventories) {
    if (layout_.size() == 0U) {
        throw std::invalid_argument(
            "the assembled model requires at least one degree of freedom");
    }
    if (!model_.equation_block_characteristic_mass_flow_device_values.empty()) {
        if (model_.equation_block_characteristic_mass_flow_device_values.size() !=
            model_.equation_blocks.size()) {
            throw std::invalid_argument(
                "equation-block characteristic flow mappings must align with blocks");
        }
        for (const auto coordinate :
             model_.equation_block_characteristic_mass_flow_device_values) {
            if (coordinate.has_value() &&
                *coordinate >= layout_.device_value_count()) {
                throw std::invalid_argument(
                    "equation-block characteristic flow mapping is outside the state");
            }
        }
    }
    if (model_.node_phase_property_backends.empty()) {
        const auto default_backend =
            std::make_shared<thermo::Seuif97PhaseBackend>();
        node_phase_property_backends_.assign(
            model_.nodes.size(), default_backend);
    } else {
        if (model_.node_phase_property_backends.size() != model_.nodes.size() ||
            std::ranges::any_of(
                model_.node_phase_property_backends,
                [](const auto& backend) { return backend == nullptr; })) {
            throw std::invalid_argument(
                "node phase-property backends must be non-null and aligned with nodes");
        }
        node_phase_property_backends_ =
            model_.node_phase_property_backends;
    }
    inventory_stencils_.reserve(model_.nodes.size());
    pressure_work_stencils_.reserve(model_.nodes.size());
    for (std::size_t node = 0; node < model_.nodes.size(); ++node) {
        if (!std::isfinite(model_.nodes[node].volume_m3) ||
            model_.nodes[node].volume_m3 <= 0.0) {
            throw std::invalid_argument("network node volume must be finite and positive");
        }
        inventory_stencils_.emplace_back(node, system_.pattern());
        pressure_work_stencils_.emplace_back(node, system_.pattern());
        interfacial_heat_stencils_.emplace_back(node, system_.pattern());
        phase_change_stencils_.emplace_back(node, system_.pattern());
    }
    flow_stencils_.reserve(model_.flows.size());
    for (std::size_t flow = 0; flow < model_.flows.size(); ++flow) {
        flow_stencils_.emplace_back(flow, model_.flows[flow].connection, system_.pattern());
    }
    heat_wall_stencils_.reserve(model_.heat_walls.size());
    for (std::size_t wall = 0; wall < model_.heat_walls.size(); ++wall) {
        const BasicHeatWallModel& wall_model = model_.heat_walls[wall];
        if (wall_model.node_index >= model_.nodes.size() ||
            !std::isfinite(wall_model.parameters.heat_capacity_j_k) ||
            wall_model.parameters.heat_capacity_j_k <= 0.0 ||
            !std::isfinite(wall_model.parameters.vapor_conductance_w_k) ||
            wall_model.parameters.vapor_conductance_w_k < 0.0 ||
            !std::isfinite(wall_model.parameters.liquid_conductance_w_k) ||
            wall_model.parameters.liquid_conductance_w_k < 0.0 ||
            wall_model.parameters.vapor_conductance_w_k +
                    wall_model.parameters.liquid_conductance_w_k <=
                0.0) {
            throw std::invalid_argument("basic heat-wall model is outside its domain");
        }
        heat_wall_stencils_.emplace_back(
            wall, wall_model.node_index, system_.pattern());
    }
    committed_flow_observations_.resize(model_.flows.size());
    equation_block_locations_ =
        make_equation_block_locations(model_.equation_blocks, layout_);
    equation_blocks_.reserve(model_.equation_blocks.size());
    equation_block_input_offsets_.reserve(model_.equation_blocks.size() + 1U);
    equation_block_input_offsets_.push_back(0U);
    for (std::size_t block = 0; block < model_.equation_blocks.size(); ++block) {
        equation_blocks_.push_back(model_.equation_blocks[block]->compile(
            equation_block_locations_[block], system_.pattern()));
        if (equation_blocks_.back()->latest_thermal_observation() != nullptr) {
            committed_thermal_observations_.push_back({.block_index = block});
            pending_thermal_observations_.push_back({.block_index = block});
        }
        const std::size_t input_count =
            model_.equation_blocks[block]->descriptor().inputs.size();
        if (input_count > std::numeric_limits<std::size_t>::max() -
                equation_block_input_offsets_.back()) {
            throw std::overflow_error("equation-block input count overflow");
        }
        equation_block_input_offsets_.push_back(
            equation_block_input_offsets_.back() + input_count);
    }
    equation_block_validity_ =
        std::make_unique<EquationBlockValidityEvaluator>(
            equation_blocks_,
            model_.equation_block_parallel_evaluation_safe,
            parallel_execution_);
    equation_block_inputs_.resize(equation_block_input_offsets_.back());
    for (std::size_t block = 0U; block < model_.equation_blocks.size(); ++block) {
        const auto& inputs = model_.equation_blocks[block]->descriptor().inputs;
        const std::size_t begin = equation_block_input_offsets_[block];
        for (std::size_t input = 0U; input < inputs.size(); ++input) {
            equation_block_inputs_[begin + input] = inputs[input].default_value;
        }
    }
    // Boundary activation changes which equations occupy existing sparse rows.
    // Allocate the control storage at construction so a fixed boundary structure
    // can be declared before prepare() performs the one-time numeric factorization.
    node_boundary_targets_.resize(model_.nodes.size());
    node_boundary_active_.resize(model_.nodes.size(), false);
    flow_boundary_targets_.resize(model_.flows.size(), 0.0);
    flow_boundary_active_.resize(model_.flows.size(), false);
}

FiveEquationNetworkStepper::~FiveEquationNetworkStepper() = default;

void FiveEquationNetworkStepper::configure_static_condensation_trial() {
    if (prepared_) {
        throw std::logic_error(
            "static-condensation trial must be configured before prepare");
    }
    if (static_condensation_solver_ != nullptr) {
        return;
    }
    for (std::size_t block = 0U; block < equation_blocks_.size(); ++block) {
        const EquationBlockDescriptor& descriptor =
            equation_blocks_[block]->descriptor();
        if (!descriptor.internal_solve_partition.has_value() ||
            !descriptor.internal_solve_partition->
                static_condensation_trial_enabled) {
            continue;
        }
        const EquationBlockLocation location =
            equation_blocks_[block]->location();
        std::vector<std::size_t> internal_rows;
        std::vector<std::size_t> internal_columns;
        internal_rows.reserve(
            descriptor.internal_solve_partition->equation_indices.size());
        internal_columns.reserve(
            descriptor.internal_solve_partition->variable_indices.size());
        for (const std::size_t equation :
             descriptor.internal_solve_partition->equation_indices) {
            internal_rows.push_back(
                location.global_equation_begin + equation);
        }
        for (const std::size_t variable :
             descriptor.internal_solve_partition->variable_indices) {
            internal_columns.push_back(
                location.global_variable_begin + variable);
        }
        static_condensation_solver_ =
            std::make_unique<StaticCondensationSolver>(
                system_.pattern(), internal_rows, internal_columns);
        return;
    }
    throw std::invalid_argument(
        "model has no equipment block enabled for the static-condensation trial");
}

std::optional<StaticCondensationTrialStructure>
FiveEquationNetworkStepper::static_condensation_trial_structure()
    const noexcept {
    if (static_condensation_solver_ == nullptr) {
        return std::nullopt;
    }
    return StaticCondensationTrialStructure{
        .full_dimension = layout_.size(),
        .full_nonzero_count = system_.pattern().nonzero_count(),
        .internal_dimension =
            static_condensation_solver_->internal_size(),
        .reduced_dimension =
            static_condensation_solver_->reduced_size(),
        .reduced_nonzero_count =
            static_condensation_solver_->reduced_nonzero_count(),
    };
}

void FiveEquationNetworkStepper::validate_state_shape(const core::ModelState& state) const {
    if (state.nodes.size() != model_.nodes.size() ||
        state.flows.size() != model_.flows.size() ||
        state.walls.size() != model_.heat_walls.size() ||
        state.device_values.size() != layout_.device_value_count()) {
        throw std::invalid_argument("model state shape does not match compiled network");
    }
}

void FiveEquationNetworkStepper::commit_flow_observations(
    const core::ModelState& state) noexcept {
    for (std::size_t flow = 0U; flow < model_.flows.size(); ++flow) {
        const FlowConnection& connection = model_.flows[flow].connection;
        committed_flow_observations_[flow] =
            make_committed_homogeneous_flow_observation(
                latest_flow_evaluations_[flow],
                state.flows[flow].mass_flow_kg_s,
                state.nodes[connection.from_node].pressure_pa,
                state.nodes[connection.to_node].pressure_pa);
    }
    for (const auto& block : equation_blocks_) {
        block->commit_flow_observation();
        block->commit_engineering_measurements();
    }
}

void FiveEquationNetworkStepper::prepare(
    const core::ModelState& initial,
    const double nominal_step_s) {
    validate_state_shape(initial);
    if (!std::isfinite(nominal_step_s) || nominal_step_s <= 0.0) {
        throw std::invalid_argument("nominal step must be finite and positive");
    }
    if (prepared_) {
        throw std::logic_error("five-equation stepper is already prepared");
    }

    equation_assembly_->prepare(model_.nodes.size(), model_.flows.size());
    reference_vapor_properties_.resize(model_.nodes.size());
    reference_liquid_properties_.resize(model_.nodes.size());
    committed_vapor_properties_.resize(model_.nodes.size());
    committed_liquid_properties_.resize(model_.nodes.size());
    committed_saturation_properties_.resize(model_.nodes.size());
    property_batch_ =
        std::make_unique<PhasePropertyBatchEvaluator>(
            node_phase_property_backends_, model_.nodes.size(),
            parallel_execution_);
    row_scales_.resize(layout_.size(), 1.0);
    column_scales_.resize(layout_.size(), 1.0);
    correction_.resize(layout_.size(), 0.0);
    maximum_internal_block_size_ = 0U;
    for (const std::unique_ptr<CompiledEquationBlock>& block :
         equation_blocks_) {
        if (block->descriptor().internal_solve_partition.has_value()) {
            maximum_internal_block_size_ = std::max(
                maximum_internal_block_size_,
                block->descriptor().internal_solve_partition->
                    variable_indices.size());
        }
    }
    internal_block_matrix_.resize(
        maximum_internal_block_size_ * maximum_internal_block_size_, 0.0);
    internal_block_right_hand_side_.resize(
        maximum_internal_block_size_, 0.0);
    internal_block_baseline_values_.resize(
        maximum_internal_block_size_, 0.0);
    vapor_incident_mass_flow_kg_s_.resize(model_.nodes.size(), 0.0);
    liquid_incident_mass_flow_kg_s_.resize(model_.nodes.size(), 0.0);
    vapor_outgoing_mass_flow_kg_s_.resize(model_.nodes.size(), 0.0);
    liquid_outgoing_mass_flow_kg_s_.resize(model_.nodes.size(), 0.0);
    node_sources_.resize(model_.nodes.size());
    wall_heat_sources_w_.resize(model_.heat_walls.size(), 0.0);
    node_phase_transfer_rates_.resize(model_.nodes.size(), 0.0);
    node_boundary_targets_.resize(model_.nodes.size());
    node_boundary_active_.resize(model_.nodes.size(), false);
    flow_boundary_targets_.resize(model_.flows.size(), 0.0);
    flow_boundary_active_.resize(model_.flows.size(), false);
    vapor_appearance_requests_.resize(model_.nodes.size(), false);
    liquid_appearance_requests_.resize(model_.nodes.size(), false);
    vapor_transport_appearance_.resize(model_.nodes.size(), false);
    liquid_transport_appearance_.resize(model_.nodes.size(), false);
    phase_conservation_slots_.resize(model_.nodes.size());
    for (std::size_t node = 0; node < model_.nodes.size(); ++node) {
        for (std::size_t local = 0; local < 4; ++local) {
            const auto source = node * DofLayout::node_width + local;
            const auto destination = source ^ 1U;
            for (std::size_t column = 0; column < layout_.size(); ++column) {
                const auto slot = system_.pattern().find_slot(source, column);
                if (slot.has_value()) {
                    phase_conservation_slots_[node][local].push_back({
                        *slot, system_.jacobian_slot(destination, column)});
                }
            }
        }
    }
    vapor_depleted_confirmations_.resize(model_.nodes.size(), false);
    liquid_depleted_confirmations_.resize(model_.nodes.size(), false);
    committed_phase_modes_.resize(model_.nodes.size(), PhaseMode::two_phase);
    attempt_phase_modes_.resize(model_.nodes.size(), PhaseMode::two_phase);
    committed_transition_targets_.resize(model_.nodes.size(), PhaseMode::two_phase);
    attempt_transition_targets_.resize(model_.nodes.size(), PhaseMode::two_phase);
    committed_transition_counts_.resize(model_.nodes.size(), 0U);
    attempt_transition_counts_.resize(model_.nodes.size(), 0U);
    substep_previous_ = initial;
    candidate_ = initial;
    trial_ = initial;

    for (std::size_t block = 0; block < equation_blocks_.size(); ++block) {
        const std::size_t begin = equation_block_input_offsets_[block];
        const std::size_t end = equation_block_input_offsets_[block + 1U];
        equation_blocks_[block]->initialize_inputs(
            initial,
            std::span<double>(equation_block_inputs_).subspan(begin, end - begin));
    }

    for (std::size_t node = 0; node < model_.nodes.size(); ++node) {
        column_scales_[layout_.node_dof(node, NodeVariable::pressure)] = 1.0e6;
        column_scales_[layout_.node_dof(node, NodeVariable::void_fraction)] = 1.0;
        column_scales_[layout_.node_dof(node, NodeVariable::vapor_enthalpy)] = 1.0e6;
        column_scales_[layout_.node_dof(node, NodeVariable::liquid_enthalpy)] = 1.0e6;
    }
    for (std::size_t flow = 0; flow < model_.flows.size(); ++flow) {
        column_scales_[layout_.flow_dof(flow)] = 10.0;
    }
    for (std::size_t wall = 0; wall < model_.heat_walls.size(); ++wall) {
        if (!std::isfinite(initial.walls[wall].temperature_k) ||
            initial.walls[wall].temperature_k < 250.0 ||
            initial.walls[wall].temperature_k > 2000.0) {
            throw std::invalid_argument("initial wall temperature is outside its domain");
        }
        column_scales_[layout_.wall_dof(wall)] = 100.0;
    }
    if (!state_is_valid(initial)) {
        for (const std::unique_ptr<CompiledEquationBlock>& block :
             equation_blocks_) {
            if (!block->state_is_valid(initial)) {
                const std::string detail = block_validation_detail(*block, initial);
                throw std::invalid_argument(
                    "initial state is outside the domain of equation block " +
                    block->descriptor().type_id +
                    (detail.empty() ? "" : ": " + detail));
            }
        }
        throw std::invalid_argument("initial model state is outside its domain");
    }

    for (std::size_t node = 0; node < model_.nodes.size(); ++node) {
        const core::NodeState& state = initial.nodes[node];
        const NodePhaseConstraint constraint =
            model_.nodes[node].phase_constraint;
        if (constraint == NodePhaseConstraint::liquid_only) {
            if (state.void_fraction > 1.0e-10) {
                throw std::invalid_argument(
                    "fixed-liquid node initial state contains vapor");
            }
            committed_phase_modes_[node] = PhaseMode::liquid_only;
        } else if (constraint == NodePhaseConstraint::vapor_only) {
            if (1.0 - state.void_fraction > 1.0e-10) {
                throw std::invalid_argument(
                    "fixed-vapor node initial state contains liquid");
            }
            committed_phase_modes_[node] = PhaseMode::vapor_only;
        } else if (state.void_fraction <= 1.0e-10) {
            committed_phase_modes_[node] = PhaseMode::liquid_only;
        } else if (1.0 - state.void_fraction <= 1.0e-10) {
            committed_phase_modes_[node] = PhaseMode::vapor_only;
        }
        reference_vapor_properties_[node] = phase_properties(node).evaluate({
            thermo::Phase::vapor, state.pressure_pa, state.vapor_enthalpy_j_kg});
        reference_liquid_properties_[node] = phase_properties(node).evaluate({
            thermo::Phase::liquid, state.pressure_pa, state.liquid_enthalpy_j_kg});
    }
    attempt_phase_modes_ = committed_phase_modes_;
    committed_transition_targets_ = committed_phase_modes_;
    attempt_transition_targets_ = committed_phase_modes_;
    prepare_previous(initial, nominal_step_s);
    assemble(initial, initial, nominal_step_s);
    std::ranges::copy(vapor_properties_, committed_vapor_properties_.begin());
    std::ranges::copy(liquid_properties_, committed_liquid_properties_.begin());
    std::ranges::copy(
        saturation_properties_, committed_saturation_properties_.begin());
    commit_flow_observations(initial);
    std::ranges::copy(vapor_properties_, reference_vapor_properties_.begin());
    std::ranges::copy(liquid_properties_, reference_liquid_properties_.begin());
    scale_linear_system();
    linear_solver_.initialize_numeric(system_.jacobian_values());
    if (static_condensation_solver_ != nullptr) {
        static_condensation_solver_->initialize_numeric(
            system_.jacobian_values());
        static_condensation_available_ = true;
    }
    prepared_ = true;
    initial_observation_step_s_ = nominal_step_s;
}

void FiveEquationNetworkStepper::refresh_initial_observations() {
    if (!prepared_ || !initial_observation_window_)
        throw std::logic_error("initial observations may only be refreshed before stepping");
    prepare_previous(candidate_, initial_observation_step_s_);
    assemble(candidate_, candidate_, initial_observation_step_s_);
    commit_flow_observations(candidate_);
}

NetworkStepperRuntimeState FiveEquationNetworkStepper::runtime_state() const {
    if (!prepared_) {
        throw std::logic_error(
            "five-equation stepper must be prepared before exporting runtime state");
    }
    return NetworkStepperRuntimeState{
        .phase_modes = committed_phase_modes_,
        .transition_targets = committed_transition_targets_,
        .transition_counts = committed_transition_counts_,
        .phase_mode_switch_count = phase_mode_switch_count_,
    };
}

CommittedNodePropertyView
FiveEquationNetworkStepper::committed_node_properties() const {
    if (!prepared_) {
        throw std::logic_error(
            "five-equation stepper must be prepared before reading committed "
            "node properties");
    }
    return {
        .vapor = committed_vapor_properties_,
        .liquid = committed_liquid_properties_,
        .saturation = committed_saturation_properties_,
    };
}

std::span<const CommittedFlowObservation>
FiveEquationNetworkStepper::committed_flow_observations() const {
    if (!prepared_) {
        throw std::logic_error(
            "five-equation stepper must be prepared before reading committed "
            "flow observations");
    }
    return committed_flow_observations_;
}

const CommittedFlowObservation*
FiveEquationNetworkStepper::committed_equation_block_flow_observation(
    const std::size_t block) const {
    if (!prepared_) {
        throw std::logic_error(
            "five-equation stepper must be prepared before reading committed "
            "flow observations");
    }
    return equation_blocks_.at(block)->committed_flow_observation();
}

std::span<const double>
FiveEquationNetworkStepper::committed_equation_block_engineering_measurements(
    const std::size_t block) const {
    if (!prepared_) {
        throw std::logic_error("stepper must be prepared before reading engineering measurements");
    }
    const auto& compiled = equation_blocks_.at(block);
    const auto values = compiled->committed_engineering_measurements();
    if (values.size() != compiled->descriptor().engineering_measurements.size()) {
        throw std::logic_error("committed engineering measurement shape is invalid");
    }
    return values;
}

void FiveEquationNetworkStepper::restore_runtime_state(
    const NetworkStepperRuntimeState& state) {
    if (!prepared_) {
        throw std::logic_error(
            "five-equation stepper must be prepared before restoring runtime state");
    }
    const std::size_t node_count = model_.nodes.size();
    if (state.phase_modes.size() != node_count ||
        state.transition_targets.size() != node_count ||
        state.transition_counts.size() != node_count) {
        throw std::invalid_argument(
            "network runtime-state shape does not match compiled network");
    }
    const auto valid_mode = [](const PhaseMode mode) {
        return mode == PhaseMode::two_phase || mode == PhaseMode::liquid_only ||
            mode == PhaseMode::vapor_only;
    };
    for (std::size_t node = 0; node < node_count; ++node) {
        if (!valid_mode(state.phase_modes[node]) ||
            !valid_mode(state.transition_targets[node]) ||
            state.transition_counts[node] > 2U) {
            throw std::invalid_argument("network runtime state contains an invalid phase transition");
        }
        const NodePhaseConstraint constraint =
            model_.nodes[node].phase_constraint;
        const PhaseMode required_mode =
            constraint == NodePhaseConstraint::liquid_only
            ? PhaseMode::liquid_only
            : PhaseMode::vapor_only;
        if (constraint != NodePhaseConstraint::automatic &&
            (state.phase_modes[node] != required_mode ||
             state.transition_targets[node] != required_mode ||
             state.transition_counts[node] != 0U)) {
            throw std::invalid_argument(
                "network runtime state violates a fixed node phase constraint");
        }
    }
    committed_phase_modes_ = state.phase_modes;
    attempt_phase_modes_ = state.phase_modes;
    committed_transition_targets_ = state.transition_targets;
    attempt_transition_targets_ = state.transition_targets;
    committed_transition_counts_ = state.transition_counts;
    attempt_transition_counts_ = state.transition_counts;
    phase_mode_switch_count_ = state.phase_mode_switch_count;
    for (auto& observation : committed_thermal_observations_) {
        observation = {.block_index = observation.block_index};
    }
    stopped_ = false;
}

void FiveEquationNetworkStepper::prepare_previous(
    const core::ModelState& previous,
    const double step_s) {
    constexpr double phase_inventory_scaling_threshold = 1.0e-3;
    for (std::size_t node = 0; node < model_.nodes.size(); ++node) {
        const core::NodeState& state = previous.nodes[node];
        const physics::InventoryEvaluation inventory = physics::evaluate_inventory(
            model_.nodes[node].volume_m3,
            state,
            density_state(reference_vapor_properties_[node]),
            density_state(reference_liquid_properties_[node]));
        previous_inventories_[node] = inventory.values;
        row_scales_[layout_.node_row(node, NodeEquation::vapor_mass)] =
            std::max(std::abs(inventory.values[0]) / step_s, 1.0);
        row_scales_[layout_.node_row(node, NodeEquation::liquid_mass)] =
            std::max(std::abs(inventory.values[1]) / step_s, 1.0);
        row_scales_[layout_.node_row(node, NodeEquation::vapor_energy)] =
            std::max(std::abs(inventory.values[2]) / step_s, 1.0e6);
        row_scales_[layout_.node_row(node, NodeEquation::liquid_energy)] =
            std::max(std::abs(inventory.values[3]) / step_s, 1.0e6);
        if (attempt_phase_modes_[node] == PhaseMode::two_phase &&
            state.void_fraction <= phase_inventory_scaling_threshold) {
            row_scales_[layout_.node_row(node, NodeEquation::vapor_mass)] =
                std::max(std::abs(inventory.values[0]) / step_s, 1.0e-9);
            row_scales_[layout_.node_row(node, NodeEquation::vapor_energy)] =
                std::max(std::abs(inventory.values[2]) / step_s, 1.0e-3);
        } else if (attempt_phase_modes_[node] == PhaseMode::two_phase &&
                   1.0 - state.void_fraction <=
                       phase_inventory_scaling_threshold) {
            row_scales_[layout_.node_row(node, NodeEquation::liquid_mass)] =
                std::max(std::abs(inventory.values[1]) / step_s, 1.0e-9);
            row_scales_[layout_.node_row(node, NodeEquation::liquid_energy)] =
                std::max(std::abs(inventory.values[3]) / step_s, 1.0e-3);
        } else if (attempt_phase_modes_[node] == PhaseMode::liquid_only) {
            row_scales_[layout_.node_row(node, NodeEquation::vapor_mass)] = 1.0;
            row_scales_[layout_.node_row(node, NodeEquation::vapor_energy)] = 1.0e6;
            row_scales_[layout_.node_row(node, NodeEquation::liquid_mass)] =
                std::max(std::abs(inventory.values[1]) / step_s, 1.0e-9);
            row_scales_[layout_.node_row(node, NodeEquation::liquid_energy)] =
                std::max(std::abs(inventory.values[3]) / step_s, 1.0e-3);
        } else if (attempt_phase_modes_[node] == PhaseMode::vapor_only) {
            row_scales_[layout_.node_row(node, NodeEquation::liquid_mass)] = 1.0;
            row_scales_[layout_.node_row(node, NodeEquation::liquid_energy)] = 1.0e6;
            row_scales_[layout_.node_row(node, NodeEquation::vapor_mass)] =
                std::max(std::abs(inventory.values[0]) / step_s, 1.0e-9);
            row_scales_[layout_.node_row(node, NodeEquation::vapor_energy)] =
                std::max(std::abs(inventory.values[2]) / step_s, 1.0e-3);
        }
        if (node_boundary_active_[node]) {
            row_scales_[layout_.node_row(node, NodeEquation::vapor_mass)] = 1.0e6;
            row_scales_[layout_.node_row(node, NodeEquation::liquid_mass)] = 1.0;
            row_scales_[layout_.node_row(node, NodeEquation::vapor_energy)] = 1.0e6;
            row_scales_[layout_.node_row(node, NodeEquation::liquid_energy)] = 1.0e6;
        }
    }
    for (std::size_t flow = 0; flow < model_.flows.size(); ++flow) {
        const FlowConnection connection = model_.flows[flow].connection;
        const double pressure_scale = std::max({
            std::abs(previous.nodes[connection.from_node].pressure_pa -
                     previous.nodes[connection.to_node].pressure_pa),
            1.0e5});
        row_scales_[layout_.momentum_row(flow)] = pressure_scale;
        if (flow_boundary_active_[flow]) {
            row_scales_[layout_.momentum_row(flow)] = 10.0;
        }
    }
    for (std::size_t wall = 0; wall < model_.heat_walls.size(); ++wall) {
        row_scales_[layout_.wall_energy_row(wall)] = std::max(
            model_.heat_walls[wall].parameters.heat_capacity_j_k * 100.0 / step_s,
            1.0e3);
    }
    for (const std::unique_ptr<CompiledEquationBlock>& block : equation_blocks_) {
        block->update_scales(
            previous, step_s, row_scales_, column_scales_);
    }
}

void FiveEquationNetworkStepper::assemble(
    const core::ModelState& previous,
    const core::ModelState& candidate,
    const double step_s,
    NetworkStepResult* const profiling_result) {
    equation_assembly_->assemble(
        previous, candidate, step_s, profiling_result);
}

void FiveEquationNetworkStepper::evaluate_node_properties(
    const core::ModelState& candidate) {
    property_batch_->evaluate(
        candidate.nodes, vapor_properties_, liquid_properties_);
}

void FiveEquationNetworkStepper::assemble_node_sources(
    const core::ModelState& candidate) {
    for (std::size_t node = 0; node < model_.nodes.size(); ++node) {
        const NodeSourceInput& source = node_sources_[node];
        system_.add_residual(
            layout_.node_row(node, NodeEquation::vapor_mass),
            -source.vapor_mass_kg_s);
        system_.add_residual(
            layout_.node_row(node, NodeEquation::liquid_mass),
            -source.liquid_mass_kg_s);
        system_.add_residual(
            layout_.node_row(node, NodeEquation::vapor_energy),
            -source.vapor_energy_w);
        system_.add_residual(
            layout_.node_row(node, NodeEquation::liquid_energy),
            -source.liquid_energy_w);

        const double transfer = node_phase_transfer_rates_[node];
        if (transfer != 0.0) {
            const thermo::SaturationState saturation =
                phase_properties(node).evaluate_saturation(
                    candidate.nodes[node].pressure_pa);
            const double interface_h = transfer >= 0.0
                ? saturation.vapor_enthalpy_j_kg
                : saturation.liquid_enthalpy_j_kg;
            const double d_interface_h_d_pressure = transfer >= 0.0
                ? saturation.d_vapor_enthalpy_d_pressure
                : saturation.d_liquid_enthalpy_d_pressure;
            system_.add_residual(
                layout_.node_row(node, NodeEquation::vapor_mass), -transfer);
            system_.add_residual(
                layout_.node_row(node, NodeEquation::liquid_mass), transfer);
            system_.add_residual(
                layout_.node_row(node, NodeEquation::vapor_energy),
                -transfer * interface_h);
            system_.add_residual(
                layout_.node_row(node, NodeEquation::liquid_energy),
                transfer * interface_h);
            const std::size_t pressure_column =
                layout_.node_dof(node, NodeVariable::pressure);
            system_.add_jacobian(
                system_.jacobian_slot(
                    layout_.node_row(node, NodeEquation::vapor_energy),
                    pressure_column),
                -transfer * d_interface_h_d_pressure);
            system_.add_jacobian(
                system_.jacobian_slot(
                    layout_.node_row(node, NodeEquation::liquid_energy),
                    pressure_column),
                transfer * d_interface_h_d_pressure);
        }
    }
}

void FiveEquationNetworkStepper::apply_active_phase_equations(
    const core::ModelState& candidate, const double step_s) {
    for (std::size_t node = 0; node < model_.nodes.size(); ++node) {
        const PhaseMode mode = attempt_phase_modes_[node];
        vapor_transport_appearance_[node] = false;
        liquid_transport_appearance_[node] = false;
        equation_assembly_->workspace().transport_appearance_seed[node] = 0.0;
        if (mode == PhaseMode::two_phase) {
            continue;
        }
        const std::size_t absent_mass = mode == PhaseMode::liquid_only ? 0U : 1U;
        const auto mass_row = node * DofLayout::node_width + absent_mass;
        // Use the same volume-fraction scale as phase appearance, not a fixed
        // kg/s cutoff. Trace entrainment in a large liquid volume must not
        // create an ill-conditioned microscopic vapor energy equation.
        constexpr double appearance_volume_fraction = 1.0e-6;
        const double absent_density = mode == PhaseMode::liquid_only
            ? vapor_properties_[node].density_kg_m3
            : liquid_properties_[node].density_kg_m3;
        const double appearance_mass_rate = appearance_volume_fraction *
            model_.nodes[node].volume_m3 * absent_density / step_s;
        const bool entering = -system_.residual()[mass_row] > appearance_mass_rate;
        if (entering) {
            equation_assembly_->workspace().transport_appearance_seed[node] =
                std::clamp(-system_.residual()[mass_row] * step_s /
                    (model_.nodes[node].volume_m3 * absent_density),
                    appearance_volume_fraction, 1.0 - appearance_volume_fraction);
        }
        if (mode == PhaseMode::liquid_only) vapor_transport_appearance_[node] = entering;
        else liquid_transport_appearance_[node] = entering;
        // Preserve incoming mass and enthalpy even during phase-appearance
        // confirmation. Never erase an equipment/flow contribution merely
        // because its phase was absent in the previous committed state.
        for (const auto local : {absent_mass, absent_mass + 2U}) {
            const auto source = node * DofLayout::node_width + local;
            system_.add_residual(source ^ 1U, system_.residual()[source]);
            auto values = system_.mutable_jacobian_values();
            for (const auto& slots : phase_conservation_slots_[node][local]) {
                values[slots[1]] += values[slots[0]];
            }
        }
        const core::NodeState& state = candidate.nodes[node];
        saturation_properties_[node] =
            phase_properties(node).evaluate_saturation(state.pressure_pa);
        const std::size_t void_column =
            layout_.node_dof(node, NodeVariable::void_fraction);
        if (mode == PhaseMode::liquid_only) {
            const std::size_t alpha_row =
                layout_.node_row(node, NodeEquation::vapor_mass);
            system_.clear_row(alpha_row);
            system_.add_residual(alpha_row, state.void_fraction);
            system_.add_jacobian(system_.jacobian_slot(alpha_row, void_column), 1.0);

            const std::size_t seed_row =
                layout_.node_row(node, NodeEquation::vapor_energy);
            system_.clear_row(seed_row);
            system_.add_residual(
                seed_row,
                state.vapor_enthalpy_j_kg -
                    saturation_properties_[node].vapor_enthalpy_j_kg);
            system_.add_jacobian(
                system_.jacobian_slot(
                    seed_row, layout_.node_dof(node, NodeVariable::pressure)),
                -saturation_properties_[node].d_vapor_enthalpy_d_pressure);
            system_.add_jacobian(
                system_.jacobian_slot(
                    seed_row, layout_.node_dof(node, NodeVariable::vapor_enthalpy)),
                1.0);
        } else {
            const std::size_t alpha_row =
                layout_.node_row(node, NodeEquation::liquid_mass);
            system_.clear_row(alpha_row);
            system_.add_residual(alpha_row, state.void_fraction - 1.0);
            system_.add_jacobian(system_.jacobian_slot(alpha_row, void_column), 1.0);

            const std::size_t seed_row =
                layout_.node_row(node, NodeEquation::liquid_energy);
            system_.clear_row(seed_row);
            system_.add_residual(
                seed_row,
                state.liquid_enthalpy_j_kg -
                    saturation_properties_[node].liquid_enthalpy_j_kg);
            system_.add_jacobian(
                system_.jacobian_slot(
                    seed_row, layout_.node_dof(node, NodeVariable::pressure)),
                -saturation_properties_[node].d_liquid_enthalpy_d_pressure);
            system_.add_jacobian(
                system_.jacobian_slot(
                    seed_row, layout_.node_dof(node, NodeVariable::liquid_enthalpy)),
                1.0);
        }
    }
}

void FiveEquationNetworkStepper::set_node_source(
    const std::size_t node,
    const NodeSourceInput source) {
    if (node >= node_sources_.size()) {
        throw std::out_of_range("node source index is outside compiled network");
    }
    const std::array<double, 4> values{
        source.vapor_mass_kg_s,
        source.liquid_mass_kg_s,
        source.vapor_energy_w,
        source.liquid_energy_w,
    };
    if (!std::ranges::all_of(values, [](const double value) {
            return std::isfinite(value);
        })) {
        throw std::invalid_argument("node source values must be finite");
    }
    node_sources_[node] = source;
}

void FiveEquationNetworkStepper::set_wall_heat_source(
    const std::size_t wall,
    const double power_w) {
    if (wall >= wall_heat_sources_w_.size()) {
        throw std::out_of_range("heat-wall source index is outside compiled network");
    }
    if (!std::isfinite(power_w)) {
        throw std::invalid_argument("heat-wall source power must be finite");
    }
    wall_heat_sources_w_[wall] = power_w;
}

void FiveEquationNetworkStepper::set_node_state_boundary(
    const std::size_t node,
    const core::NodeState target) {
    if (node >= node_boundary_active_.size()) {
        throw std::out_of_range("node-state boundary index is outside compiled network");
    }
    if (!std::isfinite(target.pressure_pa) ||
        target.pressure_pa < thermo::first_release_minimum_pressure_pa ||
        target.pressure_pa > thermo::first_release_maximum_pressure_pa ||
        !std::isfinite(target.void_fraction) ||
        target.void_fraction < 0.0 || target.void_fraction > 1.0 ||
        !std::isfinite(target.vapor_enthalpy_j_kg) ||
        target.vapor_enthalpy_j_kg <= 0.0 ||
        !std::isfinite(target.liquid_enthalpy_j_kg) ||
        target.liquid_enthalpy_j_kg <= 0.0) {
        throw std::invalid_argument("node-state boundary target is outside its domain");
    }
    const NodePhaseConstraint constraint = model_.nodes[node].phase_constraint;
    if ((constraint == NodePhaseConstraint::liquid_only &&
         target.void_fraction > 1.0e-10) ||
        (constraint == NodePhaseConstraint::vapor_only &&
         1.0 - target.void_fraction > 1.0e-10)) {
        throw std::invalid_argument(
            "node-state boundary target violates its fixed phase constraint");
    }
    node_boundary_targets_[node] = target;
    node_boundary_active_[node] = true;
}

void FiveEquationNetworkStepper::set_flow_mass_boundary(
    const std::size_t flow,
    const double mass_flow_kg_s) {
    if (flow >= flow_boundary_active_.size()) {
        throw std::out_of_range("flow boundary index is outside compiled network");
    }
    const double mass_flux =
        mass_flow_kg_s / model_.flows[flow].geometry.area_m2;
    if (!std::isfinite(mass_flow_kg_s) ||
        std::abs(mass_flux) > physics::maximum_allowed_mass_flux_kg_m2_s) {
        throw std::invalid_argument("prescribed boundary mass flux exceeds its domain");
    }
    flow_boundary_targets_[flow] = mass_flow_kg_s;
    flow_boundary_active_[flow] = true;
}

void FiveEquationNetworkStepper::clear_boundary_conditions() noexcept {
    std::fill(node_boundary_active_.begin(), node_boundary_active_.end(), false);
    std::fill(flow_boundary_active_.begin(), flow_boundary_active_.end(), false);
}

void FiveEquationNetworkStepper::set_flow_local_loss_coefficient(
    const std::size_t flow,
    const double local_loss_coefficient) {
    if (flow >= model_.flows.size()) {
        throw std::out_of_range(
            "local-loss input index is outside compiled network");
    }
    if (!std::isfinite(local_loss_coefficient) ||
        local_loss_coefficient < 0.0) {
        throw std::invalid_argument(
            "local-loss input coefficient must be finite and nonnegative");
    }
    model_.flows[flow].geometry.local_loss_coefficient =
        local_loss_coefficient;
}

void FiveEquationNetworkStepper::set_equation_block_input(
    const std::size_t block,
    const std::size_t input,
    const double value) {
    if (!prepared_) {
        throw std::logic_error(
            "equation-block inputs may be set only after stepper preparation");
    }
    if (block >= equation_blocks_.size()) {
        throw std::out_of_range(
            "equation-block input block is outside compiled network");
    }
    const std::size_t begin = equation_block_input_offsets_[block];
    const std::size_t count =
        equation_block_input_offsets_[block + 1U] - begin;
    if (input >= count) {
        throw std::out_of_range(
            "equation-block input index is outside compiled block");
    }
    if (!equation_blocks_[block]->input_is_valid(input, value)) {
        throw std::invalid_argument(
            "equation-block input value is outside its declared domain");
    }
    equation_block_inputs_[begin + input] = value;
}

void FiveEquationNetworkStepper::apply_boundary_equations(
    const core::ModelState& candidate) {
    constexpr std::array<NodeEquation, DofLayout::node_width> equations{
        NodeEquation::vapor_mass,
        NodeEquation::liquid_mass,
        NodeEquation::vapor_energy,
        NodeEquation::liquid_energy,
    };
    constexpr std::array<NodeVariable, DofLayout::node_width> variables{
        NodeVariable::pressure,
        NodeVariable::void_fraction,
        NodeVariable::vapor_enthalpy,
        NodeVariable::liquid_enthalpy,
    };
    for (std::size_t node = 0; node < model_.nodes.size(); ++node) {
        if (!node_boundary_active_[node]) {
            continue;
        }
        const core::NodeState& value = candidate.nodes[node];
        const core::NodeState& target = node_boundary_targets_[node];
        const std::array<double, DofLayout::node_width> residuals{
            value.pressure_pa - target.pressure_pa,
            value.void_fraction - target.void_fraction,
            value.vapor_enthalpy_j_kg - target.vapor_enthalpy_j_kg,
            value.liquid_enthalpy_j_kg - target.liquid_enthalpy_j_kg,
        };
        for (std::size_t component = 0; component < DofLayout::node_width;
             ++component) {
            const std::size_t row = layout_.node_row(node, equations[component]);
            const std::size_t column = layout_.node_dof(node, variables[component]);
            system_.clear_row(row);
            system_.add_residual(row, residuals[component]);
            system_.add_jacobian(system_.jacobian_slot(row, column), 1.0);
        }
    }
    for (std::size_t flow = 0; flow < model_.flows.size(); ++flow) {
        if (!flow_boundary_active_[flow]) {
            continue;
        }
        const std::size_t row = layout_.momentum_row(flow);
        const std::size_t column = layout_.flow_dof(flow);
        system_.clear_row(row);
        system_.add_residual(
            row, candidate.flows[flow].mass_flow_kg_s - flow_boundary_targets_[flow]);
        system_.add_jacobian(system_.jacobian_slot(row, column), 1.0);
    }
}

void FiveEquationNetworkStepper::set_node_phase_transfer(
    const std::size_t node,
    const double mass_rate_kg_s) {
    if (node >= node_phase_transfer_rates_.size()) {
        throw std::out_of_range("node phase-transfer index is outside compiled network");
    }
    if (!std::isfinite(mass_rate_kg_s)) {
        throw std::invalid_argument("node phase-transfer rate must be finite");
    }
    node_phase_transfer_rates_[node] = mass_rate_kg_s;
}

void FiveEquationNetworkStepper::clear_node_sources() noexcept {
    std::ranges::fill(node_sources_, NodeSourceInput{});
    std::ranges::fill(node_phase_transfer_rates_, 0.0);
}

void FiveEquationNetworkStepper::request_vapor_appearance(
    const std::size_t node,
    const bool requested) {
    if (node >= vapor_appearance_requests_.size()) {
        throw std::out_of_range("vapor appearance request is outside compiled network");
    }
    vapor_appearance_requests_[node] = requested;
}

void FiveEquationNetworkStepper::request_liquid_appearance(
    const std::size_t node,
    const bool requested) {
    if (node >= liquid_appearance_requests_.size()) {
        throw std::out_of_range("liquid appearance request is outside compiled network");
    }
    liquid_appearance_requests_[node] = requested;
}

void FiveEquationNetworkStepper::confirm_vapor_depleted(
    const std::size_t node,
    const bool confirmed) {
    if (node >= vapor_depleted_confirmations_.size()) {
        throw std::out_of_range("vapor depletion confirmation is outside compiled network");
    }
    vapor_depleted_confirmations_[node] = confirmed;
}

void FiveEquationNetworkStepper::confirm_liquid_depleted(
    const std::size_t node,
    const bool confirmed) {
    if (node >= liquid_depleted_confirmations_.size()) {
        throw std::out_of_range("liquid depletion confirmation is outside compiled network");
    }
    liquid_depleted_confirmations_[node] = confirmed;
}

void FiveEquationNetworkStepper::clear_phase_appearance_requests() noexcept {
    std::fill(
        vapor_appearance_requests_.begin(),
        vapor_appearance_requests_.end(),
        false);
    std::fill(
        liquid_appearance_requests_.begin(),
        liquid_appearance_requests_.end(),
        false);
    std::fill(
        vapor_depleted_confirmations_.begin(),
        vapor_depleted_confirmations_.end(),
        false);
    std::fill(
        liquid_depleted_confirmations_.begin(),
        liquid_depleted_confirmations_.end(),
        false);
}

void FiveEquationNetworkStepper::update_phase_transition_candidates(
    const core::ModelState& candidate) {
    // Keep a full decade of hysteresis below alpha_on=1e-6. The incipient
    // phase volume remains far below engineering resolution, but is large
    // enough that the first physical evaporation/condensation increment does
    // not exceed its projected inventory by orders of magnitude.
    constexpr double alpha_off = 1.0e-7;
    // Ignore sub-kelvin saturation-line excursions caused by coupled pressure
    // transients; meaningful transported phase sources still request
    // appearance immediately.
    for (std::size_t node = 0; node < model_.nodes.size(); ++node) {
        const NodePhaseConstraint constraint =
            model_.nodes[node].phase_constraint;
        if (constraint != NodePhaseConstraint::automatic) {
            const PhaseMode required_mode =
                constraint == NodePhaseConstraint::liquid_only
                ? PhaseMode::liquid_only
                : PhaseMode::vapor_only;
            attempt_transition_targets_[node] = required_mode;
            attempt_transition_counts_[node] = 0U;
            continue;
        }
        if (node_boundary_active_[node]) {
            attempt_transition_targets_[node] = attempt_phase_modes_[node];
            attempt_transition_counts_[node] = 0U;
            continue;
        }
        const PhaseMode current = attempt_phase_modes_[node];
        PhaseMode target = current;
        bool condition = false;
        const core::NodeState& state = candidate.nodes[node];
        if (current == PhaseMode::two_phase) {
            if (state.void_fraction <= alpha_off ||
                vapor_depleted_confirmations_[node]) {
                target = PhaseMode::liquid_only;
                condition = true;
            } else if (1.0 - state.void_fraction <= alpha_off ||
                       liquid_depleted_confirmations_[node]) {
                target = PhaseMode::vapor_only;
                condition = true;
            }
        } else {
            const thermo::SaturationState saturation =
                phase_properties(node).evaluate_saturation(state.pressure_pa);
            if (current == PhaseMode::liquid_only) {
                target = PhaseMode::two_phase;
                condition =
                    state.liquid_enthalpy_j_kg - saturation.liquid_enthalpy_j_kg >
                        thermal_appearance_enthalpy_gap_j_kg ||
                    node_sources_[node].vapor_mass_kg_s > 0.0 ||
                    vapor_appearance_requests_[node] ||
                    vapor_transport_appearance_[node];
            } else {
                target = PhaseMode::two_phase;
                condition =
                    saturation.vapor_enthalpy_j_kg - state.vapor_enthalpy_j_kg >
                        thermal_appearance_enthalpy_gap_j_kg ||
                    node_sources_[node].liquid_mass_kg_s > 0.0 ||
                    liquid_appearance_requests_[node] ||
                    liquid_transport_appearance_[node];
            }
        }

        if (!condition) {
            attempt_transition_targets_[node] = current;
            attempt_transition_counts_[node] = 0U;
        } else if (attempt_transition_targets_[node] == target) {
            attempt_transition_counts_[node] = static_cast<std::uint8_t>(
                std::min<unsigned int>(attempt_transition_counts_[node] + 1U, 2U));
        } else {
            attempt_transition_targets_[node] = target;
            attempt_transition_counts_[node] = 1U;
        }
    }
}

bool FiveEquationNetworkStepper::project_node_to_phase_mode(
    const std::size_t node,
    core::NodeState& state,
    const PhaseMode target_mode,
    const double appearance_fraction) const {
    const double volume = model_.nodes[node].volume_m3;
    const auto totals = [&](const core::NodeState& value) {
        const thermo::PhaseState vapor = phase_properties(node).evaluate({
            thermo::Phase::vapor,
            value.pressure_pa,
            value.vapor_enthalpy_j_kg,
        });
        const thermo::PhaseState liquid = phase_properties(node).evaluate({
            thermo::Phase::liquid,
            value.pressure_pa,
            value.liquid_enthalpy_j_kg,
        });
        const physics::InventoryEvaluation inventory = physics::evaluate_inventory(
            volume,
            value,
            density_state(vapor),
            density_state(liquid));
        return std::array<double, 2>{
            inventory.values[0] + inventory.values[1],
            inventory.values[2] + inventory.values[3],
        };
    };

    std::array<double, 2> reference{};
    try {
        reference = totals(state);
    } catch (...) {
        return false;
    }
    const PhaseMode source_mode = attempt_phase_modes_[node];
    const bool liquid_is_existing = target_mode == PhaseMode::liquid_only ||
        (target_mode == PhaseMode::two_phase && source_mode == PhaseMode::liquid_only);
    core::NodeState projected = state;
    if (target_mode == PhaseMode::liquid_only) {
        projected.void_fraction = 0.0;
    } else if (target_mode == PhaseMode::vapor_only) {
        projected.void_fraction = 1.0;
    } else {
        projected.void_fraction =
            source_mode == PhaseMode::liquid_only ? appearance_fraction : 1.0 - appearance_fraction;
    }

    const auto apply_seed = [&](core::NodeState& value) {
        const thermo::SaturationState saturation =
            phase_properties(node).evaluate_saturation(value.pressure_pa);
        if (target_mode == PhaseMode::liquid_only ||
            (target_mode == PhaseMode::two_phase && liquid_is_existing)) {
            value.vapor_enthalpy_j_kg = saturation.vapor_enthalpy_j_kg;
        } else {
            value.liquid_enthalpy_j_kg = saturation.liquid_enthalpy_j_kg;
        }
    };

    try {
        apply_seed(projected);
        for (std::size_t iteration = 0; iteration < 12; ++iteration) {
            const std::array<double, 2> value = totals(projected);
            const std::array<double, 2> residual{
                value[0] - reference[0],
                value[1] - reference[1],
            };
            const double mass_scale = std::max(std::abs(reference[0]), 1.0);
            const double energy_scale = std::max(std::abs(reference[1]), 1.0e6);
            const double norm = std::max(
                std::abs(residual[0]) / mass_scale,
                std::abs(residual[1]) / energy_scale);
            if (norm <= 1.0e-11) {
                state = projected;
                return true;
            }

            const double dp = std::max(1.0e-6 * projected.pressure_pa, 10.0);
            const double existing_h = liquid_is_existing
                ? projected.liquid_enthalpy_j_kg
                : projected.vapor_enthalpy_j_kg;
            const double dh = std::max(1.0e-6 * std::abs(existing_h), 1.0);
            core::NodeState p_lower = projected;
            core::NodeState p_upper = projected;
            p_lower.pressure_pa -= dp;
            p_upper.pressure_pa += dp;
            apply_seed(p_lower);
            apply_seed(p_upper);
            core::NodeState h_lower = projected;
            core::NodeState h_upper = projected;
            if (liquid_is_existing) {
                h_lower.liquid_enthalpy_j_kg -= dh;
                h_upper.liquid_enthalpy_j_kg += dh;
            } else {
                h_lower.vapor_enthalpy_j_kg -= dh;
                h_upper.vapor_enthalpy_j_kg += dh;
            }
            const auto p0 = totals(p_lower);
            const auto p1 = totals(p_upper);
            const auto h0 = totals(h_lower);
            const auto h1 = totals(h_upper);
            const double j00 = (p1[0] - p0[0]) / (2.0 * dp);
            const double j10 = (p1[1] - p0[1]) / (2.0 * dp);
            const double j01 = (h1[0] - h0[0]) / (2.0 * dh);
            const double j11 = (h1[1] - h0[1]) / (2.0 * dh);
            const double determinant = j00 * j11 - j01 * j10;
            if (!std::isfinite(determinant) || std::abs(determinant) < 1.0e-20) {
                return false;
            }
            const double pressure_correction =
                (-residual[0] * j11 + j01 * residual[1]) / determinant;
            const double enthalpy_correction =
                (-j00 * residual[1] + residual[0] * j10) / determinant;

            bool accepted = false;
            double damping = 1.0;
            for (std::size_t line_search = 0; line_search < 12; ++line_search) {
                core::NodeState trial = projected;
                trial.pressure_pa += damping * pressure_correction;
                if (liquid_is_existing) {
                    trial.liquid_enthalpy_j_kg += damping * enthalpy_correction;
                } else {
                    trial.vapor_enthalpy_j_kg += damping * enthalpy_correction;
                }
                if (trial.pressure_pa >= thermo::first_release_minimum_pressure_pa &&
                    trial.pressure_pa <= thermo::first_release_maximum_pressure_pa) {
                    try {
                        apply_seed(trial);
                        const auto trial_value = totals(trial);
                        const double trial_norm = std::max(
                            std::abs(trial_value[0] - reference[0]) / mass_scale,
                            std::abs(trial_value[1] - reference[1]) / energy_scale);
                        if (trial_norm < norm) {
                            projected = trial;
                            accepted = true;
                            break;
                        }
                    } catch (...) {
                    }
                }
                damping *= 0.5;
            }
            if (!accepted) {
                return false;
            }
        }
    } catch (...) {
        return false;
    }
    return false;
}

bool FiveEquationNetworkStepper::apply_pending_phase_transitions(
    core::ModelState& state, const double step_s, bool& changed) {
    changed = false;
    auto& guesses = equation_assembly_->workspace().thermal_appearance_guesses;
    guesses.clear();
    for (std::size_t node = 0; node < model_.nodes.size(); ++node) {
        if (attempt_transition_counts_[node] < 2U) {
            continue;
        }
        const PhaseMode target = attempt_transition_targets_[node];
        if (target == attempt_phase_modes_[node]) {
            attempt_transition_counts_[node] = 0U;
            continue;
        }
        const auto donor_mode = attempt_phase_modes_[node];
        const auto original = state.nodes[node];
        if (!project_node_to_phase_mode(node, state.nodes[node], target)) {
            return false;
        }
        const auto& parameters = model_.nodes[node].phase_change_override
            ? *model_.nodes[node].phase_change_override : model_.phase_change;
        if (target == PhaseMode::two_phase && parameters.enabled) {
            // The existing microscopic projection is the BE history. Only
            // predict the end-of-step iterate. At fixed pressure, excess
            // enthalpy / latent heat estimates the equilibrium mass fraction
            // converted, relaxed over this substep. Holding p only in the
            // guess avoids forcing a same-inventory closed-cell flash onto
            // nodes with mass/enthalpy exchange through their ports.
            try {
                const auto sat = phase_properties(node).evaluate_saturation(original.pressure_pa);
                const bool evaporating = donor_mode == PhaseMode::liquid_only;
                const double gap = evaporating
                    ? original.liquid_enthalpy_j_kg - sat.liquid_enthalpy_j_kg
                    : sat.vapor_enthalpy_j_kg - original.vapor_enthalpy_j_kg;
                const double latent = sat.vapor_enthalpy_j_kg - sat.liquid_enthalpy_j_kg;
                const double tau = evaporating ? parameters.evaporation_relaxation_s
                                               : parameters.condensation_relaxation_s;
                if (gap > thermal_appearance_enthalpy_gap_j_kg && latent > 0.0) {
                    const double mass_fraction = (gap / latent) * (step_s / (step_s + tau));
                    const double donor_rho = evaporating ? sat.liquid_density_kg_m3 : sat.vapor_density_kg_m3;
                    const double new_rho = evaporating ? sat.vapor_density_kg_m3 : sat.liquid_density_kg_m3;
                    if (mass_fraction > 0.0 && mass_fraction < 1.0 && donor_rho > 0.0 && new_rho > 0.0) {
                        const double new_specific_volume = mass_fraction / new_rho;
                        const double fraction = new_specific_volume /
                            (new_specific_volume + (1.0 - mass_fraction) / donor_rho);
                        if (fraction > 1.0e-6 && fraction < 1.0) {
                            const double remaining_gap = gap * (tau / (step_s + tau));
                            auto guess = original;
                            guess.void_fraction = evaporating ? fraction : 1.0 - fraction;
                            guess.vapor_enthalpy_j_kg = sat.vapor_enthalpy_j_kg -
                                (evaporating ? 0.0 : remaining_gap);
                            guess.liquid_enthalpy_j_kg = sat.liquid_enthalpy_j_kg +
                                (evaporating ? remaining_gap : 0.0);
                            guesses.emplace_back(node, guess);
                        }
                    }
                }
            } catch (const std::exception&) {
                // Property or flash domain not available; keep the ordinary projection.
            }
        }
        attempt_phase_modes_[node] = target;
        attempt_transition_targets_[node] = target;
        attempt_transition_counts_[node] = 0U;
        changed = true;
    }
    return true;
}

core::ResidualNorms FiveEquationNetworkStepper::residual_norms() const {
    double infinity = 0.0;
    double squared = 0.0;
    for (std::size_t row = 0; row < layout_.size(); ++row) {
        const double value = system_.residual()[row] / row_scales_[row];
        infinity = std::max(infinity, std::abs(value));
        squared += value * value;
    }
    return core::ResidualNorms{
        .scaled_l2 = std::sqrt(squared / static_cast<double>(layout_.size())),
        .scaled_infinity = infinity,
    };
}

void FiveEquationNetworkStepper::scale_linear_system() {
    std::span<double> residual = system_.mutable_residual();
    std::span<double> values = system_.mutable_jacobian_values();
    for (std::size_t row = 0; row < layout_.size(); ++row) {
        residual[row] /= row_scales_[row];
    }
    const auto offsets = system_.pattern().column_offsets();
    const auto rows = system_.pattern().row_indices();
    for (std::size_t column = 0; column < layout_.size(); ++column) {
        for (std::size_t slot = offsets[column]; slot < offsets[column + 1]; ++slot) {
            values[slot] *= column_scales_[column] / row_scales_[rows[slot]];
        }
    }
}

void FiveEquationNetworkStepper::apply_steady_state_storage_regularization(
    const double step_s) {
    if (!std::isfinite(step_s) || step_s <= 0.0) {
        throw std::invalid_argument(
            "steady-state storage regularization step is invalid");
    }
    for (std::size_t block = 0; block < model_.equation_blocks.size(); ++block) {
        const EquationBlockDescriptor& descriptor =
            model_.equation_blocks[block]->descriptor();
        const EquationBlockLocation& location = equation_block_locations_[block];
        for (std::size_t variable = 0; variable < descriptor.variables.size();
             ++variable) {
            const EquationBlockVariableDefinition& definition =
                descriptor.variables[variable];
            if (!definition.steady_state_storage_equation.has_value()) {
                continue;
            }
            const std::size_t local_equation =
                *definition.steady_state_storage_equation;
            if (local_equation >= descriptor.equation_count) {
                throw std::logic_error(
                    "steady-state storage equation is outside its block");
            }
            const std::size_t row =
                location.global_equation_begin + local_equation;
            const std::size_t column =
                location.global_variable_begin + variable;
            // The residual remains the original conservation equation. Only
            // retain a bounded diagonal in the Newton matrix so an arbitrary
            // storage quantity cannot absorb closed-loop inventory while the
            // pseudo-time step grows.
            system_.add_jacobian(
                system_.jacobian_slot(row, column), 1.0 / step_s);
        }
    }
}

bool FiveEquationNetworkStepper::state_is_valid(const core::ModelState& state) const noexcept {
    for (const core::NodeState& node : state.nodes) {
        if (!std::isfinite(node.pressure_pa) ||
            node.pressure_pa < thermo::first_release_minimum_pressure_pa ||
            node.pressure_pa > thermo::first_release_maximum_pressure_pa ||
            !std::isfinite(node.void_fraction) ||
            node.void_fraction < 0.0 || node.void_fraction > 1.0 ||
            !std::isfinite(node.vapor_enthalpy_j_kg) ||
            !std::isfinite(node.liquid_enthalpy_j_kg)) {
            return false;
        }
    }
    for (const core::FlowState& flow : state.flows) {
        if (!std::isfinite(flow.mass_flow_kg_s)) {
            return false;
        }
    }
    for (const core::WallState& wall : state.walls) {
        if (!std::isfinite(wall.temperature_k) || wall.temperature_k < 250.0 ||
            wall.temperature_k > 2000.0) {
            return false;
        }
    }
    for (const std::unique_ptr<CompiledEquationBlock>& block : equation_blocks_) {
        if (!block->state_is_valid(state)) {
            return false;
        }
    }
    return true;
}

bool FiveEquationNetworkStepper::step_candidate_is_valid(
    const core::ModelState& previous,
    const core::ModelState& candidate,
    const double step_s,
    NetworkStepResult* const profiling_result) const noexcept {
    const auto discard_cached_evaluations = [&]() {
        for (const std::unique_ptr<CompiledEquationBlock>& block :
             equation_blocks_) {
            block->discard_step_validation_cache();
        }
    };
    discard_cached_evaluations();
    for (const core::NodeState& node : candidate.nodes) {
        if (!std::isfinite(node.pressure_pa) ||
            node.pressure_pa < thermo::first_release_minimum_pressure_pa ||
            node.pressure_pa > thermo::first_release_maximum_pressure_pa ||
            !std::isfinite(node.void_fraction) ||
            node.void_fraction < 0.0 || node.void_fraction > 1.0 ||
            !std::isfinite(node.vapor_enthalpy_j_kg) ||
            !std::isfinite(node.liquid_enthalpy_j_kg)) {
            return false;
        }
    }
    for (const core::FlowState& flow : candidate.flows) {
        if (!std::isfinite(flow.mass_flow_kg_s)) {
            return false;
        }
    }
    for (const core::WallState& wall : candidate.walls) {
        if (!std::isfinite(wall.temperature_k) ||
            wall.temperature_k < 250.0 || wall.temperature_k > 2000.0) {
            return false;
        }
    }
    const bool collect_block_timings = profiling_result != nullptr;
    const bool valid = equation_block_validity_->evaluate(
        previous, candidate, step_s, collect_block_timings);
    if (profiling_result != nullptr) {
        const auto elapsed_ns = equation_block_validity_->elapsed_ns();
        const std::size_t profiled_blocks = std::min(
            elapsed_ns.size(),
            NetworkStepResult::maximum_profiled_equation_blocks);
        for (std::size_t block = 0U; block < profiled_blocks; ++block) {
            profiling_result->device_block_validity_ns[block] +=
                elapsed_ns[block];
            ++profiling_result->device_block_validity_checks[block];
        }
        if (elapsed_ns.size() > profiled_blocks) {
            profiling_result->device_block_profile_truncated = true;
        }
    }
    if (!valid) {
        discard_cached_evaluations();
        return false;
    }
    return true;
}

std::uint32_t FiveEquationNetworkStepper::project_small_validity_overshoots(
    core::ModelState& candidate,
    const double relative_margin) const noexcept {
    if (!std::isfinite(relative_margin) || relative_margin <= 0.0) {
        return 0U;
    }
    std::uint32_t projection_count = 0U;
    const auto project = [&](double& value, const double minimum,
                             const double maximum) {
        if (!std::isfinite(value)) {
            return;
        }
        const double scale = std::max({
            1.0,
            std::isfinite(minimum) ? std::abs(minimum) : 0.0,
            std::isfinite(maximum) ? std::abs(maximum) : 0.0,
        });
        const double tolerance = relative_margin * scale;
        if (std::isfinite(minimum) && value < minimum &&
            value >= minimum - tolerance) {
            value = minimum;
            ++projection_count;
        } else if (std::isfinite(maximum) && value > maximum &&
                   value <= maximum + tolerance) {
            value = maximum;
            ++projection_count;
        }
    };

    for (core::NodeState& node : candidate.nodes) {
        project(
            node.pressure_pa,
            thermo::first_release_minimum_pressure_pa,
            thermo::first_release_maximum_pressure_pa);
        project(node.void_fraction, 0.0, 1.0);
    }
    for (core::WallState& wall : candidate.walls) {
        project(wall.temperature_k, 250.0, 2000.0);
    }
    for (const std::unique_ptr<CompiledEquationBlock>& block :
         equation_blocks_) {
        const EquationBlockLocation location = block->location();
        const EquationBlockDescriptor& descriptor = block->descriptor();
        for (std::size_t local = 0U; local < descriptor.variables.size();
             ++local) {
            const EquationBlockVariableDefinition& variable =
                descriptor.variables[local];
            project(
                candidate.device_values[
                    location.device_value_begin + local],
                variable.minimum,
                variable.maximum);
        }
    }
    return projection_count;
}

void FiveEquationNetworkStepper::apply_internal_block_predictors(
    const core::ModelState& previous,
    core::ModelState& candidate,
    const NetworkStepSettings& settings,
    const double step_s,
    NetworkStepResult& result) {
    if (!settings.enable_internal_block_predictor ||
        maximum_internal_block_size_ == 0U) {
        return;
    }
    const double target_residual =
        std::max(settings.residual_tolerance, 1.0e-8);
    for (const std::unique_ptr<CompiledEquationBlock>& block :
         equation_blocks_) {
        const EquationBlockDescriptor& descriptor = block->descriptor();
        if (!descriptor.internal_solve_partition.has_value()) {
            continue;
        }
        ++result.internal_block_solve_attempts;
        const EquationBlockInternalSolvePartition& partition =
            *descriptor.internal_solve_partition;
        const EquationBlockLocation location = block->location();
        const std::size_t size = partition.variable_indices.size();
        for (std::size_t local = 0U; local < size; ++local) {
            internal_block_baseline_values_[local] =
                candidate.device_values[
                    location.device_value_begin +
                    partition.variable_indices[local]];
        }
        const auto local_residual_norm = [&]() {
            double norm = 0.0;
            for (const std::size_t local_equation :
                 partition.equation_indices) {
                const std::size_t row =
                    location.global_equation_begin + local_equation;
                norm = std::max(
                    norm,
                    std::abs(system_.residual()[row] / row_scales_[row]));
            }
            return norm;
        };
        const double baseline_norm = local_residual_norm();
        double current_norm = baseline_norm;
        bool local_failure = false;
        for (std::uint32_t iteration = 0U;
             iteration < settings.max_internal_block_iterations &&
             current_norm > target_residual;
             ++iteration) {
            ++result.internal_block_solve_iterations;
            for (std::size_t row_index = 0U; row_index < size; ++row_index) {
                const std::size_t row = location.global_equation_begin +
                    partition.equation_indices[row_index];
                internal_block_right_hand_side_[row_index] =
                    -system_.residual()[row] / row_scales_[row];
                for (std::size_t column_index = 0U;
                     column_index < size; ++column_index) {
                    const std::size_t column =
                        location.global_variable_begin +
                        partition.variable_indices[column_index];
                    const std::optional<std::size_t> slot =
                        system_.pattern().find_slot(row, column);
                    if (!slot.has_value()) {
                        local_failure = true;
                        break;
                    }
                    internal_block_matrix_[row_index * size + column_index] =
                        system_.jacobian_values()[*slot] *
                        column_scales_[column] / row_scales_[row];
                }
                if (local_failure) {
                    break;
                }
            }
            if (local_failure ||
                !solve_dense_system_in_place(
                    std::span<double>(internal_block_matrix_)
                        .first(size * size),
                    std::span<double>(internal_block_right_hand_side_)
                        .first(size),
                    size)) {
                local_failure = true;
                break;
            }
            double damping = 1.0;
            bool accepted = false;
            for (std::uint32_t line_search = 0U;
                 line_search <
                     settings.max_internal_block_line_search_iterations;
                 ++line_search) {
                assign_state_vector(trial_, candidate);
                bool bounded = true;
                for (std::size_t local = 0U; local < size; ++local) {
                    const std::size_t variable =
                        partition.variable_indices[local];
                    const std::size_t global_column =
                        location.global_variable_begin + variable;
                    const double trial_value =
                        candidate.device_values[
                            location.device_value_begin + variable] +
                        damping *
                            internal_block_right_hand_side_[local] *
                            column_scales_[global_column];
                    const EquationBlockVariableDefinition& definition =
                        descriptor.variables[variable];
                    if (!std::isfinite(trial_value) ||
                        trial_value < definition.minimum ||
                        trial_value > definition.maximum) {
                        bounded = false;
                        break;
                    }
                    trial_.device_values[
                        location.device_value_begin + variable] =
                        trial_value;
                }
                if (bounded && block->state_is_valid(trial_)) {
                    try {
                        // The local predictor changed one block without running
                        // the full step-aware validity pass. Cached evaluations
                        // retained by any other block therefore describe the
                        // pre-predictor candidate and must not be consumed by
                        // this assembly.
                        for (const std::unique_ptr<CompiledEquationBlock>&
                                 equation_block : equation_blocks_) {
                            equation_block->discard_step_validation_cache();
                        }
                        assemble(previous, trial_, step_s);
                        const double trial_norm = local_residual_norm();
                        const double sufficient_decrease =
                            (1.0 - 1.0e-4 * damping) * current_norm;
                        if (trial_norm <= sufficient_decrease ||
                            trial_norm <= target_residual) {
                            assign_state_vector(candidate, trial_);
                            current_norm = trial_norm;
                            ++result.internal_block_solve_accepted_updates;
                            accepted = true;
                        }
                    } catch (...) {
                        accepted = false;
                    }
                }
                if (accepted) {
                    break;
                }
                damping *= 0.5;
            }
            if (!accepted) {
                local_failure = true;
                break;
            }
        }
        const bool useful_result =
            !local_failure &&
            (current_norm <= target_residual ||
             current_norm <= 0.1 * baseline_norm);
        if (!useful_result) {
            for (std::size_t local = 0U; local < size; ++local) {
                candidate.device_values[
                    location.device_value_begin +
                    partition.variable_indices[local]] =
                    internal_block_baseline_values_[local];
            }
            ++result.internal_block_solve_fallbacks;
            for (const std::unique_ptr<CompiledEquationBlock>& equation_block :
                 equation_blocks_) {
                equation_block->discard_step_validation_cache();
            }
            assemble(previous, candidate, step_s);
        }
    }
}

bool FiveEquationNetworkStepper::advance_substep(
    const core::ModelState& previous,
    core::ModelState& candidate,
    const NetworkStepSettings& settings,
    const double step_s,
    const std::chrono::steady_clock::time_point nonlinear_soft_deadline,
    const bool allow_guarded_approximation,
    NetworkStepResult& result,
    const std::span<const std::pair<std::size_t, core::NodeState>> appearance_guesses) {
    const std::uint32_t substep_attempt = ++result.nonlinear_substep_attempts;
    result.failure_kind = NetworkFailureKind::none;
    result.last_trial_rejection_kind = NonlinearTrialRejectionKind::none;
    assign_state_vector(candidate, previous);
    prepare_previous(previous, step_s);
    last_failure_detail_.clear();
    const auto describe_row = [this](const std::size_t row) {
        std::ostringstream description;
        const std::size_t node_row_count =
            layout_.node_count() * DofLayout::node_width;
        if (row < node_row_count) {
            static constexpr std::array<std::string_view, 4> equation_names{
                "vapor_mass", "liquid_mass", "vapor_energy", "liquid_energy"};
            description << "node=" << row / DofLayout::node_width
                        << " equation="
                        << equation_names[row % DofLayout::node_width];
            return description.str();
        }
        const std::size_t flow_begin = node_row_count;
        const std::size_t wall_begin = flow_begin + layout_.flow_count();
        const std::size_t device_begin = wall_begin + layout_.wall_count();
        if (row < wall_begin) {
            description << "flow=" << row - flow_begin << " equation=momentum";
            return description.str();
        }
        if (row < device_begin) {
            description << "wall=" << row - wall_begin << " equation=energy";
            return description.str();
        }
        for (const std::unique_ptr<CompiledEquationBlock>& block :
             equation_blocks_) {
            const EquationBlockLocation location = block->location();
            const EquationBlockDescriptor& descriptor = block->descriptor();
            if (row < location.global_equation_begin ||
                row >= location.global_equation_begin +
                    descriptor.equation_count) {
                continue;
            }
            const std::size_t local = row - location.global_equation_begin;
            description << "block=" << location.block_index
                        << " type=" << descriptor.type_id
                        << " local_equation=" << local;
            if (descriptor.equation_ids.size() ==
                    descriptor.equation_count) {
                description << " equation=" << descriptor.equation_ids[local];
            } else if (local < descriptor.variables.size()) {
                description << " variable=" << descriptor.variables[local].id;
            }
            return description.str();
        }
        description << "row_location=unknown";
        return description.str();
    };
    const auto describe_column = [this](const std::size_t column) {
        std::ostringstream description;
        const std::size_t node_column_count =
            layout_.node_count() * DofLayout::node_width;
        if (column < node_column_count) {
            static constexpr std::array<std::string_view, 4> variable_names{
                "pressure_pa",
                "void_fraction",
                "vapor_enthalpy_j_kg",
                "liquid_enthalpy_j_kg",
            };
            description << "node=" << column / DofLayout::node_width
                        << " variable="
                        << variable_names[
                               column % DofLayout::node_width];
            return description.str();
        }
        const std::size_t flow_begin = node_column_count;
        const std::size_t wall_begin =
            flow_begin + layout_.flow_count();
        const std::size_t device_begin =
            wall_begin + layout_.wall_count();
        if (column < wall_begin) {
            description << "flow=" << column - flow_begin
                        << " variable=mass_flow_kg_s";
            return description.str();
        }
        if (column < device_begin) {
            description << "wall=" << column - wall_begin
                        << " variable=temperature_k";
            return description.str();
        }
        for (const std::unique_ptr<CompiledEquationBlock>& block :
             equation_blocks_) {
            const EquationBlockLocation location = block->location();
            const EquationBlockDescriptor& descriptor =
                block->descriptor();
            if (column < location.global_variable_begin ||
                column >= location.global_variable_begin +
                    descriptor.variables.size()) {
                continue;
            }
            const std::size_t local =
                column - location.global_variable_begin;
            description << "block=" << location.block_index
                        << " type=" << descriptor.type_id
                        << " local_variable=" << local
                        << " variable=" << descriptor.variables[local].id;
            return description.str();
        }
        description << "column_location=unknown";
        return description.str();
    };
    double last_normalized_increment =
        std::numeric_limits<double>::infinity();
    double previous_normalized_increment =
        std::numeric_limits<double>::infinity();
    double last_scaled_residual =
        std::numeric_limits<double>::infinity();
    double previous_scaled_residual =
        std::numeric_limits<double>::infinity();
    double last_accepted_damping = 0.0;
    std::size_t last_largest_increment_column = 0U;
    double last_largest_unscaled_increment =
        std::numeric_limits<double>::infinity();
    double residual_before_last_update =
        std::numeric_limits<double>::infinity();
    const auto candidate_is_valid = [&](const core::ModelState& trial_state) {
        if (!settings.enable_linear_solver_profiling) {
            return step_candidate_is_valid(previous, trial_state, step_s);
        }
        const auto started = std::chrono::steady_clock::now();
        const bool valid = step_candidate_is_valid(
            previous, trial_state, step_s, &result);
        result.candidate_validity_ns += static_cast<std::uint64_t>(
            std::chrono::duration_cast<std::chrono::nanoseconds>(
                std::chrono::steady_clock::now() - started).count());
        ++result.candidate_validity_checks;
        return valid;
    };

    try {
        for (std::size_t block = 0U; block < equation_blocks_.size(); ++block) {
            const std::size_t begin = equation_block_input_offsets_[block];
            const std::size_t end = equation_block_input_offsets_[block + 1U];
            equation_blocks_[block]->predict_step_candidate(
                previous,
                candidate,
                step_s,
                std::span<const double>(equation_block_inputs_)
                    .subspan(begin, end - begin));
        }
        if (settings.realtime_nonlinear_policy ==
            RealtimeNonlinearPolicy::guarded_approximate) {
            result.numerical_boundary_projection_count +=
                project_small_validity_overshoots(
                    candidate,
                    settings.valid_domain_relative_margin);
        }
        if (!candidate_is_valid(candidate)) {
            result.failure_kind = NetworkFailureKind::initial_state_invalid;
            last_failure_detail_ =
                "initial predicted state is outside the valid domain";
            return false;
        }
        assemble(
            previous,
            candidate,
            step_s,
            settings.enable_linear_solver_profiling ? &result : nullptr);
        if (!appearance_guesses.empty()) {
            // A connected device can make the local flash a worse starting
            // point. Check the actual coupled system before taking it.
            const auto before = residual_norms().scaled_infinity;
            assign_state_vector(trial_, candidate);
            for (const auto& [node, guess] : appearance_guesses) trial_.nodes[node] = guess;
            bool accepted = false;
            try {
                if (candidate_is_valid(trial_)) {
                    assemble(previous, trial_, step_s,
                        settings.enable_linear_solver_profiling ? &result : nullptr);
                    accepted = residual_norms().scaled_infinity < before;
                }
            } catch (const std::exception&) {
                // Retain the validated initial guess below.
            }
            if (accepted) {
                assign_state_vector(candidate, trial_);
            } else {
                for (const auto& block : equation_blocks_) block->discard_step_validation_cache();
                assemble(previous, candidate, step_s,
                    settings.enable_linear_solver_profiling ? &result : nullptr);
            }
        }
        // Transport of an already existing upstream phase is not nucleation.
        // Activate its balance before Newton instead of forcing that material
        // into the other phase for two committed cycles. Only the trial state
        // and attempt modes change here; failed attempts still roll back.
        bool activated_transport_phase = false;
        for (std::size_t node = 0; node < model_.nodes.size(); ++node) {
            if (node_boundary_active_[node] ||
                model_.nodes[node].phase_constraint != NodePhaseConstraint::automatic ||
                attempt_phase_modes_[node] == PhaseMode::two_phase ||
                !(vapor_transport_appearance_[node] || liquid_transport_appearance_[node])) {
                continue;
            }
            const auto before_projection = candidate.nodes[node];
            auto& seed = equation_assembly_->workspace().transport_appearance_seed[node];
            bool projected = false;
            // A conservative volume projection can still violate a connected
            // device's pressure/quality domain. Safeguard only the initial
            // guess, falling back to the established microscopic seed.
            for (std::uint32_t probe = 0U; probe < settings.max_line_search_iterations; ++probe) {
                if (probe + 1U == settings.max_line_search_iterations) seed = 0.0;
                candidate.nodes[node] = before_projection;
                // Pass this explicitly: a transport predictor must never leak
                // into pending physical phase transitions on the next cycle.
                projected = project_node_to_phase_mode(node, candidate.nodes[node],
                    PhaseMode::two_phase, std::max(1.0e-6, seed));
                if (projected && candidate_is_valid(candidate)) break;
                projected = false;
                if (!(seed > 1.0e-6)) break;
                seed = std::max(1.0e-6, seed * 0.5);
            }
            if (!projected) {
                result.failure_kind = NetworkFailureKind::phase_transition_rejected;
                last_failure_detail_ = "transport phase activation could not preserve inventory";
                return false;
            }
            attempt_phase_modes_[node] = PhaseMode::two_phase;
            attempt_transition_targets_[node] = PhaseMode::two_phase;
            attempt_transition_counts_[node] = 0U;
            activated_transport_phase = true;
        }
        if (activated_transport_phase) {
            assemble(previous, candidate, step_s,
                settings.enable_linear_solver_profiling ? &result : nullptr);
        }
        apply_internal_block_predictors(
            previous, candidate, settings, step_s, result);
    } catch (const std::exception& error) {
        last_failure_detail_ = error.what();
        result.failure_kind = NetworkFailureKind::initial_assembly_failed;
        return false;
    } catch (...) {
        last_failure_detail_ = "unknown exception during initial assembly";
        result.failure_kind = NetworkFailureKind::initial_assembly_failed;
        return false;
    }
    bool has_update = false;
    const auto try_guarded_approximation =
        [&](const GuardedApproximationTrigger trigger) {
            result.guarded_approximation_attempted = true;
            result.guarded_approximation_trigger = trigger;
            const auto reject = [&](const std::string_view reason) {
                result.guarded_approximation_rejected = true;
                result.failure_kind = NetworkFailureKind::guarded_approximation_rejected;
                result.last_trial_rejection_kind = NonlinearTrialRejectionKind::none;
                last_failure_detail_ =
                    "guarded approximate convergence rejected: " +
                    std::string(reason);
                return false;
            };
            if (settings.realtime_nonlinear_policy !=
                RealtimeNonlinearPolicy::guarded_approximate) {
                return reject("policy is strict");
            }
            if (!allow_guarded_approximation) {
                return reject(
                    "the candidate does not cover the complete outer cycle");
            }
            if (!settings.guarded_approximation_budget_available) {
                result.guarded_approximation_limit_reached = true;
                return reject(
                    "consecutive or rolling-window acceptance limit reached");
            }
            if (!has_update) {
                return reject("no accepted Newton update is available");
            }
            if (!std::ranges::equal(
                    attempt_phase_modes_, committed_phase_modes_) ||
                !std::ranges::equal(
                    attempt_transition_targets_,
                    committed_transition_targets_) ||
                !std::ranges::equal(
                    attempt_transition_counts_,
                    committed_transition_counts_)) {
                return reject(
                    "phase-mode transition requires strict convergence");
            }
            if (!candidate_is_valid(candidate)) {
                return reject("candidate state is outside the valid domain");
            }
            core::ResidualNorms candidate_norms{};
            try {
                assemble(
                    previous,
                    candidate,
                    step_s,
                    settings.enable_linear_solver_profiling
                        ? &result
                        : nullptr);
                candidate_norms = residual_norms();
            } catch (const std::exception& error) {
                last_failure_detail_ =
                    "guarded approximate convergence validation failed: " +
                    std::string(error.what());
                result.guarded_approximation_rejected = true;
                result.failure_kind = NetworkFailureKind::guarded_approximation_rejected;
                result.last_trial_rejection_kind = NonlinearTrialRejectionKind::none;
                return false;
            } catch (...) {
                return reject(
                    "unknown exception during final candidate validation");
            }
            const bool finite_metrics =
                std::isfinite(candidate_norms.scaled_infinity) &&
                std::isfinite(last_normalized_increment) &&
                std::isfinite(residual_before_last_update) &&
                residual_before_last_update > 0.0;
            const double residual_ratio = finite_metrics
                ? candidate_norms.scaled_infinity /
                    residual_before_last_update
                : std::numeric_limits<double>::infinity();
            result.report.residual_norms = candidate_norms;
            result.accepted_normalized_increment =
                last_normalized_increment;
            result.residual_ratio_before_approximate_commit =
                residual_ratio;
            if (!finite_metrics) {
                return reject("nonlinear quality metrics are not finite");
            }
            if (candidate_norms.scaled_infinity >
                settings.approximate_residual_tolerance) {
                return reject("scaled residual exceeds the relaxed limit");
            }
            if (last_normalized_increment >
                settings.approximate_increment_tolerance) {
                return reject(
                    "normalized state increment exceeds the relaxed limit");
            }
            if (residual_ratio >
                settings.approximate_maximum_residual_ratio) {
                return reject("residual is not decreasing sufficiently");
            }
            if (last_accepted_damping <
                settings.approximate_minimum_damping) {
                return reject("accepted Newton damping is too small");
            }
            result.approximate_committed = true;
            result.guarded_approximation_rejected = false;
            result.failure_kind = NetworkFailureKind::none;
            result.last_trial_rejection_kind = NonlinearTrialRejectionKind::none;
            last_failure_detail_.clear();
            return true;
        };

    for (std::uint32_t iteration = 0; iteration < settings.max_newton_iterations;
         ++iteration) {
        const core::ResidualNorms current_norms = residual_norms();
        result.report.residual_norms = current_norms;
        NetworkStepResult::NonlinearIterationRecord* iteration_record = nullptr;
        if (result.nonlinear_iteration_history_count <
            result.nonlinear_iteration_history.size()) {
            iteration_record =
                &result.nonlinear_iteration_history[
                    result.nonlinear_iteration_history_count++];
            iteration_record->substep_attempt = substep_attempt;
            iteration_record->iteration = iteration;
            iteration_record->residual_norms = current_norms;
        } else {
            result.nonlinear_iteration_history_truncated = true;
        }
        // Before a Newton correction there is no computed increment to test.
        // A loose scaled residual tolerance is NOT evidence of equilibrium:
        // e.g. a 5 kg/s deficit scaled by a 1000 kg/s design flow would freeze
        // inventory at tolerance .01. Keep the standard strict residual gate
        // (1e-7) for this fast path even when the caller relaxes convergence
        // tolerances. Tighter caller tolerances still take precedence. Below
        // that gate retain the established near-equilibrium noise behavior;
        // otherwise compute and test an increment before accepting a cycle.
        if (!has_update &&
            current_norms.scaled_infinity <= std::min(
                settings.residual_tolerance,
                1.0e-7)) {
            if (iteration_record != nullptr) {
                iteration_record->converged = true;
            }
            last_failure_detail_.clear();
            return true;
        }
        if (settings.realtime_nonlinear_policy ==
                RealtimeNonlinearPolicy::guarded_approximate &&
            std::chrono::steady_clock::now() >= nonlinear_soft_deadline) {
            result.nonlinear_soft_deadline_reached = true;
            return try_guarded_approximation(
                GuardedApproximationTrigger::soft_deadline);
        }
        scale_linear_system();
        std::span<double> right_hand_side = system_.mutable_residual();
        for (double& value : right_hand_side) {
            value = -value;
        }
        if (result.linear_solves >= settings.max_linear_solves) {
            result.failure_kind = NetworkFailureKind::linear_solve_limit_reached;
            last_failure_detail_ =
                "linear solve budget exhausted before Newton convergence";
            return false;
        }
        try {
            bool linear_system_solved = false;
            if (settings.enable_static_condensation &&
                static_condensation_available_ &&
                static_condensation_solver_ != nullptr) {
                ++result.static_condensation_attempts;
                StaticCondensationSolveProfile profile;
                try {
                    static_condensation_solver_->solve(
                        system_.jacobian_values(),
                        right_hand_side,
                        settings.enable_linear_solver_profiling
                            ? &profile
                            : nullptr,
                        &result.klu_pivot_updates);
                    ++result.static_condensation_solves;
                    linear_system_solved = true;
                } catch (...) {
                    ++result.static_condensation_fallbacks;
                    static_condensation_available_ = false;
                }
                result.static_condensation_internal_factorization_ns +=
                    profile.internal_factorization_ns;
                result.static_condensation_schur_assembly_ns +=
                    profile.schur_assembly_ns;
                result.static_condensation_reduced_refactorization_ns +=
                    profile.reduced_refactorization_ns;
                result.static_condensation_reduced_solve_ns +=
                    profile.reduced_solve_ns;
                result.static_condensation_internal_recovery_ns +=
                    profile.internal_recovery_ns;
            }
            if (!linear_system_solved) {
                if (settings.enable_linear_solver_profiling) {
                    const auto refactor_started =
                        std::chrono::steady_clock::now();
                    linear_solver_.refactor(system_.jacobian_values(), &result.klu_pivot_updates);
                    result.full_klu_refactorization_ns +=
                        static_cast<std::uint64_t>(
                            std::chrono::duration_cast<
                                std::chrono::nanoseconds>(
                                std::chrono::steady_clock::now() -
                                refactor_started)
                                .count());
                    const auto solve_started =
                        std::chrono::steady_clock::now();
                    linear_solver_.solve_in_place(right_hand_side);
                    result.full_klu_solve_ns +=
                        static_cast<std::uint64_t>(
                            std::chrono::duration_cast<
                                std::chrono::nanoseconds>(
                                std::chrono::steady_clock::now() -
                                solve_started)
                                .count());
                } else {
                    linear_solver_.refactor(system_.jacobian_values(), &result.klu_pivot_updates);
                    linear_solver_.solve_in_place(right_hand_side);
                }
            }
        } catch (const std::exception& error) {
            std::vector<double> row_maximum(layout_.size(), 0.0);
            std::vector<double> column_maximum(layout_.size(), 0.0);
            const auto offsets = system_.pattern().column_offsets();
            const auto rows = system_.pattern().row_indices();
            const auto values = system_.jacobian_values();
            for (std::size_t column = 0U; column < layout_.size();
                 ++column) {
                for (std::size_t slot = offsets[column];
                     slot < offsets[column + 1U]; ++slot) {
                    const double magnitude = std::abs(values[slot]);
                    row_maximum[rows[slot]] =
                        std::max(row_maximum[rows[slot]], magnitude);
                    column_maximum[column] =
                        std::max(column_maximum[column], magnitude);
                }
            }
            const auto weakest_row = std::ranges::min_element(row_maximum);
            const auto weakest_column =
                std::ranges::min_element(column_maximum);
            const std::size_t row = static_cast<std::size_t>(
                std::distance(row_maximum.begin(), weakest_row));
            const std::size_t column = static_cast<std::size_t>(
                std::distance(column_maximum.begin(), weakest_column));
            std::ostringstream detail;
            detail << error.what()
                   << ", weakest_scaled_row=" << row
                   << " (" << describe_row(row) << ')'
                   << " row_max_abs=" << *weakest_row
                   << ", weakest_scaled_column=" << column
                   << " column_max_abs=" << *weakest_column;
            if (settings.enable_jacobian_audit_on_failure) {
                // Explicit offline diagnostics only: test the exact failed
                // scaled matrix with fresh numerical pivots. This neither
                // replaces the live factorization nor accepts a failed step.
                try {
                    KluLinearSolver diagnostic_solver(system_.pattern());
                    diagnostic_solver.initialize_numeric(values);
                    const std::vector<double> rhs(
                        right_hand_side.begin(), right_hand_side.end());
                    auto solution = rhs;
                    diagnostic_solver.solve_in_place(solution);
                    std::vector<double> product(layout_.size(), 0.0);
                    for (std::size_t c = 0U; c < layout_.size(); ++c) {
                        for (std::size_t slot = offsets[c]; slot < offsets[c + 1U]; ++slot) {
                            product[rows[slot]] += values[slot] * solution[c];
                        }
                    }
                    double residual_norm = 0.0;
                    double rhs_norm = 0.0;
                    bool finite = true;
                    for (std::size_t r = 0U; r < layout_.size(); ++r) {
                        finite = finite && std::isfinite(solution[r]) && std::isfinite(product[r]);
                        residual_norm = std::max(residual_norm, std::abs(product[r] - rhs[r]));
                        rhs_norm = std::max(rhs_norm, std::abs(rhs[r]));
                    }
                    detail << "; offline_fresh_pivot_factorization=PASS"
                           << ", finite_solution=" << (finite ? "true" : "false")
                           << ", relative_linear_residual_inf="
                           << residual_norm / std::max(rhs_norm, 1.0e-30);
                } catch (const std::exception& diagnostic_error) {
                    detail << "; offline_fresh_pivot_factorization=FAIL: "
                           << diagnostic_error.what();
                }
            }
            last_failure_detail_ = detail.str();
            result.failure_kind = NetworkFailureKind::linear_solve_failed;
            return false;
        } catch (...) {
            last_failure_detail_ = "unknown exception during KLU solve";
            result.failure_kind = NetworkFailureKind::linear_solve_failed;
            return false;
        }
        ++result.newton_iterations;
        ++result.linear_solves;

        double normalized_increment = 0.0;
        std::size_t largest_increment_column = 0U;
        for (std::size_t column = 0; column < layout_.size(); ++column) {
            correction_[column] = right_hand_side[column] * column_scales_[column];
            // A successful backend return does not guarantee a finite solution
            // (for example a singular singleton can return infinity). Reject
            // it at the linear boundary, not later as a trial-domain failure.
            // Reuse this existing pass; finite corrections follow the same path.
            if (!std::isfinite(right_hand_side[column]) ||
                !std::isfinite(correction_[column])) {
                std::ostringstream detail;
                detail << std::setprecision(17)
                       << "linear solve produced a non-finite Newton correction: column="
                       << column << " (" << describe_column(column) << ')'
                       << ", scaled_correction=" << right_hand_side[column]
                       << ", column_scale=" << column_scales_[column]
                       << ", correction=" << correction_[column];
                last_failure_detail_ = detail.str();
                result.failure_kind = NetworkFailureKind::linear_solve_failed;
                result.last_trial_rejection_kind = NonlinearTrialRejectionKind::none;
                return false;
            }
            const double magnitude = std::abs(right_hand_side[column]);
            if (magnitude > normalized_increment) {
                normalized_increment = magnitude;
                largest_increment_column = column;
            }
        }
        if (iteration_record != nullptr) {
            iteration_record->linear_update_computed = true;
            iteration_record->normalized_increment = normalized_increment;
        }

        double damping = 1.0;
        bool accepted = false;
        core::ResidualNorms trial_norms{};
        double best_trial_norm = std::numeric_limits<double>::infinity();
        for (std::uint32_t line_search = 0;
             line_search < settings.max_line_search_iterations;
             ++line_search) {
            if (settings.realtime_nonlinear_policy ==
                    RealtimeNonlinearPolicy::guarded_approximate &&
                std::chrono::steady_clock::now() >=
                    nonlinear_soft_deadline) {
                result.nonlinear_soft_deadline_reached = true;
                return try_guarded_approximation(
                    GuardedApproximationTrigger::soft_deadline);
            }
            ++result.line_search_trials;
            // Do not report an earlier rejected trial's context after a later
            // trial failed for a different reason or successfully recovered.
            last_failure_detail_.clear();
            result.last_trial_rejection_kind = NonlinearTrialRejectionKind::none;
            double next_damping = 0.5 * damping;
            NetworkStepResult::NonlinearTrialProfile* trial_profile = nullptr;
            if (settings.enable_linear_solver_profiling) {
                if (result.nonlinear_trial_profile.size() <
                    NetworkStepResult::maximum_nonlinear_trial_profiles) {
                    auto& entry = result.nonlinear_trial_profile.emplace_back();
                    entry.substep_attempt = substep_attempt;
                    entry.iteration = iteration;
                    entry.trial = line_search;
                    entry.damping = damping;
                    entry.current_residual = current_norms.scaled_infinity;
                    entry.full_increment = normalized_increment;
                    entry.largest_increment_variable =
                        describe_column(largest_increment_column);
                    entry.outcome = "invalid_state";
                    trial_profile = &entry;
                } else {
                    result.nonlinear_trial_profile_truncated = true;
                }
            }
            assign_state_vector(trial_, candidate);
            for (std::size_t node = 0; node < model_.nodes.size(); ++node) {
                trial_.nodes[node].pressure_pa += damping * correction_[
                    layout_.node_dof(node, NodeVariable::pressure)];
                if (attempt_phase_modes_[node] == PhaseMode::liquid_only) {
                    trial_.nodes[node].void_fraction = 0.0;
                } else if (attempt_phase_modes_[node] == PhaseMode::vapor_only) {
                    trial_.nodes[node].void_fraction = 1.0;
                } else {
                    trial_.nodes[node].void_fraction += damping * correction_[
                        layout_.node_dof(node, NodeVariable::void_fraction)];
                }
                trial_.nodes[node].vapor_enthalpy_j_kg += damping * correction_[
                    layout_.node_dof(node, NodeVariable::vapor_enthalpy)];
                trial_.nodes[node].liquid_enthalpy_j_kg += damping * correction_[
                    layout_.node_dof(node, NodeVariable::liquid_enthalpy)];
            }
            for (std::size_t flow = 0; flow < model_.flows.size(); ++flow) {
                trial_.flows[flow].mass_flow_kg_s +=
                    damping * correction_[layout_.flow_dof(flow)];
            }
            for (std::size_t wall = 0; wall < model_.heat_walls.size(); ++wall) {
                trial_.walls[wall].temperature_k +=
                    damping * correction_[layout_.wall_dof(wall)];
            }
            for (std::size_t value = 0; value < layout_.device_value_count();
                 ++value) {
                trial_.device_values[value] +=
                    damping * correction_[layout_.device_dof(value)];
            }
            std::uint32_t trial_projection_count = 0U;
            if (settings.realtime_nonlinear_policy ==
                RealtimeNonlinearPolicy::guarded_approximate) {
                trial_projection_count =
                    project_small_validity_overshoots(
                        trial_,
                        settings.valid_domain_relative_margin);
            }
            if (candidate_is_valid(trial_)) {
                try {
                    assemble(
                        previous,
                        trial_,
                        step_s,
                        settings.enable_linear_solver_profiling
                            ? &result
                            : nullptr);
                    trial_norms = residual_norms();
                    best_trial_norm = std::min(
                        best_trial_norm, trial_norms.scaled_infinity);
                    accepted = detail::accept_transient_newton_trial(
                        trial_norms.scaled_infinity, current_norms.scaled_infinity,
                        damping, settings.residual_tolerance,
                        normalized_increment, settings.increment_tolerance);
                    if (!accepted) {
                        result.last_trial_rejection_kind =
                            std::isfinite(trial_norms.scaled_infinity)
                            ? NonlinearTrialRejectionKind::residual_not_reduced
                            : NonlinearTrialRejectionKind::nonfinite_residual;
                        next_damping = detail::next_transient_newton_damping(
                            damping, current_norms.scaled_infinity,
                            trial_norms.scaled_infinity);
                    }
                    if (trial_profile != nullptr) {
                        trial_profile->trial_residual = trial_norms.scaled_infinity;
                        trial_profile->outcome = accepted ? "accepted" : "merit_rejected";
                        std::size_t row = 0U;
                        for (std::size_t i = 1U; i < layout_.size(); ++i) {
                            if (std::abs(system_.residual()[i] / row_scales_[i]) >
                                std::abs(system_.residual()[row] / row_scales_[row])) row = i;
                        }
                        trial_profile->dominant_equation = describe_row(row);
                        trial_profile->dominant_unscaled_residual = system_.residual()[row];
                    }
                } catch (const std::exception& error) {
                    if (trial_profile != nullptr) trial_profile->outcome = "assembly_error";
                    result.last_trial_rejection_kind = NonlinearTrialRejectionKind::assembly_failed;
                    last_failure_detail_ = error.what();
                    accepted = false;
                } catch (...) {
                    if (trial_profile != nullptr) trial_profile->outcome = "assembly_error";
                    result.last_trial_rejection_kind = NonlinearTrialRejectionKind::assembly_failed;
                    last_failure_detail_ = "unknown exception during trial assembly";
                    accepted = false;
                }
            } else {
                result.last_trial_rejection_kind = NonlinearTrialRejectionKind::invalid_state;
                last_failure_detail_ = "trial state is outside the valid domain";
                for (const std::unique_ptr<CompiledEquationBlock>& block :
                     equation_blocks_) {
                    if (!block->state_is_valid_for_step(previous, trial_, step_s)) {
                        const EquationBlockLocation location = block->location();
                        const EquationBlockDescriptor& descriptor =
                            block->descriptor();
                        last_failure_detail_ += ": block=" +
                            std::to_string(location.block_index) +
                            " type=" + descriptor.type_id;
                        const std::string detail = block_validation_detail(*block, trial_);
                        if (!detail.empty()) {
                            last_failure_detail_ += " constraint={" + detail + "}";
                        }
                        bool bounded_variable_failure = false;
                        for (std::size_t local = 0U;
                             local < descriptor.variables.size(); ++local) {
                            const double value = trial_.device_values[
                                location.device_value_begin + local];
                            const EquationBlockVariableDefinition& variable =
                                descriptor.variables[local];
                            if (!std::isfinite(value) ||
                                value < variable.minimum ||
                                value > variable.maximum) {
                                last_failure_detail_ +=
                                    " variable=" + variable.id +
                                    " value=" + std::to_string(value) +
                                    " limits=[" +
                                    std::to_string(variable.minimum) + "," +
                                    std::to_string(variable.maximum) + "]";
                                bounded_variable_failure = true;
                                break;
                            }
                        }
                        if (!bounded_variable_failure) {
                            std::ostringstream values;
                            values << std::setprecision(17)
                                   << " derived-state validation failed values={";
                            for (std::size_t local = 0U;
                                 local < descriptor.variables.size();
                                 ++local) {
                                if (local != 0U) {
                                    values << ',';
                                }
                                values << descriptor.variables[local].id << '='
                                       << trial_.device_values[
                                              location.device_value_begin + local];
                            }
                            values << '}';
                            last_failure_detail_ += values.str();
                        }
                        break;
                    }
                }
            }
            if (trial_profile != nullptr && !accepted) {
                auto length = std::min<std::size_t>(last_failure_detail_.size(), 2048U);
                // Do not cut a UTF-8 code point: strict JSON output must still
                // be able to save a failure containing translated diagnostics.
                while (length > 0U && length < last_failure_detail_.size() &&
                       (static_cast<unsigned char>(last_failure_detail_[length]) & 0xC0U) == 0x80U) {
                    --length;
                }
                trial_profile->rejection_detail = last_failure_detail_.substr(0U, length);
            }
            if (accepted) {
                result.numerical_boundary_projection_count +=
                    trial_projection_count;
                break;
            }
            damping = next_damping;
        }
        if (iteration_record != nullptr) {
            iteration_record->best_trial_residual_infinity = best_trial_norm;
            iteration_record->accepted_update = accepted;
            iteration_record->accepted_damping = accepted ? damping : 0.0;
        }
        if (!accepted) {
            result.failure_kind = NetworkFailureKind::line_search_exhausted;
            if (last_failure_detail_.empty()) {
                std::size_t largest_row = 0U;
                for (std::size_t row = 1U; row < layout_.size(); ++row) {
                    if (std::abs(system_.residual()[row] / row_scales_[row]) >
                        std::abs(system_.residual()[largest_row] /
                                 row_scales_[largest_row])) {
                        largest_row = row;
                    }
                }
                std::ostringstream failure;
                failure << std::setprecision(17)
                        << "line search exhausted: scaled_residual_inf="
                        << current_norms.scaled_infinity
                        << ", best_trial_inf=" << best_trial_norm
                        << ", normalized_increment=" << normalized_increment
                        << ", largest_increment_column="
                        << largest_increment_column << " ("
                        << describe_column(largest_increment_column)
                        << "), largest_unscaled_increment="
                        << damping *
                            correction_[largest_increment_column]
                        << ", largest_row=" << largest_row << " ("
                        << describe_row(largest_row)
                        << "), largest_unscaled_residual="
                        << system_.residual()[largest_row];
                last_failure_detail_ = failure.str();
            }
            return false;
        }
        assign_state_vector(candidate, trial_);
        result.last_trial_rejection_kind = NonlinearTrialRejectionKind::none;
        last_failure_detail_.clear();
        has_update = true;
        previous_normalized_increment = last_normalized_increment;
        last_normalized_increment = damping * normalized_increment;
        result.accepted_normalized_increment =
            last_normalized_increment;
        last_largest_increment_column = largest_increment_column;
        last_largest_unscaled_increment =
            damping * correction_[largest_increment_column];
        previous_scaled_residual = last_scaled_residual;
        residual_before_last_update = current_norms.scaled_infinity;
        last_scaled_residual = trial_norms.scaled_infinity;
        last_accepted_damping = damping;
        result.report.residual_norms = trial_norms;
        if (trial_norms.scaled_infinity <= settings.residual_tolerance &&
            damping * normalized_increment <= settings.increment_tolerance) {
            if (iteration_record != nullptr) {
                iteration_record->converged = true;
            }
            last_failure_detail_.clear();
            return true;
        }
        if (settings.realtime_nonlinear_policy ==
                RealtimeNonlinearPolicy::guarded_approximate &&
            std::chrono::steady_clock::now() >= nonlinear_soft_deadline) {
            result.nonlinear_soft_deadline_reached = true;
            return try_guarded_approximation(
                GuardedApproximationTrigger::soft_deadline);
        }
    }
    if (settings.realtime_nonlinear_policy ==
        RealtimeNonlinearPolicy::guarded_approximate) {
        if (try_guarded_approximation(
                GuardedApproximationTrigger::iteration_limit)) {
            return true;
        }
    }
    const core::ResidualNorms final_norms = residual_norms();
    std::size_t largest_row = 0U;
    for (std::size_t row = 1U; row < layout_.size(); ++row) {
        if (std::abs(system_.residual()[row] / row_scales_[row]) >
            std::abs(system_.residual()[largest_row] /
                     row_scales_[largest_row])) {
            largest_row = row;
        }
    }
    std::ostringstream failure;
    failure << std::setprecision(17)
            << "Newton iteration limit reached: scaled_residual_inf="
            << final_norms.scaled_infinity
            << ", normalized_increment=" << last_normalized_increment
            << ", previous_scaled_residual=" << previous_scaled_residual
            << ", previous_normalized_increment="
            << previous_normalized_increment
            << ", accepted_damping=" << last_accepted_damping
            << ", largest_increment_column="
            << last_largest_increment_column << " ("
            << describe_column(last_largest_increment_column)
            << "), largest_unscaled_increment="
            << last_largest_unscaled_increment
            << ", largest_row=" << largest_row << " ("
            << describe_row(largest_row)
            << "), largest_unscaled_residual="
            << system_.residual()[largest_row];
    last_failure_detail_ = failure.str();
    result.failure_kind = NetworkFailureKind::newton_iteration_limit_reached;
    result.last_trial_rejection_kind = NonlinearTrialRejectionKind::none;
    return false;
}

SteadyEquationEvaluation FiveEquationNetworkStepper::evaluate_steady_equations(
    const core::ModelState& state) {
    if (!prepared_) {
        throw std::logic_error("steady equation evaluation requires a prepared stepper");
    }
    validate_state_shape(state);
    if (!state_is_valid(state)) {
        throw std::invalid_argument("steady equation candidate is outside the model domain");
    }
    property_batch_->evaluate(state.nodes, reference_vapor_properties_, reference_liquid_properties_);
    prepare_previous(state, 1.0);
    assemble(state, state, 1.0);
    return {std::vector<double>(system_.residual().begin(), system_.residual().end()),
            row_scales_, column_scales_};
}

SteadyStateInitializationResult
FiveEquationNetworkStepper::initialize_steady_state(
    core::ModelState& state,
    const SteadyStateInitializationSettings& settings) {
    validate_state_shape(state);
    if (!prepared_) {
        throw std::logic_error(
            "five-equation stepper must be prepared before steady-state initialization");
    }
    if (!std::isfinite(settings.initial_pseudo_step_s) ||
        settings.initial_pseudo_step_s <= 0.0 ||
        !std::isfinite(settings.maximum_pseudo_step_s) ||
        settings.maximum_pseudo_step_s < settings.initial_pseudo_step_s ||
        !std::isfinite(settings.pseudo_step_growth) ||
        settings.pseudo_step_growth <= 1.0 ||
        !std::isfinite(settings.preconditioning_duration_s) ||
        settings.preconditioning_duration_s < 0.0 ||
        settings.max_iterations == 0U ||
        settings.max_linear_solves == 0U ||
        settings.max_line_search_iterations == 0U ||
        !std::isfinite(settings.residual_tolerance) ||
        settings.residual_tolerance <= 0.0) {
        throw std::invalid_argument(
            "steady-state initialization settings are invalid");
    }
    if (!state_is_valid(state)) {
        throw std::invalid_argument(
            "steady-state initial guess is outside the model domain");
    }

    SteadyStateInitializationResult result;
    result.reason = "ITERATION_LIMIT_REACHED";
    const double steady_residual_tolerance = settings.residual_tolerance;
    double pseudo_step_s = settings.initial_pseudo_step_s;
    attempt_phase_modes_ = committed_phase_modes_;
    attempt_transition_targets_ = committed_transition_targets_;
    attempt_transition_counts_ = committed_transition_counts_;
    last_failure_detail_.clear();

    const auto restore_reference_properties = [this, &state]() {
        property_batch_->evaluate(
            state.nodes,
            reference_vapor_properties_,
            reference_liquid_properties_);
    };
    const auto record_residuals = [this, &result]() {
        result.residual_norms = residual_norms();
        result.largest_scaled_residual_row = 0U;
        result.largest_unscaled_residual = 0.0;
        for (std::size_t row = 0; row < layout_.size(); ++row) {
            if (std::abs(system_.residual()[row] / row_scales_[row]) >=
                std::abs(result.largest_unscaled_residual /
                         row_scales_[result.largest_scaled_residual_row])) {
                result.largest_scaled_residual_row = row;
                result.largest_unscaled_residual = system_.residual()[row];
            }
        }
    };

    if (settings.preconditioning_duration_s > 0.0) {
        const double settling_step_s = std::min(
            settings.initial_pseudo_step_s, 0.005);
        const auto settling_steps = static_cast<std::uint32_t>(std::ceil(
            settings.preconditioning_duration_s / settling_step_s));
        NetworkStepSettings settling_settings;
        settling_settings.outer_step_s = settling_step_s;
        settling_settings.deadline_s = 3600.0;
        settling_settings.allowed_substeps = {1U, 1U, 1U};
        settling_settings.allowed_substep_count = 1U;
        settling_settings.max_newton_iterations = 24U;
        settling_settings.max_linear_solves = 96U;
        settling_settings.max_line_search_iterations =
            settings.max_line_search_iterations;
        settling_settings.residual_tolerance =
            std::max(settings.residual_tolerance, 1.0e-9);
        // Preconditioning is only a path into the steady solve.  Requiring an
        // increment two orders tighter than the packaged runtime cases can
        // strand a near-machine-precision Newton iterate in line search even
        // though the following steady solve still performs its own residual
        // acceptance.  Keep this gate strict, but leave one decade of margin
        // above numerical stagnation observed in the larger system models.
        settling_settings.increment_tolerance = 1.0e-9;
        for (std::uint32_t step = 0U; step < settling_steps; ++step) {
            if (result.linear_solves >= settings.max_linear_solves) {
                result.reason = "LINEAR_SOLVE_LIMIT_REACHED";
                result.final_pseudo_step_s = settling_step_s;
                return result;
            }
            settling_settings.max_linear_solves = std::min(
                96U, settings.max_linear_solves - result.linear_solves);
            NetworkStepResult settling_result;
            const bool accepted = advance_substep(
                    state,
                    candidate_,
                    settling_settings,
                    settling_step_s,
                    std::chrono::steady_clock::time_point::max(),
                    false,
                    settling_result);
            result.iterations += settling_result.newton_iterations;
            result.linear_solves += settling_result.linear_solves;
            result.line_search_trials += settling_result.line_search_trials;
            if (!accepted) {
                result.reason = result.linear_solves >= settings.max_linear_solves
                    ? "LINEAR_SOLVE_LIMIT_REACHED" : "PRECONDITIONING_FAILED";
                result.final_pseudo_step_s = settling_step_s;
                return result;
            }
            assign_state_vector(state, candidate_);
            restore_reference_properties();
        }
    }

    for (std::uint32_t iteration = 0; iteration < settings.max_iterations;
         ++iteration) {
        try {
            restore_reference_properties();
            // Keep residual normalization fixed while the pseudo-time Jacobian
            // is relaxed. Otherwise a nearly absent phase would acquire an
            // ever-smaller row scale as pseudo_step_s grows, falsely making a
            // declining physical residual appear to diverge.
            prepare_previous(state, settings.initial_pseudo_step_s);
            // previous == candidate makes every time derivative and flow-inertia
            // residual exactly zero. Their Jacobian terms provide pseudo-time
            // continuation only and disappear from the convergence criterion.
            assemble(state, state, pseudo_step_s);
            apply_steady_state_storage_regularization(
                std::max(settings.initial_pseudo_step_s, 1.0));
        } catch (const std::exception& error) {
            last_failure_detail_ = error.what();
            result.reason = "ASSEMBLY_FAILED";
            break;
        } catch (...) {
            last_failure_detail_ = "unknown exception during steady-state assembly";
            result.reason = "ASSEMBLY_FAILED";
            break;
        }

        record_residuals();
        const core::ResidualNorms current_norms = result.residual_norms;
        result.final_pseudo_step_s = pseudo_step_s;
        if (current_norms.scaled_infinity <= steady_residual_tolerance) {
            const std::vector<double> device_values_before = state.device_values;
            bool transition_valid = true;
            for (std::size_t block_index = 0U;
                 block_index < equation_blocks_.size();
                 ++block_index) {
                const auto& block = equation_blocks_[block_index];
                if (!block->apply_post_convergence_transition(state)) {
                    last_failure_detail_ =
                        "post-convergence transition rejected by block " +
                        std::to_string(block_index) + " type=" +
                        block->descriptor().type_id;
                    transition_valid = false;
                    break;
                }
            }
            if (!transition_valid) {
                result.reason = "DEVICE_TRANSITION_REJECTED";
                break;
            }
            if (state.device_values != device_values_before) {
                pseudo_step_s = settings.initial_pseudo_step_s;
                continue;
            }
            restore_reference_properties();
            std::ranges::copy(
                reference_vapor_properties_, committed_vapor_properties_.begin());
            std::ranges::copy(
                reference_liquid_properties_, committed_liquid_properties_.begin());
            for (std::size_t node = 0U; node < model_.nodes.size(); ++node) {
                committed_saturation_properties_[node] =
                    phase_properties(node).evaluate_saturation(
                        state.nodes[node].pressure_pa);
            }
            commit_flow_observations(state);
            stopped_ = false;
            result.converged = true;
            result.reason = "CONVERGED";
            return result;
        }

        if (result.linear_solves >= settings.max_linear_solves) {
            result.reason = "LINEAR_SOLVE_LIMIT_REACHED";
            break;
        }
        scale_linear_system();
        std::span<double> right_hand_side = system_.mutable_residual();
        for (double& value : right_hand_side) {
            value = -value;
        }
        try {
            linear_solver_.refactor(system_.jacobian_values());
            linear_solver_.solve_in_place(right_hand_side);
        } catch (const std::exception& error) {
            last_failure_detail_ = error.what();
            result.reason = "LINEAR_SOLVE_FAILED";
            break;
        } catch (...) {
            last_failure_detail_ =
                "unknown exception during steady-state KLU solve";
            result.reason = "LINEAR_SOLVE_FAILED";
            break;
        }
        ++result.iterations;
        ++result.linear_solves;

        for (std::size_t column = 0; column < layout_.size(); ++column) {
            correction_[column] = right_hand_side[column] * column_scales_[column];
        }

        double damping = 1.0;
        bool accepted = false;
        core::ResidualNorms trial_norms{};
        for (std::uint32_t line_search = 0;
             line_search < settings.max_line_search_iterations;
             ++line_search) {
            ++result.line_search_trials;
            assign_state_vector(trial_, state);
            for (std::size_t node = 0; node < model_.nodes.size(); ++node) {
                trial_.nodes[node].pressure_pa += damping * correction_[
                    layout_.node_dof(node, NodeVariable::pressure)];
                if (attempt_phase_modes_[node] == PhaseMode::liquid_only) {
                    trial_.nodes[node].void_fraction = 0.0;
                } else if (attempt_phase_modes_[node] == PhaseMode::vapor_only) {
                    trial_.nodes[node].void_fraction = 1.0;
                } else {
                    trial_.nodes[node].void_fraction += damping * correction_[
                        layout_.node_dof(node, NodeVariable::void_fraction)];
                }
                trial_.nodes[node].vapor_enthalpy_j_kg += damping * correction_[
                    layout_.node_dof(node, NodeVariable::vapor_enthalpy)];
                trial_.nodes[node].liquid_enthalpy_j_kg += damping * correction_[
                    layout_.node_dof(node, NodeVariable::liquid_enthalpy)];
            }
            for (std::size_t flow = 0; flow < model_.flows.size(); ++flow) {
                trial_.flows[flow].mass_flow_kg_s +=
                    damping * correction_[layout_.flow_dof(flow)];
            }
            for (std::size_t wall = 0; wall < model_.heat_walls.size(); ++wall) {
                trial_.walls[wall].temperature_k +=
                    damping * correction_[layout_.wall_dof(wall)];
            }
            for (std::size_t value = 0; value < layout_.device_value_count();
                 ++value) {
                trial_.device_values[value] +=
                    damping * correction_[layout_.device_dof(value)];
            }

            if (state_is_valid(trial_)) {
                try {
                    property_batch_->evaluate(
                        trial_.nodes,
                        reference_vapor_properties_,
                        reference_liquid_properties_);
                    prepare_previous(
                        trial_, settings.initial_pseudo_step_s);
                    assemble(trial_, trial_, pseudo_step_s);
                    apply_steady_state_storage_regularization(
                        std::max(settings.initial_pseudo_step_s, 1.0));
                    trial_norms = residual_norms();
                    const double armijo =
                        (1.0 - 1.0e-4 * damping) *
                        current_norms.scaled_infinity;
                    accepted = trial_norms.scaled_infinity <= armijo ||
                        trial_norms.scaled_infinity <=
                            steady_residual_tolerance;
                } catch (const std::exception& error) {
                    last_failure_detail_ = error.what();
                    accepted = false;
                } catch (...) {
                    last_failure_detail_ =
                        "unknown exception during steady-state trial assembly";
                    accepted = false;
                }
            }
            if (accepted) {
                break;
            }
            damping *= 0.5;
        }
        if (!accepted) {
            restore_reference_properties();
            // A pseudo-transient direction need not decrease the steady
            // residual monotonically far from the solution. In that case take
            // a short batch of fully converged nominal-time steps. This is the
            // robust path for equipment with multi-second residence times; it
            // preserves closed-loop mass/energy and enters the local basin
            // before the accelerated steady solve is retried.
            const double settling_step_s = std::min(
                settings.initial_pseudo_step_s, 0.005);
            NetworkStepSettings pseudo_settings;
            pseudo_settings.outer_step_s = settling_step_s;
            pseudo_settings.deadline_s = 3600.0;
            pseudo_settings.allowed_substeps = {1U, 1U, 1U};
            pseudo_settings.allowed_substep_count = 1U;
            pseudo_settings.max_newton_iterations = 24U;
            pseudo_settings.max_linear_solves = 96U;
            pseudo_settings.max_line_search_iterations =
                settings.max_line_search_iterations;
            pseudo_settings.residual_tolerance =
                std::max(settings.residual_tolerance, 1.0e-9);
            pseudo_settings.increment_tolerance = 1.0e-10;
            bool batch_succeeded = true;
            constexpr std::uint32_t pseudo_transient_batch_steps = 200U;
            for (std::uint32_t batch_step = 0U;
                 batch_step < pseudo_transient_batch_steps;
                 ++batch_step) {
                if (result.linear_solves >= settings.max_linear_solves) {
                    batch_succeeded = false;
                    break;
                }
                pseudo_settings.max_linear_solves = std::min(
                    96U, settings.max_linear_solves - result.linear_solves);
                NetworkStepResult pseudo_result;
                const bool accepted_step = advance_substep(
                        state,
                        candidate_,
                        pseudo_settings,
                        settling_step_s,
                        std::chrono::steady_clock::time_point::max(),
                        false,
                        pseudo_result);
                // Failed attempts consume work too; a short-step batch must
                // never silently overrun the caller's offline solve budget.
                result.iterations += pseudo_result.newton_iterations;
                result.linear_solves += pseudo_result.linear_solves;
                result.line_search_trials += pseudo_result.line_search_trials;
                if (!accepted_step) {
                    batch_succeeded = false;
                    break;
                }
                assign_state_vector(state, candidate_);
                // advance_substep reads these as the previous state's density
                // and derivatives. A settling batch must advance the reference
                // together with its state, just like the normal transient path.
                // Reusing the batch-entry properties changes the next step's
                // mass/energy inventories even in a sealed two-volume network.
                std::ranges::copy(vapor_properties_, reference_vapor_properties_.begin());
                std::ranges::copy(liquid_properties_, reference_liquid_properties_.begin());
            }
            if (batch_succeeded) {
                pseudo_step_s = settings.initial_pseudo_step_s;
                last_failure_detail_.clear();
                continue;
            }
            // A settling batch can cross the steady acceptance threshold and
            // then fail on a later transient step. Re-evaluate the last
            // committed batch state as a steady candidate before reporting the
            // transient failure.
            try {
                restore_reference_properties();
                prepare_previous(state, settings.initial_pseudo_step_s);
                assemble(state, state, pseudo_step_s);
                apply_steady_state_storage_regularization(
                    std::max(settings.initial_pseudo_step_s, 1.0));
                record_residuals();
                if (result.residual_norms.scaled_infinity <=
                    steady_residual_tolerance) {
                    last_failure_detail_.clear();
                    continue;
                }
            } catch (const std::exception& error) {
                last_failure_detail_ = error.what();
            } catch (...) {
                last_failure_detail_ =
                    "unknown exception while checking the settled state";
            }
            result.reason = result.linear_solves >= settings.max_linear_solves
                ? "LINEAR_SOLVE_LIMIT_REACHED" : "LINE_SEARCH_EXHAUSTED";
            if (last_failure_detail_.empty()) {
                last_failure_detail_ = "steady-state line search exhausted";
            }
            break;
        }
        assign_state_vector(state, trial_);
        // Keep the dominant equation and its value on the same accepted
        // iterate, including when this is the final permitted iteration.
        record_residuals();
        pseudo_step_s = std::min(
            settings.maximum_pseudo_step_s,
            pseudo_step_s * settings.pseudo_step_growth);
    }

    result.final_pseudo_step_s = pseudo_step_s;
    if (last_failure_detail_.empty()) {
        last_failure_detail_ = result.reason;
    }
    return result;
}

void FiveEquationNetworkStepper::accumulate_phase_transport_diagnostics(
    const core::ModelState& state,
    const double outer_step_s,
    const double substep_s,
    NetworkStepResult& result) {
    std::ranges::fill(vapor_incident_mass_flow_kg_s_, 0.0);
    std::ranges::fill(liquid_incident_mass_flow_kg_s_, 0.0);
    std::ranges::fill(vapor_outgoing_mass_flow_kg_s_, 0.0);
    std::ranges::fill(liquid_outgoing_mass_flow_kg_s_, 0.0);
    for (std::size_t flow = 0; flow < model_.flows.size(); ++flow) {
        const FlowConnection& connection = model_.flows[flow].connection;
        const physics::HomogeneousFlowEvaluation& evaluation =
            latest_flow_evaluations_[flow];
        const double vapor_flow = std::abs(evaluation.vapor_mass_flow_kg_s);
        const double liquid_flow = std::abs(evaluation.liquid_mass_flow_kg_s);
        vapor_incident_mass_flow_kg_s_[connection.from_node] += vapor_flow;
        vapor_incident_mass_flow_kg_s_[connection.to_node] += vapor_flow;
        liquid_incident_mass_flow_kg_s_[connection.from_node] += liquid_flow;
        liquid_incident_mass_flow_kg_s_[connection.to_node] += liquid_flow;
        if (evaluation.vapor_mass_flow_kg_s >= 0.0) {
            vapor_outgoing_mass_flow_kg_s_[connection.from_node] += vapor_flow;
        } else {
            vapor_outgoing_mass_flow_kg_s_[connection.to_node] += vapor_flow;
        }
        if (evaluation.liquid_mass_flow_kg_s >= 0.0) {
            liquid_outgoing_mass_flow_kg_s_[connection.from_node] += liquid_flow;
        } else {
            liquid_outgoing_mass_flow_kg_s_[connection.to_node] += liquid_flow;
        }
    }

    constexpr double minimum_inventory_kg = 1.0e-12;
    const double substep_scale = substep_s / outer_step_s;
    for (std::size_t node = 0; node < model_.nodes.size(); ++node) {
        // Prescribed-state boundary nodes are numerical reservoirs rather than
        // dynamic inventories and therefore do not constrain the network CFL.
        if (node_boundary_active_[node]) {
            continue;
        }
        const double volume_m3 = model_.nodes[node].volume_m3;
        const double alpha = state.nodes[node].void_fraction;
        const double vapor_inventory_kg =
            alpha * vapor_properties_[node].density_kg_m3 * volume_m3;
        const double liquid_inventory_kg =
            (1.0 - alpha) * liquid_properties_[node].density_kg_m3 * volume_m3;
        const double total_incident_mass_flow_kg_s =
            vapor_incident_mass_flow_kg_s_[node] +
            liquid_incident_mass_flow_kg_s_[node];
        const double roundoff_flow_kg_s = 1.0e-10 *
            std::max(total_incident_mass_flow_kg_s, 1.0e-12);
        const double vapor_incident_mass_flow_kg_s =
            vapor_inventory_kg <= minimum_inventory_kg &&
                vapor_incident_mass_flow_kg_s_[node] <= roundoff_flow_kg_s
            ? 0.0
            : vapor_incident_mass_flow_kg_s_[node];
        const double liquid_incident_mass_flow_kg_s =
            liquid_inventory_kg <= minimum_inventory_kg &&
                liquid_incident_mass_flow_kg_s_[node] <= roundoff_flow_kg_s
            ? 0.0
            : liquid_incident_mass_flow_kg_s_[node];
        const double vapor_outgoing_mass_flow_kg_s =
            vapor_incident_mass_flow_kg_s == 0.0
            ? 0.0
            : vapor_outgoing_mass_flow_kg_s_[node];
        const double liquid_outgoing_mass_flow_kg_s =
            liquid_incident_mass_flow_kg_s == 0.0
            ? 0.0
            : liquid_outgoing_mass_flow_kg_s_[node];
        const double vapor_gross_exchange_outer = outer_step_s *
            vapor_incident_mass_flow_kg_s /
            std::max(vapor_inventory_kg, minimum_inventory_kg);
        const double liquid_gross_exchange_outer = outer_step_s *
            liquid_incident_mass_flow_kg_s /
            std::max(liquid_inventory_kg, minimum_inventory_kg);
        const double vapor_material_courant_outer =
            0.5 * vapor_gross_exchange_outer;
        const double liquid_material_courant_outer =
            0.5 * liquid_gross_exchange_outer;

        double closure_phase_transfer_kg_s = 0.0;
        const physics::PhaseChangeParameters& phase_change =
            model_.nodes[node].phase_change_override.has_value()
            ? *model_.nodes[node].phase_change_override
            : model_.phase_change;
        if (phase_change.enabled &&
            attempt_phase_modes_[node] == PhaseMode::two_phase) {
            closure_phase_transfer_kg_s =
                physics::evaluate_interfacial_phase_exchange(physics::PhaseChangeInput{
                    .state = state.nodes[node],
                    .vapor = vapor_properties_[node],
                    .liquid = liquid_properties_[node],
                    .saturation = saturation_properties_[node],
                    .parameters = phase_change,
                    .step_s = substep_s,
                }, model_.interfacial_heat).mass_transfer_kg_m3_s * volume_m3;
        }
        const NodeSourceInput& external = node_sources_[node];
        const double explicit_phase_transfer_kg_s =
            node_phase_transfer_rates_[node];
        const double vapor_source_activity_kg_s =
            std::abs(external.vapor_mass_kg_s) +
            std::abs(explicit_phase_transfer_kg_s) +
            std::abs(closure_phase_transfer_kg_s);
        const double liquid_source_activity_kg_s =
            std::abs(external.liquid_mass_kg_s) +
            std::abs(explicit_phase_transfer_kg_s) +
            std::abs(closure_phase_transfer_kg_s);
        const double vapor_source_depletion_kg_s =
            std::max(-external.vapor_mass_kg_s, 0.0) +
            std::max(-explicit_phase_transfer_kg_s, 0.0) +
            std::max(-closure_phase_transfer_kg_s, 0.0);
        const double liquid_source_depletion_kg_s =
            std::max(-external.liquid_mass_kg_s, 0.0) +
            std::max(explicit_phase_transfer_kg_s, 0.0) +
            std::max(closure_phase_transfer_kg_s, 0.0);
        const double vapor_source_outer = outer_step_s *
            vapor_source_activity_kg_s /
            std::max(vapor_inventory_kg, minimum_inventory_kg);
        const double liquid_source_outer = outer_step_s *
            liquid_source_activity_kg_s /
            std::max(liquid_inventory_kg, minimum_inventory_kg);
        const double vapor_depletion_outer = outer_step_s *
            (vapor_outgoing_mass_flow_kg_s +
             vapor_source_depletion_kg_s) /
            std::max(vapor_inventory_kg, minimum_inventory_kg);
        const double liquid_depletion_outer = outer_step_s *
            (liquid_outgoing_mass_flow_kg_s +
             liquid_source_depletion_kg_s) /
            std::max(liquid_inventory_kg, minimum_inventory_kg);

        const auto update_outer_and_substep = [substep_scale](
            const double outer_value,
            double& outer_maximum,
            double& substep_maximum) {
            outer_maximum = std::max(outer_maximum, outer_value);
            substep_maximum = std::max(
                substep_maximum, substep_scale * outer_value);
        };
        update_outer_and_substep(
            vapor_material_courant_outer,
            result.maximum_outer_vapor_material_courant,
            result.maximum_substep_vapor_material_courant);
        update_outer_and_substep(
            liquid_material_courant_outer,
            result.maximum_outer_liquid_material_courant,
            result.maximum_substep_liquid_material_courant);
        update_outer_and_substep(
            vapor_gross_exchange_outer,
            result.maximum_outer_vapor_inventory_gross_exchange,
            result.maximum_substep_vapor_inventory_gross_exchange);
        update_outer_and_substep(
            liquid_gross_exchange_outer,
            result.maximum_outer_liquid_inventory_gross_exchange,
            result.maximum_substep_liquid_inventory_gross_exchange);
        update_outer_and_substep(
            vapor_source_outer,
            result.maximum_outer_vapor_phase_source_number,
            result.maximum_substep_vapor_phase_source_number);
        update_outer_and_substep(
            liquid_source_outer,
            result.maximum_outer_liquid_phase_source_number,
            result.maximum_substep_liquid_phase_source_number);
        update_outer_and_substep(
            vapor_depletion_outer,
            result.maximum_outer_vapor_phase_depletion_number,
            result.maximum_substep_vapor_phase_depletion_number);
        update_outer_and_substep(
            liquid_depletion_outer,
            result.maximum_outer_liquid_phase_depletion_number,
            result.maximum_substep_liquid_phase_depletion_number);
    }
}

void FiveEquationNetworkStepper::append_jacobian_audit(
    const core::ModelState& previous,
    const core::ModelState& candidate,
    const double step_s) {
    const std::string failure_before_audit = last_failure_detail_;
    try {
        assemble(previous, candidate, step_s);
        const std::size_t dimension = layout_.size();
        const std::vector<double> baseline_residual(
            system_.residual().begin(), system_.residual().end());
        std::vector<double> analytic(dimension * dimension, 0.0);
        const auto offsets = system_.pattern().column_offsets();
        const auto rows = system_.pattern().row_indices();
        const auto values = system_.jacobian_values();
        for (std::size_t column = 0U; column < dimension; ++column) {
            for (std::size_t slot = offsets[column];
                 slot < offsets[column + 1U]; ++slot) {
                analytic[rows[slot] * dimension + column] = values[slot];
            }
        }

        const std::size_t node_end =
            layout_.node_count() * DofLayout::node_width;
        const std::size_t flow_end = node_end + layout_.flow_count();
        const std::size_t wall_end = flow_end + layout_.wall_count();
        const auto coordinate = [&](core::ModelState& state,
                                    const std::size_t column) -> double& {
            if (column < node_end) {
                core::NodeState& node =
                    state.nodes[column / DofLayout::node_width];
                switch (column % DofLayout::node_width) {
                    case 0U:
                        return node.pressure_pa;
                    case 1U:
                        return node.void_fraction;
                    case 2U:
                        return node.vapor_enthalpy_j_kg;
                    default:
                        return node.liquid_enthalpy_j_kg;
                }
            }
            if (column < flow_end) {
                return state.flows[column - node_end].mass_flow_kg_s;
            }
            if (column < wall_end) {
                return state.walls[column - flow_end].temperature_k;
            }
            return state.device_values[column - wall_end];
        };
        const auto residual_at = [&](core::ModelState& state,
                                     std::vector<double>& residual) {
            if (!state_is_valid(state)) {
                return false;
            }
            try {
                assemble(previous, state, step_s);
                residual.assign(
                    system_.residual().begin(), system_.residual().end());
                return true;
            } catch (...) {
                return false;
            }
        };

        struct AuditEntry {
            double relative_error{};
            double absolute_error{};
            double analytic{};
            double finite_difference{};
            std::size_t row{};
            std::size_t column{};
        };
        std::vector<AuditEntry> entries;
        entries.reserve(dimension * dimension);
        std::vector<double> audit_increments(dimension, 0.0);
        std::vector<double> audit_values(dimension, 0.0);
        std::vector<bool> audit_one_sided(dimension, false);
        std::size_t checked_columns = 0U;
        std::size_t one_sided_columns = 0U;
        std::size_t skipped_columns = 0U;
        std::vector<double> lower_residual;
        std::vector<double> upper_residual;
        for (std::size_t column = 0U; column < dimension; ++column) {
            core::ModelState lower = candidate;
            core::ModelState upper = candidate;
            const double value = coordinate(upper, column);
            const double increment = std::max(
                1.0e-7 * std::abs(value),
                1.0e-8 * column_scales_[column]);
            audit_values[column] = value;
            audit_increments[column] = increment;
            coordinate(lower, column) -= increment;
            coordinate(upper, column) += increment;
            const bool lower_valid = residual_at(lower, lower_residual);
            const bool upper_valid = residual_at(upper, upper_residual);
            if (!lower_valid && !upper_valid) {
                ++skipped_columns;
                continue;
            }
            ++checked_columns;
            if (!(lower_valid && upper_valid)) {
                ++one_sided_columns;
                audit_one_sided[column] = true;
            }
            for (std::size_t row = 0U; row < dimension; ++row) {
                const double finite_difference =
                    lower_valid && upper_valid
                    ? (upper_residual[row] - lower_residual[row]) /
                          (2.0 * increment)
                    : (upper_valid
                           ? (upper_residual[row] - baseline_residual[row]) /
                                 increment
                           : (baseline_residual[row] - lower_residual[row]) /
                                 increment);
                const double analytic_value =
                    analytic[row * dimension + column];
                const double absolute_error =
                    std::abs(analytic_value - finite_difference);
                const double derivative_scale = std::max({
                    1.0,
                    std::abs(analytic_value),
                    std::abs(finite_difference),
                });
                const double relative_error =
                    absolute_error / derivative_scale;
                entries.push_back({
                    .relative_error = relative_error,
                    .absolute_error = absolute_error,
                    .analytic = analytic_value,
                    .finite_difference = finite_difference,
                    .row = row,
                    .column = column,
                });
            }
        }
        assemble(previous, candidate, step_s);
        std::ranges::sort(
            entries,
            [](const AuditEntry& left, const AuditEntry& right) {
                return left.relative_error > right.relative_error;
            });

        const auto describe_row = [this](const std::size_t row) {
            std::ostringstream description;
            const std::size_t node_end =
                layout_.node_count() * DofLayout::node_width;
            const std::size_t flow_end =
                node_end + layout_.flow_count();
            const std::size_t wall_end =
                flow_end + layout_.wall_count();
            if (row < node_end) {
                static constexpr std::array<std::string_view, 4> names{
                    "vapor_mass", "liquid_mass",
                    "vapor_energy", "liquid_energy"};
                description << "node=" << row / DofLayout::node_width
                            << " equation="
                            << names[row % DofLayout::node_width];
                return description.str();
            }
            if (row < flow_end) {
                description << "flow=" << row - node_end
                            << " equation=momentum";
                return description.str();
            }
            if (row < wall_end) {
                description << "wall=" << row - flow_end
                            << " equation=energy";
                return description.str();
            }
            for (const auto& block : equation_blocks_) {
                const auto location = block->location();
                const auto& descriptor = block->descriptor();
                if (row >= location.global_equation_begin &&
                    row < location.global_equation_begin +
                              descriptor.equation_count) {
                    const std::size_t local =
                        row - location.global_equation_begin;
                    description << "block=" << location.block_index
                                << " type=" << descriptor.type_id
                                << " local_equation=" << local;
                    if (descriptor.equation_ids.size() ==
                        descriptor.equation_count) {
                        description << " equation="
                                    << descriptor.equation_ids[local];
                    } else if (local < descriptor.variables.size()) {
                        description << " variable="
                                    << descriptor.variables[local].id;
                    }
                    return description.str();
                }
            }
            return std::string{"row_location=unknown"};
        };
        const auto describe_column = [this](const std::size_t column) {
            std::ostringstream description;
            const std::size_t node_end =
                layout_.node_count() * DofLayout::node_width;
            const std::size_t flow_end =
                node_end + layout_.flow_count();
            const std::size_t wall_end =
                flow_end + layout_.wall_count();
            if (column < node_end) {
                static constexpr std::array<std::string_view, 4> names{
                    "pressure_pa", "void_fraction",
                    "vapor_enthalpy_j_kg", "liquid_enthalpy_j_kg"};
                description << "node=" << column / DofLayout::node_width
                            << " variable="
                            << names[column % DofLayout::node_width];
                return description.str();
            }
            if (column < flow_end) {
                description << "flow=" << column - node_end
                            << " variable=mass_flow_kg_s";
                return description.str();
            }
            if (column < wall_end) {
                description << "wall=" << column - flow_end
                            << " variable=temperature_k";
                return description.str();
            }
            for (const auto& block : equation_blocks_) {
                const auto location = block->location();
                const auto& descriptor = block->descriptor();
                if (column >= location.global_variable_begin &&
                    column < location.global_variable_begin +
                                 descriptor.variables.size()) {
                    const std::size_t local =
                        column - location.global_variable_begin;
                    description << "block=" << location.block_index
                                << " type=" << descriptor.type_id
                                << " local_variable=" << local
                                << " variable="
                                << descriptor.variables[local].id;
                    return description.str();
                }
            }
            return std::string{"column_location=unknown"};
        };

        std::ostringstream audit;
        audit << std::setprecision(17)
              << failure_before_audit
              << "; jacobian_audit_on_failure: checked_columns="
              << checked_columns
              << ", one_sided_columns=" << one_sided_columns
              << ", skipped_columns=" << skipped_columns;
        // The five largest discrepancies anywhere in the system may not concern
        // the phase that just appeared. Check its energy row at this same
        // frozen two-phase candidate, not at the last committed single phase.
        // This entire diagnostic is opt-in, post-failure and read-only.
        std::size_t reported_appearances = 0;
        for (std::size_t n = 0; n < layout_.node_count() && reported_appearances < 4; ++n) {
            if (attempt_phase_modes_[n] != PhaseMode::two_phase ||
                committed_phase_modes_[n] == PhaseMode::two_phase) continue;
            ++reported_appearances;
            const bool liquid = committed_phase_modes_[n] == PhaseMode::vapor_only;
            const auto first = n * DofLayout::node_width;
            const auto row = first + (liquid ? 3U : 2U);
            const auto& ref = previous.nodes[n];
            const auto& end = candidate.nodes[n];
            audit << "; phase_appearance_node=" << n << " phase=" << (liquid ? "liquid" : "vapor")
                  << " row=" << row << " dt=" << step_s
                  << " history_alpha=" << ref.void_fraction << " candidate_alpha=" << end.void_fraction
                  << " history_phase_h=" << (liquid ? ref.liquid_enthalpy_j_kg : ref.vapor_enthalpy_j_kg)
                  << " candidate_phase_h=" << (liquid ? end.liquid_enthalpy_j_kg : end.vapor_enthalpy_j_kg);
            double norm = 0.0, jv = 0.0;
            for (std::size_t c = first; c < first + DofLayout::node_width; ++c) {
                norm = std::max(norm, std::abs(correction_[c] / column_scales_[c]));
                jv += analytic[row * dimension + c] * correction_[c];
                const auto entry = std::ranges::find_if(entries, [&](const AuditEntry& e) {
                    return e.row == row && e.column == c;
                });
                if (entry != entries.end()) {
                    audit << " local_col=" << c << ":" << entry->analytic << ":" << entry->finite_difference;
                }
            }
            // Centered differences along the last Newton correction restricted
            // to this node, at two nondimensional sizes to expose cancellation.
            // Other-node and block cross terms are still in the global audit.
            if (!(norm > 0.0) || !std::isfinite(norm)) continue;
            for (const double eps : {1.0e-5, 1.0e-6}) {
                core::ModelState lower = candidate, upper = candidate;
                const double factor = eps / norm;
                for (std::size_t c = first; c < first + DofLayout::node_width; ++c) {
                    coordinate(lower, c) -= factor * correction_[c];
                    coordinate(upper, c) += factor * correction_[c];
                }
                if (residual_at(lower, lower_residual) && residual_at(upper, upper_residual)) {
                    const double fd = (upper_residual[row] - lower_residual[row]) / (2.0 * factor);
                    audit << " local_jv=" << eps << ":" << jv << ":" << fd;
                } else {
                    audit << " local_jv_outside_domain=" << eps;
                }
            }
        }
        if (reported_appearances != 0) assemble(previous, candidate, step_s);
        const std::size_t reported_entries =
            std::min<std::size_t>(5U, entries.size());
        for (std::size_t rank = 0U; rank < reported_entries; ++rank) {
            const AuditEntry& entry = entries[rank];
            audit << "; rank=" << rank + 1U
                  << " relative_error=" << entry.relative_error
                  << " absolute_error=" << entry.absolute_error
                  << " row=" << entry.row << " ("
                  << describe_row(entry.row) << ')'
                  << " column=" << entry.column << " ("
                  << describe_column(entry.column) << ')'
                  << " candidate_value="
                  << audit_values[entry.column]
                  << " increment="
                  << audit_increments[entry.column]
                  << " difference="
                  << (audit_one_sided[entry.column]
                          ? "one_sided"
                          : "centered")
                  << " analytic=" << entry.analytic
                  << " finite_difference="
                  << entry.finite_difference;

            double attributed = 0.0;
            audit << " analytic_contributions={";
            bool first_contribution = true;
            for (std::size_t selected = 0U;
                 selected < equation_blocks_.size(); ++selected) {
                SparseSystem contribution{system_.pattern()};
                const std::size_t begin =
                    equation_block_input_offsets_[selected];
                const std::size_t end =
                    equation_block_input_offsets_[selected + 1U];
                equation_blocks_[selected]->assemble(
                    EquationBlockAssemblyContext{
                        .step_s = step_s,
                        .previous = previous,
                        .candidate = candidate,
                        .inputs =
                            std::span<const double>(equation_block_inputs_)
                                .subspan(begin, end - begin),
                        .flow_evaluations = latest_flow_evaluations_,
                        .node_vapor_properties = vapor_properties_,
                        .node_liquid_properties = liquid_properties_,
                        .node_saturation_properties =
                            saturation_properties_,
                        .characteristic_mass_flow_kg_s =
                            characteristic_mass_flow(
                                model_, selected, previous),
                    },
                    contribution);
                for (std::size_t active = 0U;
                     active < equation_blocks_.size(); ++active) {
                    const std::size_t active_begin =
                        equation_block_input_offsets_[active];
                    const std::size_t active_end =
                        equation_block_input_offsets_[active + 1U];
                    equation_blocks_[active]->apply_active_equations(
                        EquationBlockAssemblyContext{
                            .step_s = step_s,
                            .previous = previous,
                            .candidate = candidate,
                            .inputs =
                                std::span<const double>(
                                    equation_block_inputs_)
                                    .subspan(
                                        active_begin,
                                        active_end - active_begin),
                            .flow_evaluations = latest_flow_evaluations_,
                            .node_vapor_properties = vapor_properties_,
                            .node_liquid_properties = liquid_properties_,
                            .node_saturation_properties =
                                saturation_properties_,
                            .characteristic_mass_flow_kg_s =
                                characteristic_mass_flow(
                                    model_, active, previous),
                        },
                        contribution);
                }
                const double block_value =
                    contribution.jacobian_values()[
                        contribution.jacobian_slot(
                            entry.row, entry.column)];
                if (block_value == 0.0) {
                    continue;
                }
                if (!first_contribution) {
                    audit << ',';
                }
                first_contribution = false;
                audit << "block" << selected << ':' << block_value;
                attributed += block_value;
            }
            if (!first_contribution) {
                audit << ',';
            }
            audit << "network:" << entry.analytic - attributed << '}';
        }
        for (const auto& block : equation_blocks_) {
            if (block->descriptor().type_id !=
                    "two_phase_control_volume_v1" ||
                block->descriptor().variables.size() != 4U) {
                continue;
            }
            const auto location = block->location();
            const std::size_t begin = location.device_value_begin;
            const double pressure = candidate.device_values[begin];
            const auto saturation = phase_properties(0U).evaluate_saturation(
                pressure);
            audit << "; phase_branch_distance block="
                  << location.block_index
                  << " pressure_pa=" << pressure
                  << " void_fraction="
                  << candidate.device_values[begin + 1U]
                  << " vapor_enthalpy_j_kg="
                  << candidate.device_values[begin + 2U]
                  << " liquid_enthalpy_j_kg="
                  << candidate.device_values[begin + 3U]
                  << " vapor_h_minus_saturation_j_kg="
                  << candidate.device_values[begin + 2U] -
                         saturation.vapor_enthalpy_j_kg
                  << " liquid_h_minus_saturation_j_kg="
                  << candidate.device_values[begin + 3U] -
                         saturation.liquid_enthalpy_j_kg;
        }
        last_failure_detail_ = audit.str();
    } catch (const std::exception& error) {
        last_failure_detail_ =
            failure_before_audit +
            "; jacobian_audit_on_failure failed: " + error.what();
    } catch (...) {
        last_failure_detail_ =
            failure_before_audit +
            "; jacobian_audit_on_failure failed: unknown exception";
    }
}

NetworkStepResult FiveEquationNetworkStepper::step(
    core::ModelState& committed,
    const NetworkStepSettings& settings) {
    validate_state_shape(committed);
    initial_observation_window_ = false;
    if (!prepared_) {
        throw std::logic_error("five-equation stepper must be prepared before stepping");
    }
    if (stopped_) {
        NetworkStepResult stopped_result;
        stopped_result.report.status = runtime::StepStatus::stopped;
        stopped_result.report.reason = "ENGINE_STOPPED";
        stopped_result.report.cycle = committed.committed_cycle;
        return stopped_result;
    }
    if (!std::isfinite(settings.outer_step_s) || settings.outer_step_s <= 0.0 ||
        !std::isfinite(settings.deadline_s) || settings.deadline_s <= 0.0 ||
        settings.committed_cycle_increment == 0U ||
        settings.allowed_substep_count == 0 ||
        settings.allowed_substep_count > settings.allowed_substeps.size() ||
        settings.max_newton_iterations == 0 || settings.max_linear_solves == 0 ||
        settings.max_line_search_iterations == 0 ||
        (settings.enable_internal_block_predictor &&
         settings.enable_static_condensation) ||
        (settings.enable_static_condensation &&
         static_condensation_solver_ == nullptr) ||
        (settings.enable_internal_block_predictor &&
         (settings.max_internal_block_iterations == 0U ||
          settings.max_internal_block_line_search_iterations == 0U)) ||
        settings.residual_tolerance <= 0.0 ||
        settings.increment_tolerance <= 0.0 ||
        (settings.realtime_nonlinear_policy ==
             RealtimeNonlinearPolicy::guarded_approximate &&
         (!std::isfinite(settings.nonlinear_soft_deadline_s) ||
          settings.nonlinear_soft_deadline_s <= 0.0 ||
          settings.nonlinear_soft_deadline_s >= settings.deadline_s ||
          !std::isfinite(settings.approximate_residual_tolerance) ||
          settings.approximate_residual_tolerance <
              settings.residual_tolerance ||
          !std::isfinite(settings.approximate_increment_tolerance) ||
          settings.approximate_increment_tolerance <
              settings.increment_tolerance ||
          !std::isfinite(
              settings.approximate_maximum_residual_ratio) ||
          settings.approximate_maximum_residual_ratio <= 0.0 ||
          settings.approximate_maximum_residual_ratio > 1.0 ||
          !std::isfinite(settings.approximate_minimum_damping) ||
          settings.approximate_minimum_damping <= 0.0 ||
          settings.approximate_minimum_damping > 1.0 ||
          !std::isfinite(settings.valid_domain_relative_margin) ||
          settings.valid_domain_relative_margin < 0.0))) {
        throw std::invalid_argument("network step settings are invalid");
    }

    NetworkStepResult result;
    const auto started = std::chrono::steady_clock::now();
    const auto deadline = std::chrono::duration<double>(settings.deadline_s);
    const auto nonlinear_soft_deadline =
        started + std::chrono::duration_cast<
            std::chrono::steady_clock::duration>(
            std::chrono::duration<double>(
                settings.nonlinear_soft_deadline_s));
    for (std::size_t attempt = 0; attempt < settings.allowed_substep_count; ++attempt) {
        const std::uint32_t substeps = settings.allowed_substeps[attempt];
        if (substeps == 0) {
            throw std::invalid_argument("allowed substep count must be positive");
        }
        assign_state_vector(substep_previous_, committed);
        result.failure_kind = NetworkFailureKind::none;
        result.last_trial_rejection_kind = NonlinearTrialRejectionKind::none;
        for (auto& observation : pending_thermal_observations_) {
            observation = {.block_index = observation.block_index};
        }
        attempt_phase_modes_ = committed_phase_modes_;
        attempt_transition_targets_ = committed_transition_targets_;
        attempt_transition_counts_ = committed_transition_counts_;
        for (std::size_t node = 0; node < model_.nodes.size(); ++node) {
            if (!node_boundary_active_[node]) {
                continue;
            }
            const PhaseMode boundary_mode = prescribed_boundary_phase_mode(
                node_boundary_targets_[node].void_fraction);
            attempt_phase_modes_[node] = boundary_mode;
            attempt_transition_targets_[node] = boundary_mode;
            attempt_transition_counts_[node] = 0U;
        }
        std::ranges::copy(
            committed_vapor_properties_, reference_vapor_properties_.begin());
        std::ranges::copy(
            committed_liquid_properties_, reference_liquid_properties_.begin());
        bool success = true;
        for (std::uint32_t substep = 0; substep < substeps; ++substep) {
            // A phase projection preserves total M/U but changes p/h and thus
            // every connected device's algebraic state. Apply it only to this
            // interval's private initial state, then solve the complete coupled
            // system normally. Failure still rolls back to the outer commit;
            // no extra Newton budget or endpoint-only torque repair is needed.
            bool phase_changed = false;
            success = apply_pending_phase_transitions(
                substep_previous_, settings.outer_step_s / static_cast<double>(substeps), phase_changed);
            if (!success) {
                result.failure_kind = NetworkFailureKind::phase_transition_rejected;
                last_failure_detail_ =
                    "pending node phase transition could not preserve inventory";
                break;
            }
            if (phase_changed) {
                property_batch_->evaluate(
                    substep_previous_.nodes,
                    reference_vapor_properties_,
                    reference_liquid_properties_);
            }
            success = advance_substep(
                substep_previous_,
                candidate_,
                settings,
                settings.outer_step_s / static_cast<double>(substeps),
                nonlinear_soft_deadline,
                substep + 1U == substeps,
                result,
                equation_assembly_->workspace().thermal_appearance_guesses);
            if (std::chrono::steady_clock::now() - started > deadline &&
                !settings.allow_converged_deadline_overrun) {
                stopped_ = true;
                result.report.status = runtime::StepStatus::deadline_miss;
                result.report.reason = success
                    ? "DEADLINE_EXCEEDED"
                    : "DEADLINE_EXCEEDED_AFTER_NONCONVERGENCE";
                result.report.cycle = committed.committed_cycle;
                result.report.elapsed = std::chrono::duration_cast<std::chrono::nanoseconds>(
                    std::chrono::steady_clock::now() - started);
                return result;
            }
            if (!success && result.nonlinear_soft_deadline_reached) {
                stopped_ = true;
                result.report.status = runtime::StepStatus::deadline_miss;
                result.report.reason =
                    result.guarded_approximation_limit_reached
                    ? "GUARDED_APPROXIMATION_LIMIT_REACHED"
                    : "GUARDED_APPROXIMATION_REJECTED";
                result.report.cycle = committed.committed_cycle;
                result.report.elapsed =
                    std::chrono::duration_cast<std::chrono::nanoseconds>(
                        std::chrono::steady_clock::now() - started);
                return result;
            }
            if (!success) {
                break;
            }
            accumulate_phase_transport_diagnostics(
                candidate_, settings.outer_step_s,
                settings.outer_step_s / static_cast<double>(substeps), result);
            for (auto& accumulated : pending_thermal_observations_) {
                const auto& sample = *equation_blocks_[accumulated.block_index]
                    ->latest_thermal_observation();
                const double heat = accumulated.heat_to_fluid_w;
                const double storage = accumulated.structure_storage_rate_w;
                const double residual = accumulated.balance_residual_w;
                const double connection_heat = accumulated.connection_heat_flow_w;
                accumulated = sample;
                const double weight = 1.0 / static_cast<double>(substeps);
                accumulated.heat_to_fluid_w = heat + sample.heat_to_fluid_w * weight;
                accumulated.structure_storage_rate_w = storage + sample.structure_storage_rate_w * weight;
                accumulated.balance_residual_w = residual + sample.balance_residual_w * weight;
                accumulated.connection_heat_flow_w = connection_heat + sample.connection_heat_flow_w * weight;
                accumulated.interval_s = settings.outer_step_s;
            }
            assign_state_vector(substep_previous_, candidate_);
            if (!result.approximate_committed) {
                update_phase_transition_candidates(substep_previous_);
            }
            std::ranges::copy(vapor_properties_, reference_vapor_properties_.begin());
            std::ranges::copy(liquid_properties_, reference_liquid_properties_.begin());
        }
        if (success && !result.approximate_committed) {
            if (success) {
                for (std::size_t block_index = 0U;
                     block_index < equation_blocks_.size();
                     ++block_index) {
                    const auto& block = equation_blocks_[block_index];
                    if (!block->apply_post_convergence_transition(
                            substep_previous_)) {
                        result.failure_kind = NetworkFailureKind::phase_transition_rejected;
                        last_failure_detail_ =
                            "post-convergence transition rejected by block " +
                            std::to_string(block_index) + " type=" +
                            block->descriptor().type_id;
                        success = false;
                        break;
                    }
                }
            }
            if (success) {
                property_batch_->evaluate(
                    substep_previous_.nodes,
                    reference_vapor_properties_,
                    reference_liquid_properties_);
                for (std::size_t node = 0U; node < model_.nodes.size(); ++node) {
                    if (attempt_phase_modes_[node] !=
                        committed_phase_modes_[node]) {
                        saturation_properties_[node] =
                            phase_properties(node).evaluate_saturation(
                                substep_previous_.nodes[node].pressure_pa);
                    }
                }
            }
        }
        if (success) {
            if (std::chrono::steady_clock::now() - started > deadline &&
                !settings.allow_converged_deadline_overrun) {
                stopped_ = true;
                result.report.status = runtime::StepStatus::deadline_miss;
                result.report.reason = "DEADLINE_EXCEEDED";
                result.report.cycle = committed.committed_cycle;
                result.report.elapsed = std::chrono::duration_cast<std::chrono::nanoseconds>(
                    std::chrono::steady_clock::now() - started);
                return result;
            }
            assign_state_vector(committed, substep_previous_);
            if (settings.committed_cycle_increment >
                std::numeric_limits<std::uint64_t>::max() -
                    committed.committed_cycle) {
                throw std::overflow_error(
                    "committed base-cycle index overflow");
            }
            committed.committed_cycle +=
                settings.committed_cycle_increment;
            std::ranges::copy(
                reference_vapor_properties_, committed_vapor_properties_.begin());
            std::ranges::copy(
                reference_liquid_properties_, committed_liquid_properties_.begin());
            std::ranges::copy(
                saturation_properties_,
                committed_saturation_properties_.begin());
            for (std::size_t node = 0; node < model_.nodes.size(); ++node) {
                if (committed_phase_modes_[node] != attempt_phase_modes_[node]) {
                    ++phase_mode_switch_count_;
                }
            }
            committed_phase_modes_ = attempt_phase_modes_;
            committed_transition_targets_ = attempt_transition_targets_;
            committed_transition_counts_ = attempt_transition_counts_;
            commit_flow_observations(committed);
            std::ranges::copy(pending_thermal_observations_,
                committed_thermal_observations_.begin());
            result.substeps = substeps;
            result.failure_kind = NetworkFailureKind::none;
            result.last_trial_rejection_kind = NonlinearTrialRejectionKind::none;
            result.report.status = runtime::StepStatus::committed;
            result.report.reason = result.approximate_committed
                ? result.guarded_approximation_trigger ==
                        GuardedApproximationTrigger::soft_deadline
                    ? "COMMITTED_APPROXIMATE_SOFT_DEADLINE"
                    : "COMMITTED_APPROXIMATE_ITERATION_LIMIT"
                : result.numerical_boundary_projection_count > 0U
                    ? "COMMITTED_WITH_NUMERICAL_BOUNDARY_ADJUSTMENT"
                    : "COMMITTED";
            result.report.cycle = committed.committed_cycle;
            result.report.elapsed = std::chrono::duration_cast<std::chrono::nanoseconds>(
                std::chrono::steady_clock::now() - started);
            return result;
        }
    }

    if (settings.enable_jacobian_audit_on_failure) {
        const std::uint32_t final_substeps =
            settings.allowed_substeps[
                settings.allowed_substep_count - 1U];
        append_jacobian_audit(
            substep_previous_,
            candidate_,
            settings.outer_step_s /
                static_cast<double>(final_substeps));
    }
    stopped_ = true;
    result.report.status = runtime::StepStatus::solver_failure;
    result.report.reason =
        result.guarded_approximation_limit_reached
        ? "GUARDED_APPROXIMATION_LIMIT_REACHED"
        : "NONLINEAR_NOT_CONVERGED";
    result.report.cycle = committed.committed_cycle;
    result.report.elapsed = std::chrono::duration_cast<std::chrono::nanoseconds>(
        std::chrono::steady_clock::now() - started);
    return result;
}

}  // namespace pts::solver
