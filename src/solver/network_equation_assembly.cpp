#include "pts/solver/network_equation_assembly.hpp"

#include "pts/runtime/windows_scheduling.hpp"

#include "pts/solver/five_equation_network.hpp"

#include <algorithm>
#include <chrono>
#include <condition_variable>
#include <exception>
#include <iomanip>
#include <limits>
#include <mutex>
#include <optional>
#include <sstream>
#include <stdexcept>
#include <thread>

namespace pts::solver {
namespace {

physics::DensityState density_state(const thermo::PhaseState& state) {
    return physics::DensityState{
        .density_kg_m3 = state.density_kg_m3,
        .d_density_d_pressure = state.d_density_d_pressure,
        .d_density_d_enthalpy = state.d_density_d_enthalpy,
    };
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

}  // namespace

class DeviceEquationAssemblyEvaluator {
public:
    DeviceEquationAssemblyEvaluator(
        const std::vector<std::unique_ptr<CompiledEquationBlock>>& blocks,
        const CscPattern& pattern,
        const bool parallel_safe,
        const std::size_t maximum_lanes,
        std::vector<std::uint64_t> worker_affinity_masks)
        : blocks_(blocks),
          block_count_(blocks.size()),
          lane_count_(std::min<std::size_t>(
              parallel_safe && block_count_ >= 24U ? 4U :
              (parallel_safe && block_count_ >= 12U ? 2U : 1U),
              maximum_lanes == 0U
                  ? std::numeric_limits<std::size_t>::max()
                  : std::max<std::size_t>(1U, maximum_lanes))),
          worker_affinity_masks_(std::move(worker_affinity_masks)),
          errors_(block_count_),
          elapsed_ns_(block_count_, 0U) {
        if (lane_count_ > 1U) {
            lane_systems_.reserve(lane_count_);
            for (std::size_t lane = 0U; lane < lane_count_; ++lane) {
                lane_systems_.push_back(
                    std::make_unique<SparseSystem>(pattern));
            }
            workers_.reserve(lane_count_ - 1U);
            for (std::size_t lane = 1U; lane < lane_count_; ++lane) {
                workers_.emplace_back([this, lane] { worker_loop(lane); });
            }
        }
    }

    ~DeviceEquationAssemblyEvaluator() {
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

    DeviceEquationAssemblyEvaluator(
        const DeviceEquationAssemblyEvaluator&) = delete;
    DeviceEquationAssemblyEvaluator& operator=(
        const DeviceEquationAssemblyEvaluator&) = delete;

    [[nodiscard]] std::size_t lane_count() const noexcept {
        return lane_count_;
    }

    void assemble(
        const std::vector<std::size_t>& input_offsets,
        const std::vector<double>& inputs,
        const BasicNetworkModel& model,
        const core::ModelState& previous,
        const core::ModelState& candidate,
        const double step_s,
        const NetworkAssemblyWorkspace& workspace,
        SparseSystem& destination,
        const bool collect_timings) {
        if (lane_count_ == 1U) {
            merge_elapsed_ns_ = 0U;
            std::ranges::fill(errors_, std::exception_ptr{});
            assemble_lane(
                0U, input_offsets, inputs, model, previous, candidate,
                step_s, workspace, destination, collect_timings);
            rethrow_first_error();
            return;
        }

        {
            const std::lock_guard lock(mutex_);
            input_offsets_ = &input_offsets;
            inputs_ = &inputs;
            model_ = &model;
            previous_ = &previous;
            candidate_ = &candidate;
            step_s_ = step_s;
            workspace_ = &workspace;
            collect_timings_ = collect_timings;
            std::ranges::fill(errors_, std::exception_ptr{});
            pending_workers_ = workers_.size();
            ++generation_;
        }
        start_.notify_all();
        assemble_lane(
            0U, input_offsets, inputs, model, previous, candidate,
            step_s, workspace, *lane_systems_[0U], collect_timings);
        {
            std::unique_lock lock(mutex_);
            done_.wait(lock, [this] { return pending_workers_ == 0U; });
        }
        rethrow_first_error();
        const auto merge_started = collect_timings
            ? std::chrono::steady_clock::now()
            : std::chrono::steady_clock::time_point{};
        merge_into(destination);
        merge_elapsed_ns_ = collect_timings
            ? static_cast<std::uint64_t>(
                  std::chrono::duration_cast<std::chrono::nanoseconds>(
                      std::chrono::steady_clock::now() - merge_started)
                      .count())
            : 0U;
    }

    [[nodiscard]] std::span<const std::uint64_t> elapsed_ns() const noexcept {
        return elapsed_ns_;
    }

    [[nodiscard]] std::uint64_t merge_elapsed_ns() const noexcept {
        return merge_elapsed_ns_;
    }

    [[nodiscard]] std::optional<std::size_t> first_error_block()
        const noexcept {
        for (std::size_t block = 0U; block < errors_.size(); ++block) {
            if (errors_[block]) {
                return block;
            }
        }
        return std::nullopt;
    }

private:
    void assemble_lane(
        const std::size_t lane,
        const std::vector<std::size_t>& input_offsets,
        const std::vector<double>& inputs,
        const BasicNetworkModel& model,
        const core::ModelState& previous,
        const core::ModelState& candidate,
        const double step_s,
        const NetworkAssemblyWorkspace& workspace,
        SparseSystem& system,
        const bool collect_timings) noexcept {
        if (lane_count_ > 1U) {
            system.reset_numeric();
        }
        for (std::size_t block = lane; block < block_count_;
             block += lane_count_) {
            const auto started = collect_timings
                ? std::chrono::steady_clock::now()
                : std::chrono::steady_clock::time_point{};
            try {
                const std::size_t begin = input_offsets[block];
                const std::size_t end = input_offsets[block + 1U];
                blocks_[block]->assemble(
                    EquationBlockAssemblyContext{
                        .step_s = step_s,
                        .previous = previous,
                        .candidate = candidate,
                        .inputs = std::span<const double>(inputs).subspan(
                            begin, end - begin),
                        .flow_evaluations =
                            workspace.latest_flow_evaluations,
                        .node_vapor_properties =
                            workspace.vapor_properties,
                        .node_liquid_properties =
                            workspace.liquid_properties,
                        .node_saturation_properties =
                            workspace.saturation_properties,
                        .characteristic_mass_flow_kg_s =
                            characteristic_mass_flow(
                                model, block, previous),
                    },
                    system);
            } catch (...) {
                errors_[block] = std::current_exception();
            }
            elapsed_ns_[block] = collect_timings
                ? static_cast<std::uint64_t>(
                      std::chrono::duration_cast<std::chrono::nanoseconds>(
                          std::chrono::steady_clock::now() - started)
                          .count())
                : 0U;
        }
    }

    void rethrow_first_error() const {
        for (const std::exception_ptr& error : errors_) {
            if (error) {
                std::rethrow_exception(error);
            }
        }
    }

    void merge_into(SparseSystem& destination) const noexcept {
        std::span<double> destination_residual =
            destination.mutable_residual();
        std::span<double> destination_jacobian =
            destination.mutable_jacobian_values();
        for (const auto& lane_system : lane_systems_) {
            const std::span<const double> lane_residual =
                lane_system->residual();
            const std::span<const double> lane_jacobian =
                lane_system->jacobian_values();
            for (std::size_t row = 0U; row < destination_residual.size();
                 ++row) {
                destination_residual[row] += lane_residual[row];
            }
            for (std::size_t slot = 0U; slot < destination_jacobian.size();
                 ++slot) {
                destination_jacobian[slot] += lane_jacobian[slot];
            }
        }
    }

    void worker_loop(const std::size_t lane) noexcept {
        if (lane > 0U &&
            lane - 1U < worker_affinity_masks_.size()) {
            static_cast<void>(runtime::try_set_current_thread_ideal_processor(
                worker_affinity_masks_[lane - 1U]));
        }
        std::uint64_t observed_generation = 0U;
        while (true) {
            const std::vector<std::size_t>* input_offsets = nullptr;
            const std::vector<double>* inputs = nullptr;
            const BasicNetworkModel* model = nullptr;
            const core::ModelState* previous = nullptr;
            const core::ModelState* candidate = nullptr;
            double step_s = 0.0;
            const NetworkAssemblyWorkspace* workspace = nullptr;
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
                input_offsets = input_offsets_;
                inputs = inputs_;
                model = model_;
                previous = previous_;
                candidate = candidate_;
                step_s = step_s_;
                workspace = workspace_;
                collect_timings = collect_timings_;
            }
            assemble_lane(
                lane, *input_offsets, *inputs, *model, *previous,
                *candidate, step_s, *workspace, *lane_systems_[lane],
                collect_timings);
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
    std::vector<std::unique_ptr<SparseSystem>> lane_systems_;
    std::vector<std::exception_ptr> errors_;
    std::vector<std::uint64_t> elapsed_ns_;
    std::uint64_t merge_elapsed_ns_{};
    std::mutex mutex_;
    std::condition_variable start_;
    std::condition_variable done_;
    const std::vector<std::size_t>* input_offsets_{};
    const std::vector<double>* inputs_{};
    const BasicNetworkModel* model_{};
    const core::ModelState* previous_{};
    const core::ModelState* candidate_{};
    double step_s_{};
    const NetworkAssemblyWorkspace* workspace_{};
    bool collect_timings_{};
    std::size_t pending_workers_{};
    std::uint64_t generation_{};
    bool stopping_{};
    std::vector<std::uint64_t> worker_affinity_masks_;
    std::vector<std::thread> workers_;
};

NetworkEquationAssembly::NetworkEquationAssembly(
    FiveEquationNetworkStepper& stepper,
    const std::size_t maximum_lanes,
    std::vector<std::uint64_t> worker_affinity_masks) noexcept
    : stepper_(stepper),
      maximum_lanes_(maximum_lanes),
      worker_affinity_masks_(std::move(worker_affinity_masks)) {}

NetworkEquationAssembly::~NetworkEquationAssembly() = default;

void NetworkAssemblyWorkspace::prepare(
    const std::size_t node_count,
    const std::size_t flow_count) {
    active_flow_local_loss_coefficients.resize(flow_count);
    latest_flow_evaluations.resize(flow_count);
    vapor_properties.resize(node_count);
    liquid_properties.resize(node_count);
    saturation_properties.resize(node_count);
    previous_inventories.resize(node_count);
    transport_appearance_seed.resize(node_count, 0.0);
    thermal_appearance_guesses.reserve(node_count);
}

void NetworkEquationAssembly::prepare(
    const std::size_t node_count,
    const std::size_t flow_count) {
    workspace_.prepare(node_count, flow_count);
    device_assembly_ = std::make_unique<DeviceEquationAssemblyEvaluator>(
        stepper_.equation_blocks_, stepper_.system_.pattern(),
        stepper_.model_.equation_block_parallel_evaluation_safe,
        maximum_lanes_, worker_affinity_masks_);
}

std::size_t NetworkEquationAssembly::device_assembly_lane_count()
    const noexcept {
    return device_assembly_ != nullptr ? device_assembly_->lane_count() : 0U;
}

void NetworkEquationAssembly::assemble(
    const core::ModelState& previous,
    const core::ModelState& candidate,
    const double step_s,
    NetworkStepResult* const profiling_result) {
    using ProfilingClock = std::chrono::steady_clock;
    const bool profiling = profiling_result != nullptr;
    const auto assembly_started = profiling
        ? ProfilingClock::now()
        : ProfilingClock::time_point{};
    auto stage_started = assembly_started;
    const auto finish_stage =
        [&](std::uint64_t NetworkStepResult::* const field) {
            if (!profiling) {
                return;
            }
            const auto now = ProfilingClock::now();
            profiling_result->*field += static_cast<std::uint64_t>(
                std::chrono::duration_cast<std::chrono::nanoseconds>(
                    now - stage_started).count());
            stage_started = now;
        };

    NetworkAssemblyWorkspace& workspace = workspace_;

    stepper_.system_.reset_numeric();
    finish_stage(&NetworkStepResult::numeric_reset_ns);
    try {
        stepper_.evaluate_node_properties(candidate);
    } catch (...) {
        // Rejected phase-domain trials consume time too. Keep their cost in
        // the opt-in diagnostic profile without changing rejection semantics.
        finish_stage(&NetworkStepResult::property_batch_evaluation_ns);
        throw;
    }
    finish_stage(&NetworkStepResult::property_batch_evaluation_ns);

    const bool saturation_needed =
        stepper_.model_.drift_flux.mode ==
            physics::DriftFluxMode::ishii_harmathy ||
        stepper_.model_.phase_change.enabled ||
        std::ranges::any_of(
            stepper_.model_.nodes,
            [](const VolumeNodeModel& node) {
                return node.phase_change_override.has_value() &&
                    node.phase_change_override->enabled;
            });
    for (std::size_t node = 0; node < stepper_.model_.nodes.size(); ++node) {
        const core::NodeState& state = candidate.nodes[node];
        const physics::PhaseChangeParameters& phase_change =
            stepper_.model_.nodes[node].phase_change_override.has_value()
            ? *stepper_.model_.nodes[node].phase_change_override
            : stepper_.model_.phase_change;
        if (saturation_needed) {
            workspace.saturation_properties[node] =
                stepper_.phase_properties(node).evaluate_saturation(
                    state.pressure_pa);
        }
        const physics::InventoryEvaluation inventory =
            physics::evaluate_inventory(
                stepper_.model_.nodes[node].volume_m3,
                state,
                density_state(workspace.vapor_properties[node]),
                density_state(workspace.liquid_properties[node]));
        stepper_.inventory_stencils_[node].assemble_backward_euler(
            workspace.previous_inventories[node],
            inventory,
            step_s,
            stepper_.system_);
        stepper_.pressure_work_stencils_[node].assemble_backward_euler(
            stepper_.model_.nodes[node].volume_m3,
            previous.nodes[node].void_fraction,
            state,
            step_s,
            stepper_.system_);
        if (!phase_change.enabled && stepper_.model_.interfacial_heat.coefficient_w_m3_k > 0.0 &&
            stepper_.attempt_phase_modes_[node] == PhaseMode::two_phase) {
            stepper_.interfacial_heat_stencils_[node].assemble(
                stepper_.model_.nodes[node].volume_m3,
                physics::evaluate_interfacial_heat(
                    workspace.vapor_properties[node],
                    workspace.liquid_properties[node],
                    stepper_.model_.interfacial_heat),
                stepper_.system_);
        }
        if (phase_change.enabled &&
            stepper_.attempt_phase_modes_[node] == PhaseMode::two_phase) {
            stepper_.phase_change_stencils_[node].assemble(
                stepper_.model_.nodes[node].volume_m3,
                physics::evaluate_interfacial_phase_exchange(physics::PhaseChangeInput{
                    .state = state,
                    .vapor = workspace.vapor_properties[node],
                    .liquid = workspace.liquid_properties[node],
                    .saturation = workspace.saturation_properties[node],
                    .parameters = phase_change,
                    .step_s = step_s,
                }, stepper_.model_.interfacial_heat),
                stepper_.system_);
        }
    }
    finish_stage(&NetworkStepResult::node_equation_assembly_ns);

    for (std::size_t flow = 0; flow < stepper_.model_.flows.size(); ++flow) {
        workspace.active_flow_local_loss_coefficients[flow] =
            stepper_.model_.flows[flow].geometry.local_loss_coefficient;
    }
    for (const std::unique_ptr<CompiledEquationBlock>& block :
         stepper_.equation_blocks_) {
        block->accumulate_flow_local_loss(
            candidate, workspace.active_flow_local_loss_coefficients);
    }
    for (std::size_t flow = 0; flow < stepper_.model_.flows.size(); ++flow) {
        const FlowPathModel& path = stepper_.model_.flows[flow];
        const std::size_t left = path.connection.from_node;
        const std::size_t right = path.connection.to_node;
        physics::FlowPathGeometry active_geometry = path.geometry;
        active_geometry.local_loss_coefficient =
            workspace.active_flow_local_loss_coefficients[flow];
        const physics::HomogeneousFlowEvaluation evaluation =
            physics::evaluate_homogeneous_flow(
                active_geometry,
                physics::HomogeneousFlowInput{
                    .left = candidate.nodes[left],
                    .right = candidate.nodes[right],
                    .left_vapor = workspace.vapor_properties[left],
                    .left_liquid = workspace.liquid_properties[left],
                    .right_vapor = workspace.vapor_properties[right],
                    .right_liquid = workspace.liquid_properties[right],
                    .mass_flow_kg_s = candidate.flows[flow].mass_flow_kg_s,
                    .previous_mass_flow_kg_s =
                        previous.flows[flow].mass_flow_kg_s,
                    .step_s = step_s,
                    .drift_flux = stepper_.model_.drift_flux,
                    .left_saturation = workspace.saturation_properties[left],
                    .right_saturation = workspace.saturation_properties[right],
                });
        workspace.latest_flow_evaluations[flow] = evaluation;
        stepper_.flow_stencils_[flow].assemble(
            evaluation, stepper_.system_);
    }
    finish_stage(&NetworkStepResult::flow_equation_assembly_ns);

    try {
        device_assembly_->assemble(
            stepper_.equation_block_input_offsets_,
            stepper_.equation_block_inputs_, stepper_.model_, previous,
            candidate, step_s, workspace, stepper_.system_, profiling);
    } catch (const std::exception& error) {
        const std::size_t block =
            device_assembly_->first_error_block().value_or(0U);
        const EquationBlockLocation location =
            stepper_.equation_blocks_[block]->location();
        const EquationBlockDescriptor& descriptor =
            stepper_.equation_blocks_[block]->descriptor();
        std::ostringstream detail;
        detail << std::setprecision(17)
               << "equation block " << block << " ("
               << descriptor.type_id << ") assembly failed: "
               << error.what() << " values={";
        for (std::size_t local = 0U;
             local < descriptor.variables.size(); ++local) {
            if (local != 0U) {
                detail << ',';
            }
            detail << descriptor.variables[local].id << '='
                   << candidate.device_values[
                          location.device_value_begin + local];
        }
        detail << '}';
        throw std::runtime_error(detail.str());
    }
    if (profiling) {
        profiling_result->device_equation_merge_ns +=
            device_assembly_->merge_elapsed_ns();
        const auto elapsed_ns = device_assembly_->elapsed_ns();
        const std::size_t profiled_blocks = std::min(
            elapsed_ns.size(),
            profiling_result->device_block_assembly_ns.size());
        for (std::size_t block = 0U; block < profiled_blocks; ++block) {
            profiling_result->device_block_assembly_ns[block] +=
                elapsed_ns[block];
        }
        if (elapsed_ns.size() > profiled_blocks) {
            profiling_result->device_block_profile_truncated = true;
        }
    }
    finish_stage(&NetworkStepResult::device_equation_assembly_ns);

    for (std::size_t block = 0;
         block < stepper_.equation_blocks_.size(); ++block) {
        const auto block_started = profiling
            ? ProfilingClock::now()
            : ProfilingClock::time_point{};
        const std::size_t begin =
            stepper_.equation_block_input_offsets_[block];
        const std::size_t end =
            stepper_.equation_block_input_offsets_[block + 1U];
        try {
            stepper_.equation_blocks_[block]->apply_active_equations(
                EquationBlockAssemblyContext{
                    .step_s = step_s,
                    .previous = previous,
                    .candidate = candidate,
                    .inputs = std::span<const double>(
                        stepper_.equation_block_inputs_)
                                  .subspan(begin, end - begin),
                    .flow_evaluations = workspace.latest_flow_evaluations,
                    .node_vapor_properties = workspace.vapor_properties,
                    .node_liquid_properties = workspace.liquid_properties,
                    .node_saturation_properties =
                        workspace.saturation_properties,
                    .characteristic_mass_flow_kg_s = characteristic_mass_flow(
                        stepper_.model_, block, previous),
                },
                stepper_.system_);
        } catch (const std::exception& error) {
            throw std::runtime_error(
                "equation block " + std::to_string(block) + " (" +
                stepper_.equation_blocks_[block]->descriptor().type_id +
                ") active-equation assembly failed: " + error.what());
        }
        if (profiling) {
            if (block <
                profiling_result->device_block_active_equation_ns.size()) {
                profiling_result->device_block_active_equation_ns[block] +=
                    static_cast<std::uint64_t>(
                        std::chrono::duration_cast<std::chrono::nanoseconds>(
                            ProfilingClock::now() - block_started).count());
            } else {
                profiling_result->device_block_profile_truncated = true;
            }
        }
    }
    finish_stage(&NetworkStepResult::device_active_equation_assembly_ns);

    for (std::size_t wall = 0;
         wall < stepper_.model_.heat_walls.size(); ++wall) {
        const BasicHeatWallModel& wall_model =
            stepper_.model_.heat_walls[wall];
        const std::size_t node = wall_model.node_index;
        stepper_.heat_wall_stencils_[wall].assemble(
            physics::evaluate_basic_heat_wall(
                candidate.nodes[node],
                workspace.vapor_properties[node],
                workspace.liquid_properties[node],
                previous.walls[wall].temperature_k,
                candidate.walls[wall].temperature_k,
                stepper_.wall_heat_sources_w_[wall],
                step_s,
                wall_model.parameters),
            stepper_.system_);
    }
    stepper_.assemble_node_sources(candidate);
    stepper_.apply_active_phase_equations(candidate, step_s);
    stepper_.apply_boundary_equations(candidate);
    finish_stage(&NetworkStepResult::final_equation_assembly_ns);

    if (profiling) {
        ++profiling_result->assembly_calls;
        profiling_result->total_assembly_ns +=
            static_cast<std::uint64_t>(
                std::chrono::duration_cast<std::chrono::nanoseconds>(
                    ProfilingClock::now() - assembly_started).count());
    }
}

}  // namespace pts::solver
