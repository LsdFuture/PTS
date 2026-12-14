#pragma once

#include "pts/model/boundary_program.hpp"
#include "pts/model/engineering_results.hpp"
#include "pts/runtime/committed_measurement_bus.hpp"

#include <chrono>
#include <array>
#include <cstddef>
#include <cstdint>
#include <limits>
#include <optional>
#include <string>
#include <string_view>
#include <vector>

#include <nlohmann/json.hpp>

namespace pts::runtime {

struct RuntimeIntervalTiming {
    // Optional diagnostic probes populated only when a caller supplies this
    // object. Production real-time runs without a timing report do not read a
    // clock at these internal phase boundaries.
    std::chrono::nanoseconds checkpoint{};
    std::chrono::nanoseconds control_prepare{};
    std::chrono::nanoseconds solver_step{};
    std::chrono::nanoseconds rollback{};
};

struct InputLatchRuntimeState {
    double value{};
    std::uint64_t sequence{};
    bool pending{};
    double pending_value{};
    std::uint64_t pending_sequence{};
};

// Real-valued monitoring signals (flags/enums are exact 0/1 or declared codes).
// Updated only by a controller execution and checkpointed with its integrator.
enum class ControlSignal : std::size_t {
    effective_setpoint, raw_measurement, measurement, error,
    proportional_term, integral_term, unlimited_output, applied_output,
    automatic_mode, enabled, output_saturated, integral_limited, rate_limited,
    last_execution_time_s, execution_sequence, runtime_valid,
    setpoint_owner, output_owner, count,
};
using ControllerObservation = std::array<double, static_cast<std::size_t>(ControlSignal::count)>;
inline constexpr std::array<std::string_view, static_cast<std::size_t>(ControlSignal::count)> control_signal_names{
    "effective_setpoint", "raw_measurement", "measurement", "error", "proportional_term", "integral_term",
    "unlimited_output", "applied_output", "automatic_mode", "enabled", "output_saturated", "integral_limited",
    "rate_limited", "last_execution_time_s", "execution_sequence", "runtime_valid", "setpoint_owner", "output_owner",
};

struct ControllerRuntimeState {
    double integral{};
    double held_output{};
    std::uint64_t next_execution_cycle{};
    std::uint64_t execution_count{};
    // A stateful first-order engineering measurement filter must be committed
    // and restored with the controller. Unfiltered controllers keep the
    // canonical zero/false representation.
    double filtered_measurement{};
    bool measurement_filter_initialized{};
    ControllerObservation observation{};
};

struct RuntimeProgramState {
    std::uint64_t next_event_index{};
    std::vector<InputLatchRuntimeState> input_latches;
    std::vector<ControllerRuntimeState> controllers;
};

class CompiledRuntimeProgram {
public:
    [[nodiscard]] double duration_s() const noexcept { return duration_s_; }
    [[nodiscard]] double sample_period_s() const noexcept { return sample_period_s_; }
    [[nodiscard]] std::uint64_t duration_cycles() const noexcept {
        return duration_cycles_;
    }
    // Continuous signal sessions retain the finite schedule as their input
    // envelope while controllers keep executing until the owner stops them.
    void enable_continuous_execution() noexcept { continuous_execution_ = true; }
    [[nodiscard]] bool continuous_execution() const noexcept {
        return continuous_execution_;
    }
    [[nodiscard]] std::size_t input_count() const noexcept { return inputs_.size(); }
    [[nodiscard]] std::size_t event_count() const noexcept { return events_.size(); }
    [[nodiscard]] std::optional<std::uint64_t>
    next_scheduled_event_cycle() const noexcept;
    [[nodiscard]] std::size_t controller_count() const noexcept {
        return controllers_.size();
    }
    [[nodiscard]] std::size_t device_command_count() const noexcept {
        return device_commands_.size();
    }
    [[nodiscard]] std::size_t device_input_program_count() const noexcept {
        return device_input_programs_.size();
    }

    // An external producer may stage at most its newest update. It becomes visible
    // at the next prepare_cycle call. Stale/duplicate sequence numbers are ignored.
    [[nodiscard]] bool stage_input(
        std::string_view input_id,
        double value,
        std::uint64_t sequence);

    // Prepares [begin_cycle, end_cycle) while retaining the 20 ms base-cycle
    // ordering of scheduled events and controllers. Physical-state feedback is
    // sampled from the last committed state throughout this macro interval.
    void prepare_interval(
        const model::CompiledNetwork& network,
        std::uint64_t begin_cycle,
        std::uint64_t end_cycle,
        const core::ModelState& committed,
        solver::FiveEquationNetworkStepper& stepper);

    // Prepares the interval [cycle, cycle + 1]. Pending inputs are latched first,
    // then scheduled events execute, then each due controller executes exactly once
    // from the last committed physical state. Boundary thermodynamic state is
    // evaluated at the implicit end time while controller outputs are held through
    // all nonlinear/substep attempts.
    void prepare_cycle(
        const model::CompiledNetwork& network,
        std::uint64_t cycle,
        const core::ModelState& committed,
        solver::FiveEquationNetworkStepper& stepper);

    // Compatibility entry point for interval preparation without physical-state
    // feedback controllers.
    void prepare_interval(
        const model::CompiledNetwork& network,
        std::uint64_t begin_cycle,
        std::uint64_t end_cycle,
        solver::FiveEquationNetworkStepper& stepper);

    // Compatibility entry point for programs without physical-state feedback.
    // State-feedback controllers require the overload above.
    void prepare_cycle(
        const model::CompiledNetwork& network,
        std::uint64_t cycle,
        solver::FiveEquationNetworkStepper& stepper);

    // Applies the time-zero boundary setpoints, initial device commands, and
    // initial held controller outputs without consuming events or advancing
    // controller state. This is the runtime-program contract used by offline
    // consistent-initial-condition calculation.
    void apply_initial_conditions(
        const model::CompiledNetwork& network,
        solver::FiveEquationNetworkStepper& stepper) const;
    // Boundary rows must be declared before the stepper's one-time sparse
    // factorization. Device inputs are intentionally not touched here.
    void declare_initial_boundaries(
        const model::CompiledNetwork& network,
        solver::FiveEquationNetworkStepper& stepper) const;

    [[nodiscard]] double input_value(std::size_t input_index) const;
    [[nodiscard]] std::uint64_t input_sequence(std::size_t input_index) const;
    [[nodiscard]] double controller_output(std::size_t controller_index) const;
    [[nodiscard]] std::uint64_t controller_execution_count(
        std::size_t controller_index) const;
    // Read-only cached values. No PI execution, physical queries or time advance.
    [[nodiscard]] const ControllerObservation& controller_observation(std::size_t index) const;
    [[nodiscard]] std::string_view controller_id(std::size_t index) const;

    [[nodiscard]] RuntimeProgramState runtime_state() const;
    void restore_runtime_state(
        const RuntimeProgramState& state,
        std::uint64_t committed_cycle);
    // Reapply the already-restored input, controller, and boundary values at a
    // committed cycle without consuming an event or integrating a controller.
    // This is used when an outer wall-clock deadline rejects a solver step that
    // had otherwise converged and must be rolled back as one transaction.
    void reapply_committed_outputs(
        const model::CompiledNetwork& network,
        std::uint64_t committed_cycle,
        solver::FiveEquationNetworkStepper& stepper) const;

private:
    friend solver::NetworkStepResult step_runtime_interval(
        const model::CompiledNetwork&,
        std::uint64_t,
        std::uint64_t,
        CompiledRuntimeProgram&,
        solver::FiveEquationNetworkStepper&,
        core::ModelState&,
        const solver::NetworkStepSettings&,
        RuntimeIntervalTiming*);
    friend solver::NetworkStepResult step_runtime_cycle(
        const model::CompiledNetwork&,
        std::uint64_t,
        CompiledRuntimeProgram&,
        solver::FiveEquationNetworkStepper&,
        core::ModelState&,
        const solver::NetworkStepSettings&);
    friend CompiledRuntimeProgram compile_runtime_program(
        const model::CompiledNetwork&,
        const nlohmann::json&);

    void apply_latched_outputs(
        const model::CompiledNetwork& network,
        double boundary_time_s,
        solver::FiveEquationNetworkStepper& stepper) const;

    struct InputDefinition {
        std::string id;
        double minimum{};
        double maximum{};
        double maximum_rise_rate_per_s{
            std::numeric_limits<double>::infinity()};
        double maximum_fall_rate_per_s{
            std::numeric_limits<double>::infinity()};
    };
    struct ScheduledEvent {
        std::uint64_t cycle{};
        int priority{};
        std::string stable_id;
        std::size_t input_index{};
        double value{};
        std::uint64_t sequence{};
    };
    enum class PiControllerKind {
        boundary_flow_from_input,
        device_input_from_device_value,
        device_input_from_multiple_measurements,
        threshold_interlock_to_inputs,
        boundary_liquid_enthalpy_offset_from_device_value,
        boundary_liquid_enthalpy_offset_from_pipe_segment_measurement,
    };
    enum class MeasurementSourceKind {
        device_value,
        device_control_measurement,
        node_engineering_result,
        flow_engineering_result,
    };
    struct MeasurementTermDefinition {
        MeasurementSourceKind kind{MeasurementSourceKind::device_value};
        std::size_t block_index{};
        std::size_t value_index{};
        std::size_t control_measurement_index{};
        std::size_t device_value_begin{};
        std::size_t node_index{};
        model::EngineeringNodeMeasurement node_measurement{
            model::EngineeringNodeMeasurement::pressure_pa};
        bool network_flow{};
        std::size_t flow_index{};
        model::EngineeringFlowMeasurement flow_measurement{
            model::EngineeringFlowMeasurement::total_mass_flow_kg_s};
        double coefficient{1.0};
    };
    struct ControllerSetpointPoint {
        std::uint64_t cycle{};
        double value{};
    };
    struct InterlockActionDefinition {
        std::size_t input_index{};
        double normal_value{};
        double active_value{};
    };
    struct PiControllerDefinition {
        std::string id;
        PiControllerKind kind{PiControllerKind::boundary_flow_from_input};
        std::size_t input_index{};
        std::size_t flow_index{};
        std::size_t measurement_device_value{};
        std::size_t measurement_node_index{};
        model::EngineeringNodeMeasurement measurement_node_quantity{
            model::EngineeringNodeMeasurement::pressure_pa};
        std::size_t output_block_index{};
        std::size_t output_block_input_index{};
        std::size_t output_boundary_index{};
        std::size_t output_boundary_track_index{};
        std::uint64_t period_cycles{};
        std::uint64_t phase_cycles{};
        double period_s{};
        double setpoint{};
        std::optional<std::size_t> setpoint_input_index;
        std::vector<ControllerSetpointPoint> setpoint_program;
        double proportional_gain{};
        double integral_gain_per_s{};
        double bias{};
        double integral_minimum{};
        double integral_maximum{};
        double output_minimum{};
        double output_maximum{};
        // Back-calculation gain and asymmetric output-rate limits are optional
        // improvements for the multi-measurement controller. Existing PI
        // definitions retain their previous behavior with zero/infinite values.
        double anti_windup_gain_per_s{};
        double maximum_output_rise_per_s{
            std::numeric_limits<double>::infinity()};
        double maximum_output_fall_per_s{
            std::numeric_limits<double>::infinity()};
        double measurement_filter_time_constant_s{};
        std::optional<std::size_t> automatic_mode_input_index;
        std::optional<std::size_t> manual_output_input_index;
        // An optional equipment-service permissive overrides both automatic
        // and manual operation. Values below 0.5 force disabled_output; the
        // PI integral tracks that output for a bumpless restart.
        std::optional<std::size_t> enable_input_index;
        double disabled_output{};
        std::vector<MeasurementTermDefinition> measurement_terms;
        bool interlock_trip_below{};
        bool interlock_latching{};
        std::optional<std::size_t> interlock_reset_input_index;
        double interlock_trip_setpoint{};
        double interlock_reset_setpoint{};
        double interlock_pickup_delay_s{};
        double interlock_reset_delay_s{};
        std::vector<InterlockActionDefinition> interlock_actions;
    };
    struct DeviceCommandDefinition {
        std::size_t input_index{};
        std::size_t block_index{};
        std::size_t block_input_index{};
    };
    struct DeviceInputProgramPoint {
        std::uint64_t cycle{};
        double value{};
    };
    struct DeviceInputProgramDefinition {
        std::size_t block_index{};
        std::size_t block_input_index{};
        std::vector<DeviceInputProgramPoint> points;
    };
    enum class OperatorBoundaryBasis {
        pressure_temperature,
        pressure_equilibrium_quality,
    };
    struct OperatorBoundaryDefinition {
        std::size_t boundary_index{};
        std::size_t active_input_index{};
        std::size_t pressure_input_index{};
        std::optional<std::size_t> temperature_input_index;
        std::optional<std::size_t> quality_input_index;
        std::optional<std::size_t> mass_flow_input_index;
        OperatorBoundaryBasis basis{
            OperatorBoundaryBasis::pressure_temperature};
        mutable bool cache_valid{};
        mutable std::uint64_t cached_pressure_sequence{};
        mutable std::uint64_t cached_thermal_sequence{};
        mutable double cached_pressure_value{};
        mutable double cached_thermal_value{};
        mutable core::NodeState cached_node_state;
    };

    [[nodiscard]] std::size_t find_input(std::string_view input_id) const;
    void apply_input_update(
        std::size_t input_index,
        double value,
        std::uint64_t sequence);
    [[nodiscard]] bool stage_input_update(
        std::size_t input_index,
        double value,
        std::uint64_t sequence);

    double duration_s_{};
    double sample_period_s_{};
    std::uint64_t duration_cycles_{};
    bool continuous_execution_{};
    model::CompiledBoundaryProgram boundary_program_;
    std::vector<InputDefinition> inputs_;
    std::vector<ScheduledEvent> events_;
    std::vector<DeviceCommandDefinition> device_commands_;
    std::vector<DeviceInputProgramDefinition> device_input_programs_;
    std::vector<OperatorBoundaryDefinition> operator_boundary_controls_;
    std::vector<PiControllerDefinition> controllers_;
    CommittedMeasurementBus measurement_bus_;
    RuntimeProgramState state_;
};

// Executes one schema-v2 runtime cycle as a single transaction. If the physical
// solve fails, network phase modes, device modes, event/input/controller state,
// and all latched boundary/device outputs are restored to the last committed
// outer-cycle boundary. A caller may therefore inspect the stopped state or
// explicitly retry without consuming an event or integrating a controller twice.
[[nodiscard]] solver::NetworkStepResult step_runtime_cycle(
    const model::CompiledNetwork& network,
    std::uint64_t cycle,
    CompiledRuntimeProgram& program,
    solver::FiveEquationNetworkStepper& stepper,
    core::ModelState& committed,
    const solver::NetworkStepSettings& settings);

// Executes one physical macro step spanning one or more 20 ms base cycles.
// Events and controllers are still processed in base-cycle order, and the
// physical state is committed only at end_cycle. Failure rolls the complete
// interval back as one transaction.
[[nodiscard]] solver::NetworkStepResult step_runtime_interval(
    const model::CompiledNetwork& network,
    std::uint64_t begin_cycle,
    std::uint64_t end_cycle,
    CompiledRuntimeProgram& program,
    solver::FiveEquationNetworkStepper& stepper,
    core::ModelState& committed,
    const solver::NetworkStepSettings& settings,
    RuntimeIntervalTiming* timing = nullptr);

}  // namespace pts::runtime
