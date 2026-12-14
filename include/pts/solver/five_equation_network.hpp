#pragma once

#include "pts/core/state.hpp"
#include "pts/physics/basic_heat_wall.hpp"
#include "pts/physics/homogeneous_flow.hpp"
#include "pts/physics/interfacial_heat.hpp"
#include "pts/physics/inventory.hpp"
#include "pts/physics/phase_change.hpp"
#include "pts/runtime/step_contract.hpp"
#include "pts/solver/equation_block.hpp"
#include "pts/solver/klu_linear_solver.hpp"
#include "pts/thermo/phase_state.hpp"

#include <array>
#include <chrono>
#include <cstddef>
#include <cstdint>
#include <memory>
#include <optional>
#include <span>
#include <string>
#include <string_view>
#include <utility>
#include <vector>

namespace pts::solver {

class StaticCondensationSolver;

class PhasePropertyBatchEvaluator;

class EquationBlockValidityEvaluator;

class NetworkEquationAssembly;

enum class NodePhaseConstraint {
    automatic,
    liquid_only,
    vapor_only,
};

struct VolumeNodeModel {
    double volume_m3{};
    double elevation_m{};
    // When present, this node uses its own interphase mass-transfer
    // relaxation instead of the network-wide default closure.
    std::optional<physics::PhaseChangeParameters> phase_change_override;
    // Keeps pipe headers and other deliberately single-phase control volumes
    // on their engineering phase formulation. Automatic preserves the normal
    // phase-appearance and phase-disappearance logic.
    NodePhaseConstraint phase_constraint{NodePhaseConstraint::automatic};
};

struct FlowPathModel {
    FlowConnection connection;
    physics::FlowPathGeometry geometry;
};

struct BasicHeatWallModel {
    std::size_t node_index{};
    physics::BasicHeatWallParameters parameters;
};

struct BasicNetworkModel {
    std::vector<VolumeNodeModel> nodes;
    // Runtime-only phase-property instances aligned with nodes. The compiler
    // resolves these from each node's fluid_system. Empty preserves the legacy
    // default (SEUIF97) for directly constructed unit-test models.
    std::vector<std::shared_ptr<const thermo::PhasePropertyBackend>>
        node_phase_property_backends;
    std::vector<FlowPathModel> flows;
    std::vector<BasicHeatWallModel> heat_walls;
    physics::DriftFluxParameters drift_flux;
    physics::InterfacialHeatParameters interfacial_heat;
    physics::PhaseChangeParameters phase_change;
    // Immutable built-in device definitions. Each block declares its scalar
    // variables, residual rows, inputs, and fixed sparse couplings at compile time.
    std::vector<std::shared_ptr<const EquationBlockDefinition>> equation_blocks;
    // The compiler clears this flag when any equipment property backend owns
    // mutable native state that cannot be shared between worker threads.
    bool equation_block_parallel_evaluation_safe{true};
    // Aligned with equation_blocks when non-empty. An entry identifies the
    // global device-value coordinate of the connected flow used by that
    // equipment's off-design transport correlation.
    std::vector<std::optional<std::size_t>>
        equation_block_characteristic_mass_flow_device_values;
};

enum class PhaseMode {
    two_phase,
    liquid_only,
    vapor_only,
};

struct NetworkStepperRuntimeState {
    std::vector<PhaseMode> phase_modes;
    std::vector<PhaseMode> transition_targets;
    std::vector<std::uint8_t> transition_counts;
    std::uint64_t phase_mode_switch_count{};
};

// Read-only thermodynamic values aligned with the last successfully committed
// node state. The stepper already evaluates these values while assembling the
// nonlinear equations; control and observation layers may reuse this view
// without invoking a property backend again. The spans remain valid until the
// stepper is destroyed and their values advance only after a successful commit.
struct CommittedNodePropertyView {
    std::span<const thermo::PhaseState> vapor;
    std::span<const thermo::PhaseState> liquid;
    std::span<const thermo::SaturationState> saturation;
};

struct StaticCondensationTrialStructure {
    std::size_t full_dimension{};
    std::size_t full_nonzero_count{};
    std::size_t internal_dimension{};
    std::size_t reduced_dimension{};
    std::size_t reduced_nonzero_count{};
};

struct NodeSourceInput {
    double vapor_mass_kg_s{};
    double liquid_mass_kg_s{};
    double vapor_energy_w{};
    double liquid_energy_w{};
};

enum class RealtimeNonlinearPolicy {
    strict,
    guarded_approximate,
};

enum class GuardedApproximationTrigger : std::uint32_t {
    none = 0U,
    soft_deadline = 1U,
    iteration_limit = 2U,
};

struct NetworkStepSettings {
    double outer_step_s{0.02};
    double deadline_s{0.02};
    // When the runtime selects the "continue after a converged overrun"
    // policy, deadline_s becomes an accounting threshold rather than a
    // second solver cutoff. The step still uses the existing bounded Newton,
    // linear-solve, line-search, and substep attempts. Only a converged and
    // physically valid state can be committed; the outer runtime records the
    // overrun and applies its consecutive-overrun limit.
    bool allow_converged_deadline_overrun{false};
    // The physical state stores the committed 20 ms base-cycle index. Normal
    // real-time steps advance by one; accelerated steady-transfer steps may
    // advance by one of the supported speed multipliers.
    std::uint32_t committed_cycle_increment{1U};
    std::array<std::uint32_t, 3> allowed_substeps{1, 2, 4};
    std::size_t allowed_substep_count{3};
    std::uint32_t max_newton_iterations{8};
    std::uint32_t max_linear_solves{56};
    std::uint32_t max_line_search_iterations{16};
    double residual_tolerance{1.0e-7};
    double increment_tolerance{1.0e-8};
    // Optional real-time continuity policy. Strict remains the default. The
    // guarded policy may commit only a fully valid, residual-reducing candidate
    // that satisfies the relaxed limits below before the hard cycle deadline.
    RealtimeNonlinearPolicy realtime_nonlinear_policy{
        RealtimeNonlinearPolicy::strict};
    double nonlinear_soft_deadline_s{0.015};
    double approximate_residual_tolerance{1.0e-6};
    double approximate_increment_tolerance{1.0e-7};
    double approximate_maximum_residual_ratio{0.98};
    double approximate_minimum_damping{0.125};
    double valid_domain_relative_margin{1.0e-8};
    // Updated by the runtime before each cycle after applying consecutive and
    // rolling-window limits. A false value preserves the soft cutoff but
    // prevents another approximate commit.
    bool guarded_approximation_budget_available{true};
    // Experimental nonlinear block predictor. The final accepted state still
    // comes from the coupled Newton/KLU solve; a failed local attempt is
    // discarded before that solve begins.
    bool enable_internal_block_predictor{false};
    std::uint32_t max_internal_block_iterations{3};
    std::uint32_t max_internal_block_line_search_iterations{6};
    // Experimental exact linear elimination of the selected equipment block.
    // The nonlinear residual, time discretization, and acceptance tests remain
    // identical to the monolithic Newton path.
    bool enable_static_condensation{false};
    // Adds steady-clock probes around linear solver stages. This is intended
    // for offline engineering diagnosis and remains disabled in real-time use.
    bool enable_linear_solver_profiling{false};
    // After all bounded substep attempts fail, compare the raw assembled
    // analytic Jacobian at the last Newton candidate with state-variable
    // finite differences. This is intentionally expensive and is only for
    // offline diagnosis; it never runs on a successful cycle.
    bool enable_jacobian_audit_on_failure{false};
};

// Failure of the last attempted nonlinear substep, not a guessed physical
// root cause. The outer StepReport retains deadline/stop/compatibility reasons.
enum class NetworkFailureKind {
    none,
    initial_state_invalid,
    initial_assembly_failed,
    phase_transition_rejected,
    linear_solve_limit_reached,
    linear_solve_failed,
    line_search_exhausted,
    newton_iteration_limit_reached,
    guarded_approximation_rejected,
};

[[nodiscard]] constexpr std::string_view network_failure_kind_id(
    const NetworkFailureKind kind) noexcept {
    switch (kind) {
    case NetworkFailureKind::none: return "NONE";
    case NetworkFailureKind::initial_state_invalid: return "INITIAL_STATE_INVALID";
    case NetworkFailureKind::initial_assembly_failed: return "INITIAL_ASSEMBLY_FAILED";
    case NetworkFailureKind::phase_transition_rejected: return "PHASE_TRANSITION_REJECTED";
    case NetworkFailureKind::linear_solve_limit_reached: return "LINEAR_SOLVE_LIMIT_REACHED";
    case NetworkFailureKind::linear_solve_failed: return "LINEAR_SOLVE_FAILED";
    case NetworkFailureKind::line_search_exhausted: return "LINE_SEARCH_EXHAUSTED";
    case NetworkFailureKind::newton_iteration_limit_reached: return "NEWTON_ITERATION_LIMIT_REACHED";
    case NetworkFailureKind::guarded_approximation_rejected: return "GUARDED_APPROXIMATION_REJECTED";
    }
    return "UNKNOWN";
}

// A rejected Newton trial is normally recoverable. This describes only the
// final rejected trial of an exhausted line search, never a final root cause.
enum class NonlinearTrialRejectionKind {
    none,
    invalid_state,
    assembly_failed,
    nonfinite_residual,
    residual_not_reduced,
};

[[nodiscard]] constexpr std::string_view nonlinear_trial_rejection_kind_id(
    const NonlinearTrialRejectionKind kind) noexcept {
    switch (kind) {
    case NonlinearTrialRejectionKind::none: return "NONE";
    case NonlinearTrialRejectionKind::invalid_state: return "INVALID_STATE";
    case NonlinearTrialRejectionKind::assembly_failed: return "ASSEMBLY_FAILED";
    case NonlinearTrialRejectionKind::nonfinite_residual: return "NONFINITE_RESIDUAL";
    case NonlinearTrialRejectionKind::residual_not_reduced: return "RESIDUAL_NOT_REDUCED";
    }
    return "UNKNOWN";
}

struct NetworkStepResult {
    struct NonlinearIterationRecord {
        std::uint32_t substep_attempt{};
        std::uint32_t iteration{};
        core::ResidualNorms residual_norms{};
        double normalized_increment{};
        double accepted_damping{};
        double best_trial_residual_infinity{};
        bool linear_update_computed{};
        bool accepted_update{};
        bool converged{};
    };

    static constexpr std::size_t maximum_nonlinear_iteration_records = 64U;
    static constexpr std::size_t maximum_profiled_equation_blocks = 64U;

    // Opt-in profiling, intended for offline diagnostics: no allocations in normal
    // execution. Bound diagnostic size even when substeps repeatedly fail.
    struct NonlinearTrialProfile {
        std::uint32_t substep_attempt{};
        std::uint32_t iteration{};
        std::uint32_t trial{};
        double damping{};
        double current_residual{};
        double trial_residual{};
        double full_increment{};
        double dominant_unscaled_residual{};
        std::string outcome;
        std::string dominant_equation;
        std::string largest_increment_variable;
        // Bounded text copied only while offline trial profiling is enabled.
        std::string rejection_detail;
    };
    static constexpr std::size_t maximum_nonlinear_trial_profiles = 256U;
    std::vector<NonlinearTrialProfile> nonlinear_trial_profile;
    bool nonlinear_trial_profile_truncated{};

    runtime::StepReport report;
    // Reset for each substep and cleared after successful convergence/commit,
    // so recovered trials or an earlier failed retry cannot label a good step.
    NetworkFailureKind failure_kind{NetworkFailureKind::none};
    NonlinearTrialRejectionKind last_trial_rejection_kind{
        NonlinearTrialRejectionKind::none};
    std::uint32_t newton_iterations{};
    std::uint32_t linear_solves{};
    std::uint32_t line_search_trials{};
    std::uint32_t substeps{};
    std::uint32_t internal_block_solve_attempts{};
    std::uint32_t internal_block_solve_iterations{};
    std::uint32_t internal_block_solve_accepted_updates{};
    std::uint32_t internal_block_solve_fallbacks{};
    std::uint32_t static_condensation_attempts{};
    std::uint32_t static_condensation_solves{};
    std::uint32_t static_condensation_fallbacks{};
    std::uint64_t full_klu_refactorization_ns{};
    std::uint64_t full_klu_solve_ns{};
    KluPivotUpdateStatistics klu_pivot_updates;
    std::uint64_t static_condensation_internal_factorization_ns{};
    std::uint64_t static_condensation_schur_assembly_ns{};
    std::uint64_t static_condensation_reduced_refactorization_ns{};
    std::uint64_t static_condensation_reduced_solve_ns{};
    std::uint64_t static_condensation_internal_recovery_ns{};
    // Offline phase timing uses the same opt-in switch as the linear-solver
    // probes. It identifies equation-assembly hot spots without adding clocks
    // to the normal real-time execution path.
    std::uint64_t assembly_calls{};
    std::uint64_t total_assembly_ns{};
    std::uint64_t candidate_validity_checks{};
    std::uint64_t candidate_validity_ns{};
    std::uint64_t numeric_reset_ns{};
    std::uint64_t property_batch_evaluation_ns{};
    std::uint64_t node_equation_assembly_ns{};
    std::uint64_t flow_equation_assembly_ns{};
    std::uint64_t device_equation_assembly_ns{};
    std::uint64_t device_equation_merge_ns{};
    std::uint64_t device_active_equation_assembly_ns{};
    std::uint64_t final_equation_assembly_ns{};
    std::array<
        std::uint64_t,
        maximum_profiled_equation_blocks> device_block_assembly_ns{};
    std::array<
        std::uint64_t,
        maximum_profiled_equation_blocks> device_block_active_equation_ns{};
    std::array<
        std::uint64_t,
        maximum_profiled_equation_blocks> device_block_validity_checks{};
    std::array<
        std::uint64_t,
        maximum_profiled_equation_blocks> device_block_validity_ns{};
    bool device_block_profile_truncated{};
    bool approximate_committed{};
    bool guarded_approximation_attempted{};
    bool guarded_approximation_rejected{};
    bool guarded_approximation_limit_reached{};
    bool nonlinear_soft_deadline_reached{};
    GuardedApproximationTrigger guarded_approximation_trigger{
        GuardedApproximationTrigger::none};
    double accepted_normalized_increment{};
    double residual_ratio_before_approximate_commit{};
    std::uint32_t numerical_boundary_projection_count{};
    std::array<
        NonlinearIterationRecord,
        maximum_nonlinear_iteration_records> nonlinear_iteration_history{};
    std::size_t nonlinear_iteration_history_count{};
    std::uint32_t nonlinear_substep_attempts{};
    bool nonlinear_iteration_history_truncated{};
    // Standard finite-volume material Courant numbers use one half of the sum
    // of absolute incident phase mass flows divided by the phase inventory.
    // The explicit gross-exchange fields retain the former diagnostic exactly:
    // inventory_gross_exchange = 2 * material_courant.
    double maximum_outer_vapor_material_courant{};
    double maximum_outer_liquid_material_courant{};
    double maximum_substep_vapor_material_courant{};
    double maximum_substep_liquid_material_courant{};
    double maximum_outer_vapor_inventory_gross_exchange{};
    double maximum_outer_liquid_inventory_gross_exchange{};
    double maximum_substep_vapor_inventory_gross_exchange{};
    double maximum_substep_liquid_inventory_gross_exchange{};
    // Source numbers sum the magnitudes of external and interphase mass-source
    // contributions. Depletion numbers add outgoing face flow and only the
    // source contributions that remove the phase. Both use phase inventory as
    // the denominator and therefore also expose phase-appearance stiffness.
    double maximum_outer_vapor_phase_source_number{};
    double maximum_outer_liquid_phase_source_number{};
    double maximum_substep_vapor_phase_source_number{};
    double maximum_substep_liquid_phase_source_number{};
    double maximum_outer_vapor_phase_depletion_number{};
    double maximum_outer_liquid_phase_depletion_number{};
    double maximum_substep_vapor_phase_depletion_number{};
    double maximum_substep_liquid_phase_depletion_number{};
};

// Offline consistent-initial-condition calculation. The nonlinear residual is
// evaluated with candidate == previous, so every storage and fluid-inertia term
// is exactly zero. A finite pseudo-time term remains in the Jacobian only to
// regularize closed loops with a conservation null space. This is NOT an exact
// constraint on the original total mass/energy: nonlinear pseudo-time updates
// can drift. Global inventory and control-equilibrium acceptance are separate
// responsibilities; callers must not infer either from `converged` alone.
struct SteadyStateInitializationSettings {
    double initial_pseudo_step_s{1.0};
    double maximum_pseudo_step_s{1.0e8};
    double pseudo_step_growth{10.0};
    double preconditioning_duration_s{0.0};
    std::uint32_t max_iterations{120};
    std::uint32_t max_linear_solves{2000};
    std::uint32_t max_line_search_iterations{16};
    double residual_tolerance{1.0e-8};
};

struct SteadyStateInitializationResult {
    bool converged{};
    core::ResidualNorms residual_norms;
    std::uint32_t iterations{};
    std::uint32_t linear_solves{};
    std::uint32_t line_search_trials{};
    double final_pseudo_step_s{};
    std::size_t largest_scaled_residual_row{};
    double largest_unscaled_residual{};
    std::string reason;
};

// Offline diagnostics/initialization only. No Newton iteration or time advance.
// Scales are returned separately so a coupled solve can freeze its normalization.
struct SteadyEquationEvaluation {
    std::vector<double> residual;
    std::vector<double> row_scales;
    std::vector<double> column_scales;
};

// Optional execution limits supplied by the runtime. A zero lane limit keeps
// the solver's model-size policy. Worker masks are group-0 logical-processor
// masks; lane zero always remains the calling coordination thread.
struct SolverParallelExecutionConfig {
    std::size_t maximum_lanes{};
    std::vector<std::uint64_t> worker_affinity_masks;
};

class FiveEquationNetworkStepper {
public:
    explicit FiveEquationNetworkStepper(
        BasicNetworkModel model,
        SolverParallelExecutionConfig parallel_execution = {});
    ~FiveEquationNetworkStepper();

    FiveEquationNetworkStepper(const FiveEquationNetworkStepper&) = delete;
    FiveEquationNetworkStepper& operator=(const FiveEquationNetworkStepper&) = delete;

    // Configures one eligible equipment block for the static-condensation
    // engineering trial. Call after construction and before prepare(); the
    // default stepper does not allocate or factor a reduced system.
    void configure_static_condensation_trial();
    [[nodiscard]] std::optional<StaticCondensationTrialStructure>
    static_condensation_trial_structure() const noexcept;

    // Performs all model-sized allocations and the initial KLU numeric factorization.
    void prepare(const core::ModelState& initial, double nominal_step_s);
    // Startup only: publish engineering observations after time-zero scenario
    // inputs have been installed. Does not advance or solve the physical state.
    void refresh_initial_observations();

    [[nodiscard]] NetworkStepResult step(
        core::ModelState& committed,
        const NetworkStepSettings& settings);

    // Solves the exact zero-time-derivative residual without advancing the
    // committed cycle. Call after prepare(); prescribed boundaries and latched
    // equipment inputs are honored exactly as they are for a runtime step.
    [[nodiscard]] SteadyStateInitializationResult initialize_steady_state(
        core::ModelState& state,
        const SteadyStateInitializationSettings& settings = {});

    [[nodiscard]] SteadyEquationEvaluation evaluate_steady_equations(
        const core::ModelState& state);

    // Inputs are latched by the caller before an outer cycle and remain constant
    // throughout all Newton iterations and finite substep attempts for that cycle.
    void set_node_source(std::size_t node, NodeSourceInput source);
    // Positive power heats the wall from an external source. The value is latched
    // for the complete outer cycle and coupled implicitly to the fluid equations.
    void set_wall_heat_source(std::size_t wall, double power_w);
    // Prescribed boundary values replace all four node conservation rows with
    // Dirichlet constraints for the duration of the next and subsequent steps.
    // Declare the fixed boundary structure before prepare() so the one-time
    // numeric factorization includes those rows. Target values may subsequently
    // be updated outside the timed solve and remain unchanged through every
    // bounded substep attempt.
    void set_node_state_boundary(std::size_t node, core::NodeState target);
    // Replaces one flow momentum row with an exact mass-flow constraint. An
    // active flow boundary follows the same pre-prepare declaration rule.
    void set_flow_mass_boundary(std::size_t flow, double mass_flow_kg_s);
    void clear_boundary_conditions() noexcept;
    // Updates a compiled flow path's numeric local-loss coefficient without
    // changing its equation count or sparse pattern. Latch this input outside
    // step(); the value remains fixed through all bounded substep attempts.
    void set_flow_local_loss_coefficient(
        std::size_t flow,
        double local_loss_coefficient);
    // Sets one latched input of a compiled device block. Inputs may be changed
    // after prepare() and outside step(); they stay fixed through all Newton and
    // bounded-substep attempts of the next outer cycle.
    void set_equation_block_input(
        std::size_t block,
        std::size_t input,
        double value);
    // Positive rate transfers liquid to vapor; negative rate transfers vapor to
    // liquid. Mass and interface-enthalpy energy are assembled as exact pairs.
    void set_node_phase_transfer(std::size_t node, double mass_rate_kg_s);
    void clear_node_sources() noexcept;
    void request_vapor_appearance(std::size_t node, bool requested = true);
    void request_liquid_appearance(std::size_t node, bool requested = true);
    // Device/separator models may explicitly confirm that a phase inventory has
    // been depleted; the same two-candidate, outer-commit protocol still applies.
    void confirm_vapor_depleted(std::size_t node, bool confirmed = true);
    void confirm_liquid_depleted(std::size_t node, bool confirmed = true);
    void clear_phase_appearance_requests() noexcept;

    [[nodiscard]] const DofLayout& layout() const noexcept { return layout_; }
    [[nodiscard]] std::size_t equation_block_count() const noexcept {
        return equation_blocks_.size();
    }
    [[nodiscard]] const EquationBlockDescriptor& equation_block_descriptor(
        std::size_t block) const {
        return equation_blocks_.at(block)->descriptor();
    }
    [[nodiscard]] std::size_t property_evaluation_lane_count() const noexcept;
    [[nodiscard]] std::size_t device_validation_lane_count() const noexcept;
    [[nodiscard]] std::size_t device_assembly_lane_count() const noexcept;
    [[nodiscard]] std::span<const PhaseMode> phase_modes() const noexcept {
        return committed_phase_modes_;
    }
    [[nodiscard]] std::span<const double> equation_block_inputs() const noexcept {
        return equation_block_inputs_;
    }
    [[nodiscard]] CommittedNodePropertyView
    committed_node_properties() const;
    [[nodiscard]] std::span<const CommittedFlowObservation>
    committed_flow_observations() const;
    [[nodiscard]] const CommittedFlowObservation*
    committed_equation_block_flow_observation(std::size_t block) const;
    [[nodiscard]] std::span<const double>
    committed_equation_block_engineering_measurements(std::size_t block) const;
    [[nodiscard]] std::span<const ThermalObservation>
    committed_thermal_observations() const noexcept {
        return committed_thermal_observations_;
    }
    [[nodiscard]] std::uint64_t phase_mode_switch_count() const noexcept {
        return phase_mode_switch_count_;
    }
    [[nodiscard]] const std::string& last_failure_detail() const noexcept {
        return last_failure_detail_;
    }
    // Snapshot/restore is only valid at an outer-cycle commit boundary. External
    // sources and prescribed boundaries remain caller-owned inputs and must be
    // reconstructed before the next step.
    [[nodiscard]] NetworkStepperRuntimeState runtime_state() const;
    void restore_runtime_state(const NetworkStepperRuntimeState& state);

private:
    friend class NetworkEquationAssembly;

    [[nodiscard]] const thermo::PhasePropertyBackend& phase_properties(
        std::size_t node) const noexcept {
        return *node_phase_property_backends_[node];
    }
    void validate_state_shape(const core::ModelState& state) const;
    void commit_flow_observations(const core::ModelState& state) noexcept;
    void prepare_previous(const core::ModelState& previous, double step_s);
    void evaluate_node_properties(const core::ModelState& candidate);
    void assemble(
        const core::ModelState& previous,
        const core::ModelState& candidate,
        double step_s,
        NetworkStepResult* profiling_result = nullptr);
    void assemble_node_sources(const core::ModelState& candidate);
    void apply_active_phase_equations(const core::ModelState& candidate, double step_s);
    void apply_boundary_equations(const core::ModelState& candidate);
    void update_phase_transition_candidates(const core::ModelState& candidate);
    // Confirmed changes apply to the next interval's private initial state,
    // never to a solved endpoint after its coupled algebraics have converged.
    [[nodiscard]] bool apply_pending_phase_transitions(
        core::ModelState& state, double step_s, bool& changed);
    [[nodiscard]] bool project_node_to_phase_mode(
        std::size_t node,
        core::NodeState& state,
        PhaseMode target_mode,
        double appearance_fraction = 1.0e-6) const;
    [[nodiscard]] core::ResidualNorms residual_norms() const;
    void scale_linear_system();
    void apply_steady_state_storage_regularization(double step_s);
    [[nodiscard]] bool state_is_valid(const core::ModelState& state) const noexcept;
    [[nodiscard]] bool step_candidate_is_valid(
        const core::ModelState& previous,
        const core::ModelState& candidate,
        double step_s,
        NetworkStepResult* profiling_result = nullptr) const noexcept;
    [[nodiscard]] std::uint32_t project_small_validity_overshoots(
        core::ModelState& candidate,
        double relative_margin) const noexcept;
    void apply_internal_block_predictors(
        const core::ModelState& previous,
        core::ModelState& candidate,
        const NetworkStepSettings& settings,
        double step_s,
        NetworkStepResult& result);
    [[nodiscard]] bool advance_substep(
        const core::ModelState& previous,
        core::ModelState& candidate,
        const NetworkStepSettings& settings,
        double step_s,
        std::chrono::steady_clock::time_point nonlinear_soft_deadline,
        bool allow_guarded_approximation,
        NetworkStepResult& result,
        std::span<const std::pair<std::size_t, core::NodeState>> appearance_guesses = {});
    void accumulate_phase_transport_diagnostics(
        const core::ModelState& state,
        double outer_step_s,
        double substep_s,
        NetworkStepResult& result);
    void append_jacobian_audit(
        const core::ModelState& previous,
        const core::ModelState& candidate,
        double step_s);

    SolverParallelExecutionConfig parallel_execution_;
    BasicNetworkModel model_;
    DofLayout layout_;
    std::vector<FlowConnection> connections_;
    SparseSystem system_;
    std::unique_ptr<NetworkEquationAssembly> equation_assembly_;
    KluLinearSolver linear_solver_;
    std::unique_ptr<StaticCondensationSolver> static_condensation_solver_;
    bool static_condensation_available_{};
    std::vector<std::shared_ptr<const thermo::PhasePropertyBackend>>
        node_phase_property_backends_;
    std::unique_ptr<PhasePropertyBatchEvaluator> property_batch_;
    std::unique_ptr<EquationBlockValidityEvaluator>
        equation_block_validity_;
    std::vector<physics::NodeInventoryStencil> inventory_stencils_;
    std::vector<physics::NodePressureWorkStencil> pressure_work_stencils_;
    std::vector<physics::NodeInterfacialHeatStencil> interfacial_heat_stencils_;
    std::vector<physics::NodePhaseChangeStencil> phase_change_stencils_;
    std::vector<physics::HomogeneousFlowStencil> flow_stencils_;
    std::vector<physics::BasicHeatWallStencil> heat_wall_stencils_;
    std::vector<EquationBlockLocation> equation_block_locations_;
    std::vector<std::unique_ptr<CompiledEquationBlock>> equation_blocks_;
    std::vector<std::size_t> equation_block_input_offsets_;
    std::vector<double> equation_block_inputs_;
    // Transitional aliases into NetworkEquationAssembly's preallocated
    // workspace. They preserve the existing nonlinear diagnostics while the
    // remaining solver stages are separated from the stepper.
    std::vector<double>& active_flow_local_loss_coefficients_;
    std::vector<physics::HomogeneousFlowEvaluation>& latest_flow_evaluations_;
    std::vector<CommittedFlowObservation> committed_flow_observations_;
    std::vector<ThermalObservation> pending_thermal_observations_;
    std::vector<ThermalObservation> committed_thermal_observations_;
    std::vector<thermo::PhaseState>& vapor_properties_;
    std::vector<thermo::PhaseState>& liquid_properties_;
    std::vector<thermo::PhaseState> reference_vapor_properties_;
    std::vector<thermo::PhaseState> reference_liquid_properties_;
    std::vector<thermo::SaturationState>& saturation_properties_;
    std::vector<thermo::PhaseState> committed_vapor_properties_;
    std::vector<thermo::PhaseState> committed_liquid_properties_;
    std::vector<thermo::SaturationState> committed_saturation_properties_;
    std::vector<std::array<double, 4>>& previous_inventories_;
    std::vector<double> row_scales_;
    std::vector<double> column_scales_;
    std::vector<double> correction_;
    std::vector<double> internal_block_matrix_;
    std::vector<double> internal_block_right_hand_side_;
    std::vector<double> internal_block_baseline_values_;
    std::size_t maximum_internal_block_size_{};
    std::vector<double> vapor_incident_mass_flow_kg_s_;
    std::vector<double> liquid_incident_mass_flow_kg_s_;
    std::vector<double> vapor_outgoing_mass_flow_kg_s_;
    std::vector<double> liquid_outgoing_mass_flow_kg_s_;
    std::vector<NodeSourceInput> node_sources_;
    std::vector<double> wall_heat_sources_w_;
    std::vector<double> node_phase_transfer_rates_;
    std::vector<core::NodeState> node_boundary_targets_;
    std::vector<bool> node_boundary_active_;
    std::vector<double> flow_boundary_targets_;
    std::vector<bool> flow_boundary_active_;
    std::vector<bool> vapor_appearance_requests_;
    std::vector<bool> liquid_appearance_requests_;
    // Recomputed from the unmodified assembled phase balance each iteration.
    std::vector<bool> vapor_transport_appearance_;
    std::vector<bool> liquid_transport_appearance_;
    std::vector<std::array<std::vector<std::array<std::size_t, 2>>, 4>>
        phase_conservation_slots_;
    std::vector<bool> vapor_depleted_confirmations_;
    std::vector<bool> liquid_depleted_confirmations_;
    std::vector<PhaseMode> committed_phase_modes_;
    std::vector<PhaseMode> attempt_phase_modes_;
    std::vector<PhaseMode> committed_transition_targets_;
    std::vector<PhaseMode> attempt_transition_targets_;
    std::vector<std::uint8_t> committed_transition_counts_;
    std::vector<std::uint8_t> attempt_transition_counts_;
    std::uint64_t phase_mode_switch_count_{};
    core::ModelState substep_previous_;
    core::ModelState candidate_;
    core::ModelState trial_;
    bool prepared_{};
    bool initial_observation_window_{true};
    double initial_observation_step_s_{};
    bool stopped_{};
    std::string last_failure_detail_;
};

}  // namespace pts::solver
