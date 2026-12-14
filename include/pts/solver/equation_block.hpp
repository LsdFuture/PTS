#pragma once

#include "pts/core/state.hpp"
#include "pts/physics/homogeneous_flow.hpp"
#include "pts/solver/assembly.hpp"

#include <cstddef>
#include <array>
#include <memory>
#include <optional>
#include <span>
#include <string>
#include <string_view>
#include <vector>

namespace pts::solver {

// Energy rates are time averages over accepted substeps; transport quantities
// describe the final accepted substep. interval_s==0 means no transient sample.
struct ThermalObservation {
    std::size_t block_index{};
    double interval_s{};
    double heat_to_fluid_w{};
    double structure_storage_rate_w{};
    double balance_residual_w{};
    double characteristic_mass_flow_kg_s{};
    double conductance_multiplier{1.0};
    double conductance_w_k{};
    double reynolds_number{};
    double prandtl_number{};
    double nusselt_number{};
    // Directed from->to heat of a finite thermal connection, averaged over
    // the same accepted substeps as equipment storage and heat-to-fluid rates.
    double connection_heat_flow_w{};
};

enum class EquationVariableKind {
    differential,
    algebraic,
};

enum class PhysicalPortKind {
    two_phase_fluid,
    thermal,
    shaft,
    // Common contract for single-phase compressible equipment. It remains
    // distinct from the four-across/four-through water-steam port so gas and
    // supercritical devices cannot be connected through a merely compatible
    // dimension.
    single_phase_compressible_fluid,
};

[[nodiscard]] constexpr std::string_view physical_port_kind_id(
    const PhysicalPortKind kind) noexcept {
    switch (kind) {
    case PhysicalPortKind::two_phase_fluid:
        return "two_phase_fluid";
    case PhysicalPortKind::single_phase_compressible_fluid:
        return "single_phase_compressible_fluid";
    case PhysicalPortKind::thermal:
        return "thermal";
    case PhysicalPortKind::shaft:
        return "shaft";
    }
    return "unknown";
}

// Fluid-port coordinate ordering is part of the solver ABI. A connection uses
// the across coordinates to read the endpoint state and contributes its
// through quantities to the corresponding conservation rows.
enum class FluidPortAcrossQuantity {
    pressure,
    void_fraction,
    vapor_specific_enthalpy,
    liquid_specific_enthalpy,
    specific_enthalpy,
};

enum class FluidPortThroughQuantity {
    vapor_mass_flow,
    liquid_mass_flow,
    vapor_enthalpy_flow,
    liquid_enthalpy_flow,
    total_mass_flow,
    total_enthalpy_flow,
};

[[nodiscard]] constexpr std::string_view fluid_port_across_quantity_id(
    const FluidPortAcrossQuantity quantity) noexcept {
    switch (quantity) {
    case FluidPortAcrossQuantity::pressure:
        return "pressure";
    case FluidPortAcrossQuantity::void_fraction:
        return "void_fraction";
    case FluidPortAcrossQuantity::vapor_specific_enthalpy:
        return "vapor_specific_enthalpy";
    case FluidPortAcrossQuantity::liquid_specific_enthalpy:
        return "liquid_specific_enthalpy";
    case FluidPortAcrossQuantity::specific_enthalpy:
        return "specific_enthalpy";
    }
    return "unknown";
}

[[nodiscard]] constexpr std::string_view fluid_port_across_quantity_si_unit(
    const FluidPortAcrossQuantity quantity) noexcept {
    switch (quantity) {
    case FluidPortAcrossQuantity::pressure:
        return "Pa";
    case FluidPortAcrossQuantity::void_fraction:
        return "1";
    case FluidPortAcrossQuantity::vapor_specific_enthalpy:
    case FluidPortAcrossQuantity::liquid_specific_enthalpy:
    case FluidPortAcrossQuantity::specific_enthalpy:
        return "J/kg";
    }
    return "1";
}

[[nodiscard]] constexpr std::string_view fluid_port_through_quantity_id(
    const FluidPortThroughQuantity quantity) noexcept {
    switch (quantity) {
    case FluidPortThroughQuantity::vapor_mass_flow:
        return "vapor_mass_flow";
    case FluidPortThroughQuantity::liquid_mass_flow:
        return "liquid_mass_flow";
    case FluidPortThroughQuantity::vapor_enthalpy_flow:
        return "vapor_enthalpy_flow";
    case FluidPortThroughQuantity::liquid_enthalpy_flow:
        return "liquid_enthalpy_flow";
    case FluidPortThroughQuantity::total_mass_flow:
        return "total_mass_flow";
    case FluidPortThroughQuantity::total_enthalpy_flow:
        return "total_enthalpy_flow";
    }
    return "unknown";
}

[[nodiscard]] constexpr std::string_view fluid_port_through_quantity_si_unit(
    const FluidPortThroughQuantity quantity) noexcept {
    switch (quantity) {
    case FluidPortThroughQuantity::vapor_mass_flow:
    case FluidPortThroughQuantity::liquid_mass_flow:
    case FluidPortThroughQuantity::total_mass_flow:
        return "kg/s";
    case FluidPortThroughQuantity::vapor_enthalpy_flow:
    case FluidPortThroughQuantity::liquid_enthalpy_flow:
    case FluidPortThroughQuantity::total_enthalpy_flow:
        return "W";
    }
    return "1";
}

enum class ThermalAcrossModel {
    explicit_temperature,
    vapor_temperature_ph,
    liquid_temperature_ph,
    // Engineering wall temperature for a lumped two-phase control volume.
    // Coordinates are [p, alpha, h_g, h_l]; the connection distributes its
    // total heat flow to the vapor and liquid energy balances by alpha and
    // (1-alpha), respectively.
    two_phase_volume_weighted_temperature_ph,
};

// A medium identifier is part of the physical-port contract. Only
// `water_steam`, fixed-composition `helium_xenon_mixture`, and
// `carbon_dioxide` have executable property paths. Carbon dioxide requires the
// locked CoolProp runtime to be available when its fluid system is compiled or
// restored.
enum class FluidMedium {
    unspecified,
    water_steam,
    carbon_dioxide,
    helium_xenon_mixture,
};

enum class FluidPhaseCapability : unsigned char {
    none = 0U,
    liquid = 1U,
    vapor = 2U,
    liquid_vapor = 3U,
    gas = 4U,
    supercritical = 8U,
    gas_supercritical = 12U,
};

[[nodiscard]] constexpr std::string_view fluid_medium_id(
    const FluidMedium medium) noexcept {
    switch (medium) {
    case FluidMedium::water_steam:
        return "water_steam";
    case FluidMedium::carbon_dioxide:
        return "carbon_dioxide";
    case FluidMedium::helium_xenon_mixture:
        return "helium_xenon_mixture";
    case FluidMedium::unspecified:
        return "unspecified";
    }
    return "unspecified";
}

[[nodiscard]] constexpr std::string_view fluid_phase_capability_id(
    const FluidPhaseCapability capability) noexcept {
    switch (capability) {
    case FluidPhaseCapability::liquid:
        return "liquid";
    case FluidPhaseCapability::vapor:
        return "vapor";
    case FluidPhaseCapability::liquid_vapor:
        return "liquid_vapor";
    case FluidPhaseCapability::gas:
        return "gas";
    case FluidPhaseCapability::supercritical:
        return "supercritical";
    case FluidPhaseCapability::gas_supercritical:
        return "gas_supercritical";
    case FluidPhaseCapability::none:
        return "none";
    }
    return "none";
}

[[nodiscard]] constexpr bool fluid_phase_is_supported(
    const FluidPhaseCapability capability,
    const FluidPhaseCapability required) noexcept {
    const auto available = static_cast<unsigned char>(capability);
    const auto requested = static_cast<unsigned char>(required);
    return requested != 0U && (available & requested) == requested;
}

[[nodiscard]] constexpr bool fluid_ports_are_compatible(
    const FluidMedium left_medium,
    const FluidPhaseCapability left_phases,
    const FluidMedium right_medium,
    const FluidPhaseCapability right_phases) noexcept {
    return left_medium != FluidMedium::unspecified &&
        left_medium == right_medium &&
        (static_cast<unsigned char>(left_phases) &
         static_cast<unsigned char>(right_phases)) != 0U;
}

struct EquationBlockVariableDefinition {
    std::string id;
    EquationVariableKind kind{EquationVariableKind::algebraic};
    double nominal_scale{1.0};
    double minimum{};
    double maximum{};
    bool snapshot_required{true};
    std::string unit{"1"};
    // Some differential storage coordinates (for example a specified vessel
    // level) have no unique value in the steady equations. During steady-state
    // initialization this identifies the local storage equation whose Jacobian
    // retains a finite pseudo-time diagonal. The physical residual is unchanged.
    std::optional<std::size_t> steady_state_storage_equation;
};

struct EquationBlockInputDefinition {
    std::string id;
    double nominal_scale{1.0};
    double minimum{};
    double maximum{};
    // Value used when the runtime scenario does not connect an operation,
    // time law, or controller to this input.  Fixed neutral inputs therefore
    // belong to the device contract instead of being represented as fake
    // operator inputs in every scenario file.
    double default_value{};
    std::string unit{"1"};
};

// Read-only quantities derived from a committed equipment state for runtime
// control and supervision. They do not add solver coordinates or residual rows.
// Examples include indicated vessel level and other engineering measurements
// that are calculated from several equation-block variables.
struct EquationBlockControlMeasurementDefinition {
    std::string id;
    double minimum{};
    double maximum{};
    std::string unit{"1"};
};

// Supervision-only observations produced by assembly. Unlike control sensors,
// these are read from the accepted-cycle cache without evaluating properties.
struct EquationBlockEngineeringMeasurementDefinition {
    std::string id;
    std::string unit{"1"};
};

template<std::size_t Count>
struct CommittedEngineeringMeasurements {
    std::array<double, Count> latest{};
    std::array<double, Count> committed{};
    void commit() noexcept { committed = latest; }
};

// Across quantities map to local variables; through quantities map to the
// local residual rows that receive equal-and-opposite connection contributions.
struct EquationBlockPortDefinition {
    std::string id;
    PhysicalPortKind kind{PhysicalPortKind::shaft};
    std::vector<std::size_t> across_variable_indices;
    std::vector<std::size_t> through_equation_indices;
    double elevation_m{};
    FluidMedium fluid_medium{FluidMedium::unspecified};
    FluidPhaseCapability fluid_phase_capability{FluidPhaseCapability::none};
    ThermalAcrossModel thermal_across_model{
        ThermalAcrossModel::explicit_temperature};
};

struct FluidPortContract {
    PhysicalPortKind kind{PhysicalPortKind::two_phase_fluid};
    std::string_view state_basis;
    std::span<const FluidPortAcrossQuantity> across_quantities;
    std::span<const FluidPortThroughQuantity> through_quantities;
    FluidPhaseCapability allowed_phase_capability{
        FluidPhaseCapability::none};
};

// Returns nullptr for non-fluid port kinds.
[[nodiscard]] const FluidPortContract* fluid_port_contract(
    PhysicalPortKind kind) noexcept;
[[nodiscard]] bool physical_port_dimensions_are_valid(
    const EquationBlockPortDefinition& port) noexcept;
[[nodiscard]] bool physical_port_fluid_metadata_are_valid(
    const EquationBlockPortDefinition& port) noexcept;
[[nodiscard]] bool fluid_port_definitions_are_compatible(
    const EquationBlockPortDefinition& left,
    const EquationBlockPortDefinition& right) noexcept;

// A square subset that may be solved inside the equipment block while the
// external port state is held fixed. The declaration is compile-time metadata:
// it does not by itself change the runtime solution strategy.
struct EquationBlockInternalSolvePartition {
    std::vector<std::size_t> variable_indices;
    std::vector<std::size_t> equation_indices;
    // First implementation scope: only explicitly selected equipment may use
    // the experimental Schur-complement runtime path.
    bool static_condensation_trial_enabled{false};
};

struct EquationBlockDescriptor {
    std::string type_id;
    std::vector<EquationBlockVariableDefinition> variables;
    std::size_t equation_count{};
    std::vector<EquationBlockInputDefinition> inputs;
    std::vector<EquationBlockPortDefinition> ports;
    // Equation order is independent of variable order. An empty vector keeps
    // generic diagnostics; otherwise it must name every residual row.
    std::vector<std::string> equation_ids;
    std::optional<EquationBlockInternalSolvePartition>
        internal_solve_partition;
    std::vector<EquationBlockControlMeasurementDefinition>
        control_measurements;
    std::vector<EquationBlockEngineeringMeasurementDefinition>
        engineering_measurements;
};

struct EquationBlockLocation {
    std::size_t block_index{};
    std::size_t device_value_begin{};
    std::size_t global_variable_begin{};
    std::size_t global_equation_begin{};
};

struct EquationBlockAssemblyContext {
    double step_s{};
    const core::ModelState& previous;
    const core::ModelState& candidate;
    std::span<const double> inputs;
    std::span<const physics::HomogeneousFlowEvaluation> flow_evaluations;
    std::span<const thermo::PhaseState> node_vapor_properties;
    std::span<const thermo::PhaseState> node_liquid_properties;
    std::span<const thermo::SaturationState> node_saturation_properties;
    // Optional characteristic through-flow from a connected fluid path. It is
    // taken from the last committed outer-cycle state so equipment can apply
    // off-design transport correlations without adding cross-block Jacobian
    // entries to the real-time Newton system.
    std::optional<double> characteristic_mass_flow_kg_s;
};

// Read-only engineering observation captured from the last nonlinear assembly
// that was accepted at an outer-cycle commit boundary.  It deliberately stores
// only values already produced by the residual kernel; runtime control must not
// trigger an extra property evaluation.
enum class CommittedFlowObservationKind {
    none,
    homogeneous_two_phase,
    single_phase_compressible,
};

struct CommittedFlowObservation {
    CommittedFlowObservationKind kind{CommittedFlowObservationKind::none};
    double total_mass_flow_kg_s{};
    double vapor_mass_flow_kg_s{};
    double liquid_mass_flow_kg_s{};
    double vapor_enthalpy_flow_w{};
    double liquid_enthalpy_flow_w{};
    double mass_flux_kg_m2_s{};
    double mixture_volumetric_flux_m_s{};
    double vapor_velocity_m_s{};
    double liquid_velocity_m_s{};
    double mixture_density_kg_m3{};
    double mixture_dynamic_viscosity_pa_s{};
    double reynolds_number{};
    double darcy_friction_factor{};
    double pressure_loss_pa{};
    double gravity_pressure_pa{};
    double distribution_parameter{};
    double drift_velocity_m_s{};
    double from_pressure_pa{};
    double to_pressure_pa{};
    double upwind_specific_enthalpy_j_kg{};
    double enthalpy_flow_w{};
    double resistance_pressure_loss_pa{};
    double valve_pressure_loss_pa{};
    double inertia_pressure_pa{};
    double modeled_pressure_difference_pa{};
    double momentum_balance_residual_pa{};
};

[[nodiscard]] inline CommittedFlowObservation
make_committed_homogeneous_flow_observation(
    const physics::HomogeneousFlowEvaluation& value,
    const double total_mass_flow_kg_s,
    const double from_pressure_pa,
    const double to_pressure_pa) noexcept {
    return {
        .kind = CommittedFlowObservationKind::homogeneous_two_phase,
        .total_mass_flow_kg_s = total_mass_flow_kg_s,
        .vapor_mass_flow_kg_s = value.vapor_mass_flow_kg_s,
        .liquid_mass_flow_kg_s = value.liquid_mass_flow_kg_s,
        .vapor_enthalpy_flow_w = value.vapor_enthalpy_flow_w,
        .liquid_enthalpy_flow_w = value.liquid_enthalpy_flow_w,
        .mass_flux_kg_m2_s = value.mass_flux_kg_m2_s,
        .mixture_volumetric_flux_m_s = value.mixture_volumetric_flux_m_s,
        .vapor_velocity_m_s = value.vapor_velocity_m_s,
        .liquid_velocity_m_s = value.liquid_velocity_m_s,
        .mixture_density_kg_m3 = value.mixture_density_kg_m3,
        .mixture_dynamic_viscosity_pa_s = value.mixture_dynamic_viscosity_pa_s,
        .reynolds_number = value.reynolds_number,
        .darcy_friction_factor = value.darcy_friction_factor,
        .pressure_loss_pa = value.pressure_loss_pa,
        .gravity_pressure_pa = value.gravity_pressure_pa,
        .distribution_parameter = value.distribution_parameter,
        .drift_velocity_m_s = value.drift_velocity_m_s,
        .from_pressure_pa = from_pressure_pa,
        .to_pressure_pa = to_pressure_pa,
        .enthalpy_flow_w =
            value.vapor_enthalpy_flow_w + value.liquid_enthalpy_flow_w,
        .resistance_pressure_loss_pa = value.pressure_loss_pa,
        .inertia_pressure_pa = value.inertia_pressure_pa,
        .modeled_pressure_difference_pa = value.pressure_loss_pa +
            value.gravity_pressure_pa + value.inertia_pressure_pa,
        .momentum_balance_residual_pa = value.momentum_residual_pa,
    };
}

// A compiled block owns only immutable index/slot mappings. Candidate values live
// in the global ModelState so all network and device states share one transaction.
class CompiledEquationBlock {
public:
    virtual ~CompiledEquationBlock() = default;

    [[nodiscard]] virtual const EquationBlockDescriptor& descriptor() const noexcept = 0;
    [[nodiscard]] virtual EquationBlockLocation location() const noexcept = 0;

    virtual void initialize_inputs(
        const core::ModelState& initial,
        std::span<double> inputs) const = 0;
    [[nodiscard]] virtual bool input_is_valid(
        std::size_t input,
        double value) const noexcept = 0;
    virtual void update_scales(
        const core::ModelState& previous,
        double step_s,
        std::span<double> row_scales,
        std::span<double> column_scales) const = 0;
    // Supplies an exact or inexpensive initial estimate for local coordinates
    // before the coupled Newton iteration starts. The default keeps the last
    // committed value. A block may only change its own device coordinates.
    // This is especially useful for one-way actuator equations whose new state
    // can be solved independently while their output still affects the network.
    virtual void predict_step_candidate(
        const core::ModelState& previous,
        core::ModelState& candidate,
        double step_s,
        std::span<const double> inputs) const {
        static_cast<void>(previous);
        static_cast<void>(candidate);
        static_cast<void>(step_s);
        static_cast<void>(inputs);
    }
    virtual void accumulate_flow_local_loss(
        const core::ModelState& candidate,
        std::span<double> local_loss_coefficients) const = 0;
    virtual void assemble(
        const EquationBlockAssemblyContext& context,
        SparseSystem& system) const = 0;
    // Applied in a second pass after every equipment and connection block has
    // assembled. Phase-dependent equipment can replace inactive conservation
    // rows here without later connection contributions re-populating them.
    virtual void apply_active_equations(
        const EquationBlockAssemblyContext& context,
        SparseSystem& system) const {
        static_cast<void>(context);
        static_cast<void>(system);
    }
    // Called only after every nonlinear substep in an outer cycle has converged.
    // Discrete equipment states may be updated here without changing the Newton
    // matrix structure used during that cycle. Returning false rejects the cycle.
    [[nodiscard]] virtual bool apply_post_convergence_transition(
        core::ModelState& candidate) const noexcept {
        static_cast<void>(candidate);
        return true;
    }
    [[nodiscard]] virtual bool state_is_valid(
        const core::ModelState& candidate) const noexcept = 0;
    // Optional failure-only explanation, called immediately after this block
    // rejects the same candidate in state_is_valid[_for_step]. Implementations
    // may format the failed check retained by that validation. Never called on
    // the accepted-state hot path; an empty string preserves generic reporting.
    [[nodiscard]] virtual std::string state_validation_detail(
        const core::ModelState& candidate) const {
        static_cast<void>(candidate);
        return {};
    }
    // Only inspect after an accepted substep. Failed Newton assemblies may
    // overwrite this scratch value but must never reach committed output.
    [[nodiscard]] virtual const ThermalObservation*
    latest_thermal_observation() const noexcept { return nullptr; }
    // The transient Newton line search may validate a candidate immediately
    // before assembling that exact candidate. Expensive equipment can override
    // this hook to retain the evaluation for the following assemble() call.
    [[nodiscard]] virtual bool state_is_valid_for_step(
        const core::ModelState& previous,
        const core::ModelState& candidate,
        double step_s) const noexcept {
        static_cast<void>(previous);
        static_cast<void>(step_s);
        return state_is_valid(candidate);
    }
    // Called before each line-search candidate and whenever the combined
    // validation fails, so a retained evaluation can never leak into another
    // candidate or substep.
    virtual void discard_step_validation_cache() const noexcept {}
    // The stepper invokes this only after a successful outer-cycle commit.
    // Blocks without a physical flow path retain the no-op/default behavior.
    virtual void commit_flow_observation() const noexcept {}
    virtual void commit_engineering_measurements() const noexcept {}
    [[nodiscard]] virtual std::span<const double>
    committed_engineering_measurements() const noexcept { return {}; }
    [[nodiscard]] virtual const CommittedFlowObservation*
    committed_flow_observation() const noexcept {
        return nullptr;
    }
};

// Definitions are immutable, built-in model declarations. They are shared by
// copied compiled-network models and produce per-stepper slot-bound kernels.
class EquationBlockDefinition {
public:
    virtual ~EquationBlockDefinition() = default;

    [[nodiscard]] virtual const EquationBlockDescriptor& descriptor() const noexcept = 0;
    virtual void append_sparsity(
        EquationBlockLocation location,
        const DofLayout& layout,
        std::vector<SparseEntry>& entries) const = 0;
    [[nodiscard]] virtual std::unique_ptr<CompiledEquationBlock> compile(
        EquationBlockLocation location,
        const CscPattern& pattern) const = 0;
    // Evaluated only once per due controller cycle from the last committed
    // state. Implementations may expose engineering measurements without
    // expanding the nonlinear system.
    [[nodiscard]] virtual double control_measurement(
        std::size_t measurement_index,
        const core::ModelState& committed) const;
    // Location-aware view for self-contained blocks whose parameters do not
    // store global coordinates. Existing definitions keep their current path.
    [[nodiscard]] virtual double control_measurement_at(
        std::size_t measurement_index, const core::ModelState& committed,
        std::size_t device_value_begin) const {
        static_cast<void>(device_value_begin);
        return control_measurement(measurement_index, committed);
    }
};

[[nodiscard]] std::size_t equation_block_value_count(
    std::span<const std::shared_ptr<const EquationBlockDefinition>> definitions);

[[nodiscard]] std::vector<EquationBlockLocation> make_equation_block_locations(
    std::span<const std::shared_ptr<const EquationBlockDefinition>> definitions,
    const DofLayout& layout);

[[nodiscard]] std::vector<SparseEntry> make_equation_block_sparsity(
    std::span<const std::shared_ptr<const EquationBlockDefinition>> definitions,
    const DofLayout& layout);

}  // namespace pts::solver
