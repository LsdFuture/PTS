#pragma once

#include "pts/physics/regulating_valve.hpp"
#include "pts/solver/equation_block.hpp"

#include <cstddef>
#include <memory>
#include <vector>

namespace pts::devices {

struct ActuatedValveParameters {
    std::size_t flow_index{};
    double actuator_time_constant_s{};
    double maximum_opening_rate_per_s{};
    double minimum_opening{};
    double maximum_opening{1.0};
    physics::RegulatingValveCharacteristic characteristic{
        physics::RegulatingValveCharacteristic::linear};
    double full_open_loss_coefficient{};
    double leakage_relative_flow_coefficient{};
    double rangeability{1.0};
    std::vector<physics::RegulatingValvePoint> table;
};

struct ActuatedValveEvaluation {
    double opening_rate_per_s{};
    double residual_per_s{};
    double d_residual_d_opening_per_s{};
    physics::RegulatingValveEvaluation valve;
    bool rate_limited{};
};

// Backward-Euler actuator equation evaluated at the Newton candidate opening.
// The command is held constant throughout the complete outer-cycle attempt.
[[nodiscard]] ActuatedValveEvaluation evaluate_actuated_valve(
    const ActuatedValveParameters& parameters,
    double previous_opening,
    double candidate_opening,
    double command,
    double step_s);

// Exact scalar backward-Euler solution of the actuator equation, including
// opening-rate and travel limits. It is used as the coupled Newton initial
// estimate so a command change does not force the global line search to damp
// an otherwise independent actuator update.
[[nodiscard]] double solve_actuated_valve_opening(
    const ActuatedValveParameters& parameters,
    double previous_opening,
    double command,
    double step_s);

// First built-in proof of the generic equation-block kernel. The block contributes
// one differential coordinate/equation and one cross derivative into its bound
// flow momentum equation. Definitions are immutable after network construction.
class ActuatedValveEquationBlockDefinition final
    : public solver::EquationBlockDefinition {
public:
    explicit ActuatedValveEquationBlockDefinition(ActuatedValveParameters parameters);

    [[nodiscard]] const solver::EquationBlockDescriptor& descriptor()
        const noexcept override;
    void append_sparsity(
        solver::EquationBlockLocation location,
        const solver::DofLayout& layout,
        std::vector<solver::SparseEntry>& entries) const override;
    [[nodiscard]] std::unique_ptr<solver::CompiledEquationBlock> compile(
        solver::EquationBlockLocation location,
        const solver::CscPattern& pattern) const override;

    [[nodiscard]] const ActuatedValveParameters& parameters() const noexcept {
        return parameters_;
    }

private:
    ActuatedValveParameters parameters_;
    solver::EquationBlockDescriptor descriptor_;
};

[[nodiscard]] std::shared_ptr<const solver::EquationBlockDefinition>
make_actuated_valve_equation_block(ActuatedValveParameters parameters);

}  // namespace pts::devices
