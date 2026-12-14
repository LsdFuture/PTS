#pragma once

#include "pts/solver/equation_block.hpp"

#include <memory>
#include <optional>
#include <string>
#include <vector>

namespace pts::devices {

// Quasi-static equivalent generator connected to a pure resistive load.
// E=k*w, I=E/(R_internal+R_load), T=k*I. SI k_t=k_e preserves power.
struct ResistiveGeneratorParameters {
    double emf_constant_v_s_rad{};
    double internal_resistance_ohm{};
    double load_resistance_ohm{};
    double minimum_load_resistance_ohm{};
    double maximum_load_resistance_ohm{};
};
struct ResistiveGeneratorEvaluation {
    double emf_v{}, voltage_v{}, current_a{}, electrical_power_w{}, copper_loss_w{};
    double mechanical_power_w{}, torque_nm{}, load_resistance_ohm{}, power_balance_w{};
};
[[nodiscard]] ResistiveGeneratorEvaluation evaluate_resistive_generator(
    const ResistiveGeneratorParameters&, double speed_rad_s, double resistance_ohm);

struct DoubleInertiaShaftParameters {
    double driver_inertia_kg_m2{};
    double load_inertia_kg_m2{};
    double torsional_stiffness_nm_rad{};
    double torsional_damping_nm_s_rad{};
    double minimum_speed_rad_s{};
    double maximum_speed_rad_s{};
    double maximum_relative_angle_rad{};
    double maximum_torque_nm{};
    double nominal_speed_rad_s{};
    double maximum_brake_torque_nm{};
    double brake_engagement_speed_rad_s{};
    // Multiple named ports may share one rigid shaft station. Each name is
    // still connected at most once, while all ports on the same side add
    // their torque to the same dynamic balance.
    std::vector<std::string> driver_shaft_port_ids{"driver_shaft"};
    std::vector<std::string> load_shaft_port_ids{"load_shaft"};
    std::optional<ResistiveGeneratorParameters> resistive_generator;
};

struct DoubleInertiaShaftEvaluation {
    double transmitted_torque_nm{};
    double driver_residual_nm{};
    double load_residual_nm{};
    double angle_residual_rad_s{};
    double driver_brake_constraint_residual{};
    double load_brake_constraint_residual{};
    double brake_command_residual{};
    double brake_locked_state_residual{};
    bool brake_locked{};
};

[[nodiscard]] bool double_inertia_shaft_brake_is_locked(
    const DoubleInertiaShaftParameters& parameters,
    double previous_driver_speed_rad_s,
    double previous_load_speed_rad_s,
    double brake_command) noexcept;

// Two rigid inertias coupled by a linear torsional spring and damper. Positive
// driving torque accelerates the driver; positive load torque resists the load.
[[nodiscard]] DoubleInertiaShaftEvaluation evaluate_double_inertia_shaft(
    const DoubleInertiaShaftParameters& parameters,
    double previous_driver_speed_rad_s,
    double previous_load_speed_rad_s,
    double previous_relative_angle_rad,
    double candidate_driver_speed_rad_s,
    double candidate_load_speed_rad_s,
    double candidate_relative_angle_rad,
    double driving_torque_nm,
    double load_torque_nm,
    double step_s,
    double driver_brake_reaction_torque_nm = 0.0,
    double load_brake_reaction_torque_nm = 0.0,
    double brake_command = 0.0,
    bool brake_locked = false);

class DoubleInertiaShaftEquationBlockDefinition final
    : public solver::EquationBlockDefinition {
public:
    explicit DoubleInertiaShaftEquationBlockDefinition(
        DoubleInertiaShaftParameters parameters);

    [[nodiscard]] const solver::EquationBlockDescriptor& descriptor()
        const noexcept override;
    void append_sparsity(
        solver::EquationBlockLocation location,
        const solver::DofLayout& layout,
        std::vector<solver::SparseEntry>& entries) const override;
    [[nodiscard]] std::unique_ptr<solver::CompiledEquationBlock> compile(
        solver::EquationBlockLocation location,
        const solver::CscPattern& pattern) const override;

    [[nodiscard]] const DoubleInertiaShaftParameters& parameters() const noexcept {
        return parameters_;
    }

private:
    DoubleInertiaShaftParameters parameters_;
    solver::EquationBlockDescriptor descriptor_;
};

[[nodiscard]] std::shared_ptr<const solver::EquationBlockDefinition>
make_double_inertia_shaft_equation_block(DoubleInertiaShaftParameters parameters);

}  // namespace pts::devices
