#pragma once

#include "pts/solver/equation_block.hpp"
#include <array>

namespace pts::devices {

enum class ElectricalMachineKind { motor, generator };

// Quasi-static DC-equivalent conversion. Rotor inertia belongs to the connected
// shaft; this block must not add it a second time. The motor assumes an ideal
// current-regulated drive, the generator a passive resistive electrical load.
struct ElectricalMachineParameters {
    ElectricalMachineKind kind{ElectricalMachineKind::motor};
    double emf_constant_v_s_rad{1.0};
    double internal_resistance_ohm{1.0};
    double maximum_speed_rad_s{600.0};
    double nominal_speed_rad_s{300.0};
    double maximum_torque_nm{100.0};
    double default_torque_nm{};
    double load_resistance_ohm{10.0};
    double minimum_load_resistance_ohm{1.0};
    double maximum_load_resistance_ohm{100.0};
};

struct ElectricalMachineEvaluation {
    // emf, terminal voltage, current, electrical power, copper loss, mechanical
    // power, torque, resistance (generator only), power balance, rpm.
    std::array<double,10> measurements{};
    double torque_residual_nm{};
    double torque_speed_derivative{};
};

void validate_electrical_machine_parameters(const ElectricalMachineParameters& parameters);
[[nodiscard]] ElectricalMachineEvaluation evaluate_electrical_machine(
    const ElectricalMachineParameters& parameters, double speed_rad_s, double command);

class ElectricalMachineEquationBlockDefinition final : public solver::EquationBlockDefinition {
public:
    explicit ElectricalMachineEquationBlockDefinition(ElectricalMachineParameters parameters);
    const solver::EquationBlockDescriptor& descriptor() const noexcept override;
    void append_sparsity(solver::EquationBlockLocation location, const solver::DofLayout& layout,
                         std::vector<solver::SparseEntry>& entries) const override;
    std::unique_ptr<solver::CompiledEquationBlock> compile(
        solver::EquationBlockLocation location, const solver::CscPattern& pattern) const override;
    const ElectricalMachineParameters& parameters() const noexcept { return parameters_; }
private:
    ElectricalMachineParameters parameters_;
    solver::EquationBlockDescriptor descriptor_;
};
[[nodiscard]] std::shared_ptr<const solver::EquationBlockDefinition>
make_electrical_machine_equation_block(ElectricalMachineParameters parameters);

} // namespace pts::devices
