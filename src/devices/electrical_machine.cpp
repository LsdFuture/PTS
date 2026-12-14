#include "pts/devices/electrical_machine.hpp"
#include <cmath>
#include <stdexcept>
#include <utility>

namespace pts::devices {
namespace {
constexpr double rpm_per_rad_s = 60.0 / (2.0 * 3.14159265358979323846);
bool positive(double x) { return std::isfinite(x) && x > 0.; }

class CompiledElectricalMachine final : public solver::CompiledEquationBlock {
public:
    CompiledElectricalMachine(ElectricalMachineParameters p, solver::EquationBlockDescriptor d,
        solver::EquationBlockLocation l, const solver::CscPattern& pattern)
        : p_(p), d_(std::move(d)), l_(l) {
        const auto slot=pattern.find_slot(l.global_equation_begin,l.global_variable_begin);
        if (!slot) throw std::logic_error("electrical machine sparse diagonal missing");
        slot_=*slot;
    }
    const solver::EquationBlockDescriptor& descriptor() const noexcept override { return d_; }
    solver::EquationBlockLocation location() const noexcept override { return l_; }
    void initialize_inputs(const core::ModelState& initial,std::span<double> inputs) const override {
        if (!state_is_valid(initial) || inputs.size()!=1) throw std::invalid_argument("electrical machine initial/input shape invalid");
        inputs[0]=d_.inputs[0].default_value;
        values_.latest=evaluate_electrical_machine(p_,initial.device_values[l_.device_value_begin],inputs[0]).measurements;
        values_.commit();
    }
    bool input_is_valid(std::size_t i,double value) const noexcept override {
        return i==0 && std::isfinite(value) && value>=d_.inputs[0].minimum && value<=d_.inputs[0].maximum;
    }
    bool state_is_valid(const core::ModelState& state) const noexcept override {
        if (state.device_values.size()<=l_.device_value_begin) return false;
        const double speed=state.device_values[l_.device_value_begin];
        return std::isfinite(speed) && std::abs(speed)<=p_.maximum_speed_rad_s;
    }
    void update_scales(const core::ModelState&,double step,std::span<double> rows,std::span<double> columns) const override {
        if (!positive(step) || rows.size()<=l_.global_equation_begin || columns.size()<=l_.global_variable_begin)
            throw std::invalid_argument("electrical machine scale context invalid");
        rows[l_.global_equation_begin]=p_.maximum_torque_nm;
        columns[l_.global_variable_begin]=p_.nominal_speed_rad_s;
    }
    void accumulate_flow_local_loss(const core::ModelState&,std::span<double>) const override {}
    void assemble(const solver::EquationBlockAssemblyContext& c,solver::SparseSystem& system) const override {
        if (c.candidate.device_values.size()<=l_.device_value_begin || c.inputs.size()!=1)
            throw std::invalid_argument("electrical machine assembly shape invalid");
        const auto value=evaluate_electrical_machine(p_,c.candidate.device_values[l_.device_value_begin],c.inputs[0]);
        system.add_residual(l_.global_equation_begin,value.torque_residual_nm);
        system.add_jacobian(slot_,value.torque_speed_derivative);
        values_.latest=value.measurements;
    }
    void commit_engineering_measurements() const noexcept override { values_.commit(); }
    std::span<const double> committed_engineering_measurements() const noexcept override { return values_.committed; }
private:
    ElectricalMachineParameters p_;
    solver::EquationBlockDescriptor d_;
    solver::EquationBlockLocation l_;
    std::size_t slot_{};
    mutable solver::CommittedEngineeringMeasurements<10> values_;
};
}

void validate_electrical_machine_parameters(const ElectricalMachineParameters& p) {
    if ((p.kind!=ElectricalMachineKind::motor && p.kind!=ElectricalMachineKind::generator) ||
        !positive(p.emf_constant_v_s_rad) || !std::isfinite(p.internal_resistance_ohm) || p.internal_resistance_ohm<0. ||
        !positive(p.maximum_speed_rad_s) || !positive(p.nominal_speed_rad_s) || p.nominal_speed_rad_s>p.maximum_speed_rad_s ||
        !positive(p.maximum_torque_nm) || !std::isfinite(p.default_torque_nm) || std::abs(p.default_torque_nm)>p.maximum_torque_nm)
        throw std::invalid_argument("electrical machine parameters outside domain");
    if (p.kind==ElectricalMachineKind::generator &&
        (!positive(p.minimum_load_resistance_ohm) || !std::isfinite(p.maximum_load_resistance_ohm) ||
         p.maximum_load_resistance_ohm<p.minimum_load_resistance_ohm || !std::isfinite(p.load_resistance_ohm) ||
         p.load_resistance_ohm<p.minimum_load_resistance_ohm || p.load_resistance_ohm>p.maximum_load_resistance_ohm ||
         p.emf_constant_v_s_rad*p.emf_constant_v_s_rad*p.maximum_speed_rad_s/
            (p.internal_resistance_ohm+p.minimum_load_resistance_ohm)>p.maximum_torque_nm))
        throw std::invalid_argument("generator resistance or torque envelope outside domain");
}

ElectricalMachineEvaluation evaluate_electrical_machine(const ElectricalMachineParameters& p,double speed,double command) {
    validate_electrical_machine_parameters(p);
    const bool generator=p.kind==ElectricalMachineKind::generator;
    if (!std::isfinite(speed) || std::abs(speed)>p.maximum_speed_rad_s || !std::isfinite(command) ||
        (generator ? (command<p.minimum_load_resistance_ohm || command>p.maximum_load_resistance_ohm) : std::abs(command)>p.maximum_torque_nm))
        throw std::invalid_argument("electrical machine speed or command outside domain");
    const double emf=p.emf_constant_v_s_rad*speed;
    const double current=generator ? emf/(p.internal_resistance_ohm+command) : command/p.emf_constant_v_s_rad;
    const double voltage=generator ? current*command : emf+p.internal_resistance_ohm*current;
    const double torque=p.emf_constant_v_s_rad*current;
    const double electrical=voltage*current, mechanical=torque*speed;
    const double loss=current*current*p.internal_resistance_ohm;
    return {{emf,voltage,current,electrical,loss,mechanical,torque,generator?command:p.internal_resistance_ohm,
        generator ? mechanical-electrical-loss : electrical-mechanical-loss,speed*rpm_per_rad_s},
        generator?torque:-torque,
        generator?p.emf_constant_v_s_rad*p.emf_constant_v_s_rad/(p.internal_resistance_ohm+command):0.};
}

ElectricalMachineEquationBlockDefinition::ElectricalMachineEquationBlockDefinition(ElectricalMachineParameters p):parameters_(p) {
    validate_electrical_machine_parameters(p);
    const bool generator=p.kind==ElectricalMachineKind::generator;
    descriptor_.type_id=generator?"resistive_generator_v1":"electric_motor_v1";
    descriptor_.variables={{.id="speed_rad_s",.kind=solver::EquationVariableKind::algebraic,
        .nominal_scale=p.nominal_speed_rad_s,.minimum=-p.maximum_speed_rad_s,.maximum=p.maximum_speed_rad_s,.unit="rad/s"}};
    descriptor_.equation_count=1;
    descriptor_.equation_ids={"shaft_torque_balance"};
    descriptor_.ports={{.id="shaft",.kind=solver::PhysicalPortKind::shaft,.across_variable_indices={0},.through_equation_indices={0}}};
    descriptor_.inputs={{.id=generator?"load_resistance_ohm":"torque_command_nm",
        .nominal_scale=generator?p.load_resistance_ohm:p.maximum_torque_nm,
        .minimum=generator?p.minimum_load_resistance_ohm:-p.maximum_torque_nm,
        .maximum=generator?p.maximum_load_resistance_ohm:p.maximum_torque_nm,
        .default_value=generator?p.load_resistance_ohm:p.default_torque_nm,.unit=generator?"Ohm":"N*m"}};
    const std::array<std::pair<const char*,const char*>,10> names{{{"emf_v","V"},{"voltage_v","V"},{"current_a","A"},
        {"electrical_power_w","W"},{"copper_loss_w","W"},{"mechanical_power_w","W"},{"torque_nm","N*m"},
        {generator?"load_resistance_ohm":"winding_resistance_ohm","Ohm"},{"power_balance_w","W"},{"speed_rpm","rpm"}}};
    for(const auto& [name,unit]:names) descriptor_.engineering_measurements.push_back({.id=name,.unit=unit});
}
const solver::EquationBlockDescriptor& ElectricalMachineEquationBlockDefinition::descriptor() const noexcept { return descriptor_; }
void ElectricalMachineEquationBlockDefinition::append_sparsity(solver::EquationBlockLocation l,const solver::DofLayout& layout,
    std::vector<solver::SparseEntry>& entries) const {
    if(l.device_value_begin>=layout.device_value_count()) throw std::out_of_range("electrical machine outside layout");
    entries.push_back({l.global_equation_begin,l.global_variable_begin});
}
std::unique_ptr<solver::CompiledEquationBlock> ElectricalMachineEquationBlockDefinition::compile(
    solver::EquationBlockLocation l,const solver::CscPattern& pattern) const {
    return std::make_unique<CompiledElectricalMachine>(parameters_,descriptor_,l,pattern);
}
std::shared_ptr<const solver::EquationBlockDefinition> make_electrical_machine_equation_block(ElectricalMachineParameters p) {
    return std::make_shared<ElectricalMachineEquationBlockDefinition>(p);
}
} // namespace pts::devices
