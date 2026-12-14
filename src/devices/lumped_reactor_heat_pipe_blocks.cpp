#include "pts/devices/reactor_point_kinetics.hpp"
#include "pts/devices/heat_pipe.hpp"

#include <algorithm>
#include <cmath>
#include <numeric>
#include <stdexcept>
#include <type_traits>

namespace pts::devices {
namespace {
using namespace solver;
bool positive(double x) { return std::isfinite(x) && x>0.; }
EquationBlockPortDefinition thermal_port(std::string id, std::size_t index) {
    return {.id=std::move(id),.kind=PhysicalPortKind::thermal,.across_variable_indices={index},
        .through_equation_indices={index},.thermal_across_model=ThermalAcrossModel::explicit_temperature};
}
EquationBlockVariableDefinition variable(std::string id, double scale, double low, double high,
    std::string unit, bool differential=true) {
    return {.id=std::move(id),.kind=differential ? EquationVariableKind::differential : EquationVariableKind::algebraic,
        .nominal_scale=scale,.minimum=low,.maximum=high,.unit=std::move(unit)};
}
template<class P, std::size_t N>
class CompiledLumpedBlock final : public CompiledEquationBlock {
public:
    CompiledLumpedBlock(P p, EquationBlockDescriptor d, EquationBlockLocation l, const CscPattern& pattern)
        : p_(std::move(p)),d_(std::move(d)),l_(l) {
        for(std::size_t r=0;r<N;++r) for(std::size_t c=0;c<N;++c) {
            const auto slot=pattern.find_slot(l_.global_equation_begin+r,l_.global_variable_begin+c);
            if(!slot) throw std::logic_error("lumped thermal block sparse entry missing");
            slots_[r*N+c]=*slot;
        }
    }
    const EquationBlockDescriptor& descriptor() const noexcept override { return d_; }
    EquationBlockLocation location() const noexcept override { return l_; }
    void initialize_inputs(const core::ModelState& initial,std::span<double> inputs) const override {
        if(initial.device_values.size()<l_.device_value_begin+N || inputs.size()!=1)
            throw std::invalid_argument("lumped thermal block initial/input shape invalid");
        inputs[0]=d_.inputs[0].default_value;
    }
    bool input_is_valid(std::size_t index,double value) const noexcept override {
        return index==0 && std::isfinite(value) && value>=d_.inputs[0].minimum && value<=d_.inputs[0].maximum;
    }
    bool state_is_valid(const core::ModelState& state) const noexcept override {
        if(state.device_values.size()<l_.device_value_begin+N) return false;
        for(std::size_t i=0;i<N;++i) {
            const double x=state.device_values[l_.device_value_begin+i];
            if(!std::isfinite(x) || x<d_.variables[i].minimum || x>d_.variables[i].maximum) return false;
        }
        return true;
    }
    void update_scales(const core::ModelState&,double dt,std::span<double> rows,std::span<double> columns) const override {
        if(!positive(dt)) throw std::invalid_argument("lumped thermal block time step invalid");
        for(std::size_t i=0;i<N;++i) {
            columns[l_.global_variable_begin+i]=d_.variables[i].nominal_scale;
            rows[l_.global_equation_begin+i]=d_.variables[i].nominal_scale;
        }
        if constexpr(std::is_same_v<P,ReactorPointKineticsBlockParameters>) {
            const auto& q=p_.physics;
            const double beta=std::accumulate(q.delayed_neutron_fractions.begin(),q.delayed_neutron_fractions.end(),0.);
            rows[l_.global_equation_begin]=p_.nominal_power_w*(1./dt+beta/q.prompt_generation_time_s);
            for(std::size_t i=1;i<8;++i) rows[l_.global_equation_begin+i]=p_.nominal_power_w/dt;
            rows[l_.global_equation_begin+8]=q.fuel_heat_capacity_j_k*q.reference_fuel_temperature_k/dt;
            rows[l_.global_equation_begin+9]=q.structure_heat_capacity_j_k*q.reference_structure_temperature_k/dt;
        } else {
            const double count=static_cast<double>(p_.physics.pipe_count);
            rows[l_.global_equation_begin]=count*p_.physics.evaporator_heat_capacity_per_pipe_j_k*p_.nominal_temperature_k/dt;
            rows[l_.global_equation_begin+1]=count*p_.physics.condenser_heat_capacity_per_pipe_j_k*p_.nominal_temperature_k/dt;
        }
    }
    void accumulate_flow_local_loss(const core::ModelState&,std::span<double>) const override {}
    void assemble(const EquationBlockAssemblyContext& context,SparseSystem& system) const override {
        if(context.inputs.size()!=1) throw std::invalid_argument("lumped thermal block input shape invalid");
        std::array<double,N> old{},x{};
        std::copy_n(context.previous.device_values.begin()+l_.device_value_begin,N,old.begin());
        std::copy_n(context.candidate.device_values.begin()+l_.device_value_begin,N,x.begin());
        const auto v=[&] {
            if constexpr(std::is_same_v<P,ReactorPointKineticsBlockParameters>)
                return evaluate_reactor_point_kinetics(p_.physics,old,x,context.step_s,context.inputs[0]);
            else return evaluate_heat_pipe(p_.physics,old,x,context.step_s,context.inputs[0]);
        }();
        for(std::size_t r=0;r<N;++r) {
            system.add_residual(l_.global_equation_begin+r,v.residuals[r]);
            for(std::size_t c=0;c<N;++c) if(v.jacobian[r*N+c]!=0.) system.add_jacobian(slots_[r*N+c],v.jacobian[r*N+c]);
        }
    }
private:
    P p_;EquationBlockDescriptor d_;EquationBlockLocation l_;std::array<std::size_t,N*N> slots_{};
};
void dense_sparsity(EquationBlockLocation location,const DofLayout& layout,std::size_t n,std::vector<SparseEntry>& out) {
    if(location.device_value_begin+n>layout.device_value_count()) throw std::out_of_range("lumped block location outside layout");
    for(std::size_t r=0;r<n;++r) for(std::size_t c=0;c<n;++c)
        out.push_back({location.global_equation_begin+r,location.global_variable_begin+c});
}
}

ReactorPointKineticsEquationBlockDefinition::ReactorPointKineticsEquationBlockDefinition(ReactorPointKineticsBlockParameters p)
    : parameters_(std::move(p)) {
    validate_reactor_point_kinetics_parameters(parameters_.physics);
    const auto& q=parameters_.physics;
    if(!positive(parameters_.nominal_power_w) || !std::isfinite(parameters_.maximum_power_w) || parameters_.maximum_power_w<parameters_.nominal_power_w ||
       !positive(parameters_.minimum_temperature_k) || !positive(parameters_.maximum_temperature_k) || parameters_.maximum_temperature_k<=parameters_.minimum_temperature_k ||
       q.reference_fuel_temperature_k<parameters_.minimum_temperature_k || q.reference_fuel_temperature_k>parameters_.maximum_temperature_k ||
       q.reference_structure_temperature_k<parameters_.minimum_temperature_k || q.reference_structure_temperature_k>parameters_.maximum_temperature_k ||
       !std::isfinite(parameters_.minimum_external_reactivity_pcm) || !std::isfinite(parameters_.maximum_external_reactivity_pcm) ||
       parameters_.minimum_external_reactivity_pcm>=0. || parameters_.maximum_external_reactivity_pcm<=0.)
        throw std::invalid_argument("point-kinetics reactor operating limits invalid");
    const double scale=parameters_.nominal_power_w, maximum=parameters_.maximum_power_w;
    descriptor_.type_id="reactor_point_kinetics_v1";
    descriptor_.variables.push_back(variable("fission_power_w",scale,0.,maximum,"W"));
    for(std::size_t i=1;i<=6;++i) descriptor_.variables.push_back(variable("precursor_"+std::to_string(i)+"_power_w",scale,0.,maximum,"W"));
    descriptor_.variables.push_back(variable("decay_heat_inventory_w",scale,0.,maximum,"W"));
    descriptor_.variables.push_back(variable("fuel_temperature_k",q.reference_fuel_temperature_k,parameters_.minimum_temperature_k,parameters_.maximum_temperature_k,"K"));
    descriptor_.variables.push_back(variable("structure_temperature_k",q.reference_structure_temperature_k,parameters_.minimum_temperature_k,parameters_.maximum_temperature_k,"K"));
    // First implementation targets normal sub-prompt-critical operation.
    // Reject excursions outside that numerical scope instead of clipping rho.
    const double beta=std::accumulate(q.delayed_neutron_fractions.begin(),q.delayed_neutron_fractions.end(),0.);
    descriptor_.variables.push_back(variable("reactivity_pcm",100.,-1.e5,.99*beta*1.e5,"pcm",false));
    descriptor_.variables.push_back(variable("thermal_power_w",scale,0.,maximum,"W",false));
    descriptor_.equation_count=12;
    descriptor_.ports={thermal_port("heat_output",9)};
    descriptor_.inputs={{.id="external_reactivity_pcm",.nominal_scale=100.,.minimum=parameters_.minimum_external_reactivity_pcm,
        .maximum=parameters_.maximum_external_reactivity_pcm,.default_value=0.,.unit="pcm"}};
}
const solver::EquationBlockDescriptor& ReactorPointKineticsEquationBlockDefinition::descriptor() const noexcept { return descriptor_; }
void ReactorPointKineticsEquationBlockDefinition::append_sparsity(EquationBlockLocation l,const DofLayout& d,std::vector<SparseEntry>& e) const { dense_sparsity(l,d,12,e); }
std::unique_ptr<CompiledEquationBlock> ReactorPointKineticsEquationBlockDefinition::compile(EquationBlockLocation l,const CscPattern& p) const {
    return std::make_unique<CompiledLumpedBlock<ReactorPointKineticsBlockParameters,12>>(parameters_,descriptor_,l,p);
}
std::shared_ptr<const EquationBlockDefinition> make_reactor_point_kinetics_equation_block(ReactorPointKineticsBlockParameters p) {
    return std::make_shared<ReactorPointKineticsEquationBlockDefinition>(std::move(p));
}

HeatPipeEquationBlockDefinition::HeatPipeEquationBlockDefinition(HeatPipeBlockParameters p) : parameters_(std::move(p)) {
    validate_heat_pipe_parameters(parameters_.physics);
    if(!positive(parameters_.minimum_temperature_k) || !positive(parameters_.maximum_temperature_k) ||
       !positive(parameters_.nominal_temperature_k) || parameters_.minimum_temperature_k>=parameters_.maximum_temperature_k ||
       parameters_.nominal_temperature_k<parameters_.minimum_temperature_k || parameters_.nominal_temperature_k>parameters_.maximum_temperature_k)
        throw std::invalid_argument("heat-pipe temperature limits invalid");
    const double maximum=static_cast<double>(parameters_.physics.pipe_count)*parameters_.physics.transport_capacity_per_pipe_w;
    if (!positive(maximum)) throw std::invalid_argument("heat-pipe bundle capacity is not finite");
    descriptor_.type_id="heat_pipe_v1";
    descriptor_.variables={variable("evaporator_temperature_k",parameters_.nominal_temperature_k,parameters_.minimum_temperature_k,parameters_.maximum_temperature_k,"K"),
        variable("condenser_temperature_k",parameters_.nominal_temperature_k,parameters_.minimum_temperature_k,parameters_.maximum_temperature_k,"K"),
        variable("axial_heat_flow_w",maximum,-maximum,maximum,"W",false)};
    descriptor_.equation_count=3;
    descriptor_.inputs={{.id="available_fraction",.nominal_scale=1.,.minimum=0.,.maximum=1.,.default_value=1.,.unit="1"}};
    descriptor_.ports={thermal_port("evaporator",0),thermal_port("condenser",1)};
}
const EquationBlockDescriptor& HeatPipeEquationBlockDefinition::descriptor() const noexcept { return descriptor_; }
void HeatPipeEquationBlockDefinition::append_sparsity(EquationBlockLocation l,const DofLayout& d,std::vector<SparseEntry>& e) const { dense_sparsity(l,d,3,e); }
std::unique_ptr<CompiledEquationBlock> HeatPipeEquationBlockDefinition::compile(EquationBlockLocation l,const CscPattern& p) const {
    return std::make_unique<CompiledLumpedBlock<HeatPipeBlockParameters,3>>(parameters_,descriptor_,l,p);
}
std::shared_ptr<const EquationBlockDefinition> make_heat_pipe_equation_block(HeatPipeBlockParameters p) { return std::make_shared<HeatPipeEquationBlockDefinition>(std::move(p)); }
} // namespace pts::devices
