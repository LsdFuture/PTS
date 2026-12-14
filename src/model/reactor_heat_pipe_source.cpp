#include "pts/model/reactor_heat_pipe_source.hpp"
#include <cmath>
#include <stdexcept>

namespace pts::model {
namespace {
using Json=nlohmann::json;
void fields(const Json& source,const Json& shape) {
    if(!source.is_object()) throw std::invalid_argument("reactor/heat-pipe parameters must be an object");
    for(auto it=source.begin();it!=source.end();++it) if(!shape.contains(it.key()))
        throw std::invalid_argument("unknown reactor/heat-pipe field: "+it.key());
    for(auto it=shape.begin();it!=shape.end();++it) if(!source.contains(it.key()))
        throw std::invalid_argument("missing reactor/heat-pipe field: "+it.key());
}
double number(const Json& j,const char* key) {
    const auto& v=j.at(key);
    if(!v.is_number() || !std::isfinite(v.get<double>())) throw std::invalid_argument(std::string{"invalid reactor/heat-pipe number: "}+key);
    return v.get<double>();
}
}
nlohmann::json reactor_point_kinetics_source(const devices::ReactorPointKineticsBlockParameters& p) {
    const auto& q=p.physics;
    return {{"delayed_neutron_fractions",q.delayed_neutron_fractions},{"delayed_neutron_decay_constants_per_s",q.delayed_neutron_decay_constants_per_s},
        {"prompt_generation_time_s",q.prompt_generation_time_s},{"fuel_heat_capacity_j_k",q.fuel_heat_capacity_j_k},
        {"structure_heat_capacity_j_k",q.structure_heat_capacity_j_k},{"fuel_to_structure_conductance_w_k",q.fuel_to_structure_conductance_w_k},
        {"fuel_feedback_pcm_per_k",q.fuel_feedback_pcm_per_k},{"structure_feedback_pcm_per_k",q.structure_feedback_pcm_per_k},
        {"reference_fuel_temperature_k",q.reference_fuel_temperature_k},{"reference_structure_temperature_k",q.reference_structure_temperature_k},
        {"decay_heat_fraction",q.decay_heat_fraction},{"decay_heat_time_constant_s",q.decay_heat_time_constant_s},
        {"nominal_power_w",p.nominal_power_w},{"maximum_power_w",p.maximum_power_w},
        {"minimum_temperature_k",p.minimum_temperature_k},{"maximum_temperature_k",p.maximum_temperature_k},
        {"minimum_external_reactivity_pcm",p.minimum_external_reactivity_pcm},{"maximum_external_reactivity_pcm",p.maximum_external_reactivity_pcm}};
}
nlohmann::json heat_pipe_source(const devices::HeatPipeBlockParameters& p) {
    return {{"pipe_count",p.physics.pipe_count},{"evaporator_heat_capacity_per_pipe_j_k",p.physics.evaporator_heat_capacity_per_pipe_j_k},
        {"condenser_heat_capacity_per_pipe_j_k",p.physics.condenser_heat_capacity_per_pipe_j_k},
        {"axial_conductance_per_pipe_w_k",p.physics.axial_conductance_per_pipe_w_k},
        {"transport_capacity_per_pipe_w",p.physics.transport_capacity_per_pipe_w},
        {"minimum_temperature_k",p.minimum_temperature_k},{"maximum_temperature_k",p.maximum_temperature_k},{"nominal_temperature_k",p.nominal_temperature_k}};
}
devices::ReactorPointKineticsBlockParameters parse_reactor_point_kinetics_source(const Json& j) {
    fields(j,reactor_point_kinetics_source({}));
    devices::ReactorPointKineticsBlockParameters p;auto& q=p.physics;
    for(const auto* key : {"delayed_neutron_fractions","delayed_neutron_decay_constants_per_s"}) {
        if(!j.at(key).is_array() || j.at(key).size()!=6) throw std::invalid_argument("point kinetics requires exactly six delayed-neutron groups");
        for (const auto& value : j.at(key))
            if (!value.is_number() || !std::isfinite(value.get<double>()))
                throw std::invalid_argument("point kinetics group data must be finite numbers");
    }
    q.delayed_neutron_fractions=j.at("delayed_neutron_fractions").get<std::array<double,6>>();
    q.delayed_neutron_decay_constants_per_s=j.at("delayed_neutron_decay_constants_per_s").get<std::array<double,6>>();
    q.prompt_generation_time_s=number(j,"prompt_generation_time_s");
    q.fuel_heat_capacity_j_k=number(j,"fuel_heat_capacity_j_k");
    q.structure_heat_capacity_j_k=number(j,"structure_heat_capacity_j_k");
    q.fuel_to_structure_conductance_w_k=number(j,"fuel_to_structure_conductance_w_k");
    q.fuel_feedback_pcm_per_k=number(j,"fuel_feedback_pcm_per_k");
    q.structure_feedback_pcm_per_k=number(j,"structure_feedback_pcm_per_k");
    q.reference_fuel_temperature_k=number(j,"reference_fuel_temperature_k");
    q.reference_structure_temperature_k=number(j,"reference_structure_temperature_k");
    q.decay_heat_fraction=number(j,"decay_heat_fraction");
    q.decay_heat_time_constant_s=number(j,"decay_heat_time_constant_s");
    p.nominal_power_w=number(j,"nominal_power_w");p.maximum_power_w=number(j,"maximum_power_w");
    p.minimum_temperature_k=number(j,"minimum_temperature_k");p.maximum_temperature_k=number(j,"maximum_temperature_k");
    p.minimum_external_reactivity_pcm=number(j,"minimum_external_reactivity_pcm");p.maximum_external_reactivity_pcm=number(j,"maximum_external_reactivity_pcm");
    static_cast<void>(devices::make_reactor_point_kinetics_equation_block(p));
    return p;
}
devices::HeatPipeBlockParameters parse_heat_pipe_source(const Json& j) {
    fields(j,heat_pipe_source({}));
    if(!j.at("pipe_count").is_number_integer() || number(j,"pipe_count")<1. || number(j,"pipe_count")>100000.)
        throw std::invalid_argument("heat-pipe count must be an integer in [1,100000]");
    devices::HeatPipeBlockParameters p;
    p.physics.pipe_count=j.at("pipe_count").get<std::size_t>();
    p.physics.evaporator_heat_capacity_per_pipe_j_k=number(j,"evaporator_heat_capacity_per_pipe_j_k");
    p.physics.condenser_heat_capacity_per_pipe_j_k=number(j,"condenser_heat_capacity_per_pipe_j_k");
    p.physics.axial_conductance_per_pipe_w_k=number(j,"axial_conductance_per_pipe_w_k");
    p.physics.transport_capacity_per_pipe_w=number(j,"transport_capacity_per_pipe_w");
    p.minimum_temperature_k=number(j,"minimum_temperature_k");p.maximum_temperature_k=number(j,"maximum_temperature_k");p.nominal_temperature_k=number(j,"nominal_temperature_k");
    static_cast<void>(devices::make_heat_pipe_equation_block(p));
    return p;
}
std::vector<double> reactor_heat_pipe_initial_values(const solver::EquationBlockDefinition& d,const Json& s) {
    const auto& vars=d.descriptor().variables;
    Json shape={{"id",""}};for(const auto& v:vars) shape[v.id]=0.;
    if(!s.is_object()) throw std::invalid_argument("reactor/heat-pipe initial state must be an object");
    for(auto it=s.begin();it!=s.end();++it) if(!shape.contains(it.key())) throw std::invalid_argument("unknown reactor/heat-pipe initial field: "+it.key());
    std::vector<double> x(vars.size());
    if(const auto* r=dynamic_cast<const devices::ReactorPointKineticsEquationBlockDefinition*>(&d)) {
        x[0]=number(s,"fission_power_w");for(std::size_t i=1;i<8;++i) x[i]=x[0];
        x[8]=number(s,"fuel_temperature_k");x[9]=number(s,"structure_temperature_k");
        const auto& p=r->parameters().physics;
        x[10]=p.fuel_feedback_pcm_per_k*(x[8]-p.reference_fuel_temperature_k)+p.structure_feedback_pcm_per_k*(x[9]-p.reference_structure_temperature_k);
        x[11]=x[0];
    } else if(const auto* h=dynamic_cast<const devices::HeatPipeEquationBlockDefinition*>(&d)) {
        x[0]=number(s,"evaporator_temperature_k");x[1]=number(s,"condenser_temperature_k");
        const devices::HeatPipeState v{x[0],x[1],0.};x[2]=devices::evaluate_heat_pipe(h->parameters().physics,v,v,1.).axial_heat_flow_w;
    } else throw std::invalid_argument("unsupported reactor/heat-pipe initial definition");
    for(std::size_t i=0;i<x.size();++i) if(s.contains(vars[i].id)) x[i]=number(s,vars[i].id.c_str());
    if(d.descriptor().type_id=="reactor_point_kinetics_v1" && !s.contains("thermal_power_w")) {
        const auto& p=dynamic_cast<const devices::ReactorPointKineticsEquationBlockDefinition&>(d).parameters().physics;
        x[11]=(1.-p.decay_heat_fraction)*x[0]+p.decay_heat_fraction*x[7];
    }
    for(std::size_t i=0;i<x.size();++i) if(x[i]<vars[i].minimum || x[i]>vars[i].maximum)
        throw std::invalid_argument("reactor/heat-pipe initial state outside domain: "+vars[i].id);
    return x;
}
} // namespace pts::model
