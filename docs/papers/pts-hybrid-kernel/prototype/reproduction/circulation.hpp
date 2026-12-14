// P16-G16 only. Astrom and Bell, Automatica 36 (2000) 363-378,
// Eqs. (12)-(20), written as balances rather than expanded derivatives.
// Compiled into the same PTS Newton system as the total inventory and store.
#pragma once
#include "pts/solver/five_equation_network.hpp"
#include "pts/thermo/seuif97_phase_backend.hpp"
#include <algorithm>
#include <array>
#include <cmath>
#include <stdexcept>

namespace p16drum {
using namespace pts;
using namespace pts::solver;
using Sat = thermo::SaturationState;
struct Geometry {
    double volume, riser, area, metal, ua, tref, hf;
    double adc=.35, td=12., beta=.3, reference=8.;
    static constexpr double down=11., friction=25., gravity=9.81;
    double drum() const { return volume-down-riser; }
    // Split the effective thermal capacity in the reported metal-mass ratio.
    double cmr() const { return metal*160./300.; }
    // Drum metal is 20 t in the companion code. Other metal contributes
    // only to the overall heat store, not to local condensation.
    double cmd() const { return metal*20./300.; }
};
struct Riser {
    double void_mean, vapor, liquid, qdc;
    double mass() const {return vapor+liquid;}
};
inline Riser section(const Geometry& g,const Sat& s,double x) {
    const double w=s.liquid_density_kg_m3, v=s.vapor_density_kg_m3;
    const double z=x*(w-v)/v;
    if(!(z>0.)) throw std::domain_error("nonpositive riser quality or latent density gap");
    const double a=w/(w-v)*(1.-std::log1p(z)/z);
    return {a,g.riser*v*a,g.riser*w*(1.-a),
            std::sqrt(2.*w*g.adc*(w-v)*g.gravity*a*g.riser/g.friction)};
}
inline double drum_water(const Geometry& g,double global_void,double mean) {
    return g.volume*(1.-global_void)-g.down-g.riser*(1.-mean);
}
inline double head(const Geometry& g,const Sat& s,double global_void,double x,double vs) {
    const double vl=drum_water(g,global_void,section(g,s,x).void_mean);
    if(!(vl>0. && vs>0. && (vl+vs)<g.drum())) throw std::domain_error("invalid drum partition");
    return (vl+vs)/g.area;
}
// Hold quality and submerged volume locally constant, allowing pressure
// to drift over 30-90 s. Passing the same saturation state recovers the
// stationary initialization in Sec. 4.8. No target levels enter either.
inline std::array<double,2> initial(const Geometry& g,const Sat& s,double heat,double fw,
                                    double alpha,const Sat& start) {
    const double hc=s.vapor_enthalpy_j_kg-s.liquid_enthalpy_j_kg;
    const double dp=s.pressure_pa-start.pressure_pa, dt=s.temperature_k-start.temperature_k;
    const double dv=s.vapor_enthalpy_j_kg-start.vapor_enthalpy_j_kg;
    const double dw=s.liquid_enthalpy_j_kg-start.liquid_enthalpy_j_kg;
    auto thermal=[&](double x){
        auto a=section(g,s,x), b=section(g,start,x);
        const double dmr=a.mass()-b.mass();
        return (hc*(a.vapor-b.vapor-x*dmr)+b.vapor*dv+b.liquid*dw-g.riser*dp+g.cmr()*dt)/60.
            +x*hc*a.qdc;
    };
    double lo=1.e-5,hi=.95;
    for(int j=0;j<65;++j) {
        double x=(lo+hi)/2.;
        if(thermal(x)<heat) lo=x;
        else hi=x;
    }
    double x=(lo+hi)/2.;
    const auto r=section(g,s,x);
    const double v=s.vapor_density_kg_m3, vl=drum_water(g,alpha,r.void_mean);
    const double residue=(s.liquid_enthalpy_j_kg-g.hf)*fw/hc+
        (x*(1.+g.beta)*(r.mass()-section(g,start,x).mass())+
         (s.liquid_density_kg_m3*vl*dw-vl*dp+g.cmd()*dt)/hc)/60.;
    double vs=(v*g.reference/g.td-residue)/(v/g.td+(v-start.vapor_density_kg_m3+(v*dv-dp)/hc)/60.);
    if(std::abs(thermal(x)-heat)>.001 || vs<=0.)
        throw std::domain_error("no physical circulation initial state");
    return {x,vs};
}
using Pair=std::array<double,2>;

// Check the accepted state with the original, uneliminated flow equations.
// These checks never contribute to the Newton residual or update any state.
class Audit {
    Sat s;
    Riser r;
    double vs;
public:
    double watts=0., kg_s=0.;
    Audit(const Geometry& g,const Sat& sat,double x,double vs0)
        :s(sat),r(section(g,sat,x)),vs(vs0) {}
    void check(const Geometry& g,const Sat& now,double alpha,double x,double submerged,
               double heat,double fw,double dt) {
        const auto next=section(g,now,x);
        const double hw=now.liquid_enthalpy_j_kg,hs=now.vapor_enthalpy_j_kg;
        const double hc=hs-hw,qr=next.qdc-(next.mass()-r.mass())/dt;
        const auto u=[&](const Sat& p,const Riser& z){
            return z.vapor*p.vapor_enthalpy_j_kg+z.liquid*p.liquid_enthalpy_j_kg
                 -p.pressure_pa*g.riser+g.cmr()*p.temperature_k;
        };
        const double re=(u(now,next)-u(s,r))/dt-heat-next.qdc*hw+(hw+x*hc)*qr;
        const double vl=drum_water(g,alpha,next.void_mean);
        const double mv=now.vapor_density_kg_m3*submerged;
        const double qsd=now.vapor_density_kg_m3*(submerged-g.reference)/g.td
                        +x*next.qdc+x*g.beta*(next.qdc-qr);
        const double qcd=(fw*(hw-g.hf)+(mv*(hs-s.vapor_enthalpy_j_kg)+
               now.liquid_density_kg_m3*vl*(hw-s.liquid_enthalpy_j_kg)
               -(vl+submerged)*(now.pressure_pa-s.pressure_pa)
               +g.cmd()*(now.temperature_k-s.temperature_k))/dt)/hc;
        const double rm=(mv-vs*s.vapor_density_kg_m3)/dt-x*qr+qsd+qcd;
        if(!(qr>0. && qsd>0. && std::abs(re)<1. && std::abs(rm)<1.e-5))
            throw std::logic_error("circulation audit failed");
        watts=std::max(watts,std::abs(re)); kg_s=std::max(kg_s,std::abs(rm));
        s=now; r=next; vs=submerged;
    }
};
class Circulation final : public EquationBlockDefinition,public CompiledEquationBlock {
    Geometry g;
    EquationBlockLocation loc;
    EquationBlockDescriptor desc{
        .type_id="p16_circulation",
        .variables={{.id="outlet_quality",.kind=EquationVariableKind::differential,
                     .nominal_scale=.08,.minimum=1.e-5,.maximum=.95,.unit="1"},
                    {.id="submerged_steam",.kind=EquationVariableKind::differential,
                     .nominal_scale=5.,.minimum=.001,.maximum=40.,.unit="m3"}},
        .equation_count=2,
        .inputs={{.id="firing",.nominal_scale=150.,.minimum=0.,.maximum=400.,.default_value=100.,.unit="MW"},
                 {.id="fw",.nominal_scale=100.,.minimum=0.,.maximum=300.,.default_value=100.,.unit="kg/s"}}};
public:
    explicit Circulation(Geometry model,EquationBlockLocation loc0={}):g(model),loc(loc0){}
    const EquationBlockDescriptor& descriptor() const noexcept override {return desc;}
    EquationBlockLocation location() const noexcept override {return loc;}
    void append_sparsity(EquationBlockLocation l,const DofLayout& d,std::vector<SparseEntry>& a) const override {
        if(d.size()!=9 || l.global_variable_begin!=7 || l.global_equation_begin!=7 || l.device_value_begin!=3)
            throw std::logic_error("circulation must follow the P16 store");
        for (auto i:{7u,8u}) for(auto j:{0u,1u,4u,7u,8u}) a.push_back({i,j});
    }
    std::unique_ptr<CompiledEquationBlock> compile(EquationBlockLocation l,const CscPattern&) const override {
        return std::make_unique<Circulation>(g,l);
    }
    void initialize_inputs(const core::ModelState&,std::span<double> v) const override {v[0]=v[1]=100.;}
    bool input_is_valid(std::size_t i,double v) const noexcept override {
        return i<2 && v>0. && v<=(i==0?400.:300.);
    }
    void update_scales(const core::ModelState&,double,std::span<double> r,std::span<double> c) const override {
        r[7]=r[8]=100.; c[7]=.08; c[8]=5.;
    }
    void accumulate_flow_local_loss(const core::ModelState&,std::span<double>) const override {}
    bool state_is_valid(const core::ModelState& s) const noexcept override {
        return s.device_values[3]>0. && s.device_values[3]<1. &&
               s.device_values[4]>0. && s.device_values[4]<g.drum();
    }
    void assemble(const EquationBlockAssemblyContext& ctx,SparseSystem& sys) const override {
        const thermo::Seuif97PhaseBackend ph;
        const auto& old=ctx.previous;
        const auto& z=ctx.candidate;
        const auto prev=ph.evaluate_saturation(old.nodes[0].pressure_pa);
        const auto last=section(g,prev,old.device_values[3]);
        const auto& sat=ctx.node_saturation_properties[0];
        const double dt=ctx.step_s;
        const double a=z.nodes[0].void_fraction, x=z.device_values[3], vs=z.device_values[4];
        const double heat=ctx.inputs[0]*1.e6-g.ua*(z.device_values[0]-g.tref);
        auto balance=[&](const Sat& s,double alpha,double quality,double submerged)->Pair {
            const auto r=section(g,s,quality);
            const double dhv=s.vapor_enthalpy_j_kg-prev.vapor_enthalpy_j_kg;
            const double dhw=s.liquid_enthalpy_j_kg-prev.liquid_enthalpy_j_kg;
            const double hc=s.vapor_enthalpy_j_kg-s.liquid_enthalpy_j_kg;
            const double dp=s.pressure_pa-prev.pressure_pa, dT=s.temperature_k-prev.temperature_k;
            const double dm=r.mass()-last.mass();
            // Eq. 13 eliminates q_r. The same inflow heat is used in the
            // global and local balance, with no second source in the network.
            const double riser=(hc*((r.vapor-last.vapor)-quality*dm)+last.vapor*dhv+
                last.liquid*dhw-g.riser*dp+g.cmr()*dT)/dt+quality*hc*r.qdc-heat;
            const double vl=drum_water(g,alpha,r.void_mean);
            const double v=s.vapor_density_kg_m3;
            const double cond=((s.liquid_enthalpy_j_kg-g.hf)*ctx.inputs[1]+
                (v*submerged*dhv+s.liquid_density_kg_m3*vl*dhw-(submerged+vl)*dp+g.cmd()*dT)/dt)/hc;
            const double bubbles=(v*submerged-prev.vapor_density_kg_m3*old.device_values[4]+
                quality*(1.+g.beta)*dm)/dt+v*(submerged-g.reference)/g.td+cond;
            return {riser*1.e-6,bubbles};
        };
        const auto f=balance(sat,a,x,vs);
        for(unsigned i=0;i<2;++i) sys.add_residual(7+i,f[i]);
        auto column=[&](unsigned j,Pair hi,Pair lo,double d) {
            for(unsigned i=0;i<2;++i) sys.add_jacobian(sys.jacobian_slot(7+i,j),(hi[i]-lo[i])/(2.*d));
        };
        // Centred differences only for the two local rows. PTS assembles
        // the global water/steam Jacobian and all other rows as usual.
        const double p=z.nodes[0].pressure_pa;
        column(0,balance(ph.evaluate_saturation(p+10.),a,x,vs),
                 balance(ph.evaluate_saturation(p-10.),a,x,vs),10.);
        column(1,balance(sat,a+1.e-5,x,vs),balance(sat,a-1.e-5,x,vs),1.e-5);
        column(7,balance(sat,a,x+1.e-7,vs),balance(sat,a,x-1.e-7,vs),1.e-7);
        column(8,balance(sat,a,x,vs+1.e-5),balance(sat,a,x,vs-1.e-5),1.e-5);
        sys.add_jacobian(sys.jacobian_slot(7,4),g.ua*1.e-6);
    }
};
} // namespace p16drum
