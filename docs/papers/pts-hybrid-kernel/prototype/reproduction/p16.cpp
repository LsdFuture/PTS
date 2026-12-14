// P16-G16. One PTS two-phase volume with an additional thermal store.
// Pressures at 30, 60 and 90 s initialize the balance. No scored pressure,
// level or power enters this executable. In valve mode the third column
// after 90 s is a valve command and there is no measured steam-flow input.
#include "pts/solver/five_equation_network.hpp"
#include "pts/physics/phase_change.hpp"
#include "pts/thermo/seuif97_phase_backend.hpp"
#include "pts/thermo/seuif97_backend.hpp"
#include "circulation.hpp"
#include <algorithm>
#include <cmath>
#include <iomanip>
#include <iostream>
#include <optional>
#include <stdexcept>
#include <string>
#include <vector>
using namespace pts;
using namespace pts::solver;
namespace {
constexpr double liquid_kg = 40000.;
// Bell & Astrom, TFRT-3192, Appendix B, Bt4 (B5-B6).  The output for
// indicated level below uses the total mass actually solved by PTS.
constexpr double vf=.0015, area=27., displacement=(.015/vf)*38./(2000.*vf);
constexpr double tau=10., gain=0.0063/1e5;
class Store final : public EquationBlockDefinition, public CompiledEquationBlock {
    double cap, ua, tref, valve_p0, ce2, p_ref, ks;
    bool extended;
    EquationBlockLocation loc;
    EquationBlockDescriptor desc{
        .type_id = "p16_store",
        .variables = {{.id = "temperature", .nominal_scale = 600., .minimum = 273.,
                       .maximum = 647., .unit = "K"}},
        .equation_count = 1,
        .inputs = {{.id = "steam", .nominal_scale = 100., .minimum = 0.,
                    .maximum = 300., .default_value = 0., .unit = "kg/s"}}};
public:
    Store(double c, double g, double t, bool outputs, double p0, double power_intercept,
          double reference, double correction,
          EquationBlockLocation l = {})
        : cap(c),ua(g),tref(t),valve_p0(p0),ce2(power_intercept),
          p_ref(reference),ks(correction),extended(outputs),loc(l) {
        if(extended) {
            desc.variables.push_back({.id="steam_flow",.nominal_scale=100.,.minimum=0.,
                                      .maximum=300.,.unit="kg/s"});
            desc.variables.push_back({.id="electrical_power",.kind=EquationVariableKind::differential,
                                      .nominal_scale=100.,.minimum=0.,.maximum=300.,.unit="MW"});
            desc.equation_count=3;
        }
    }
    const EquationBlockDescriptor& descriptor() const noexcept override {return desc;}
    EquationBlockLocation location() const noexcept override {return loc;}
    void append_sparsity(EquationBlockLocation l, const DofLayout& layout,
                         std::vector<SparseEntry>& list) const override {
        if ((layout.size()!=4+desc.equation_count && !(extended && layout.size()==9))
             || l.global_variable_begin!=4 || l.global_equation_begin!=4)
            throw std::logic_error("P16 requires the store immediately after the overall volume");
        list.push_back({4,4}); list.push_back({4,0}); list.push_back({3,4});
        if(extended) {
            for (auto i:{0u,2u,5u,6u}) list.push_back({i,5});
            list.push_back({5,0}); list.push_back({6,0}); list.push_back({6,6});
        }
    }
    std::unique_ptr<CompiledEquationBlock> compile(EquationBlockLocation l,
            const CscPattern&) const override {return std::make_unique<Store>(cap,ua,tref,extended,valve_p0,ce2,p_ref,ks,l);}
    void initialize_inputs(const core::ModelState&,std::span<double> a) const override {a[0]=0.;}
    bool input_is_valid(std::size_t i,double q) const noexcept override {
        return i==0 && q>=0. && q<=300.;
    }
    void update_scales(const core::ModelState&,double,std::span<double> r,
                       std::span<double> c) const override {
        r[4]=600.; c[4]=600.;
        if(extended) r[5]=r[6]=c[5]=c[6]=100.;
    }
    void accumulate_flow_local_loss(const core::ModelState&,std::span<double>) const override {}
    bool state_is_valid(const core::ModelState& s) const noexcept override {
        return s.device_values[0]>273. && s.device_values[0]<647. &&
               (!extended || (s.device_values[1]>0. && s.device_values[2]>0.));
    }
    void assemble(const EquationBlockAssemblyContext& ctx,SparseSystem& s) const override {
        const auto& sat=ctx.node_saturation_properties[0];
        const double t=ctx.candidate.device_values[0];
        const auto jac = [&](std::size_t i,std::size_t j,double v){
            s.add_jacobian(s.jacobian_slot(i,j),v);
        };
        s.add_residual(4,t-sat.temperature_k);
        jac(4,4,1.); jac(4,0,-sat.d_temperature_d_pressure);
        s.add_residual(3,cap*(t-ctx.previous.device_values[0])/ctx.step_s+ua*(t-tref));
        jac(3,4,cap/ctx.step_s+ua);
        const auto& z=ctx.candidate.nodes[0];
        const double q=extended ? ctx.candidate.device_values[1] : ctx.inputs[0];
        s.add_residual(2,q*z.vapor_enthalpy_j_kg);
        jac(2,2,q);
        if(extended) {
            // In valve mode ctx.inputs[0] is the flow at reference pressure.
            const double dp=valve_p0>0. ? ctx.inputs[0]/valve_p0 : 0.;
            // With a transducer model the input is a recorded signal.
            // Its pressure compensation uses only the current PTS unknown.
            s.add_residual(5,q-(valve_p0>0. ? dp*z.pressure_pa : ctx.inputs[0])
                           -ks*(z.pressure_pa-p_ref));
            jac(5,5,1.); jac(5,0,-dp-ks);
            s.add_residual(0,q);
            jac(0,5,1.); jac(2,5,z.vapor_enthalpy_j_kg);
            const double power=ctx.candidate.device_values[2];
            const double work=ce2+gain*z.pressure_pa;
            s.add_residual(6,tau*(power-ctx.previous.device_values[2])/ctx.step_s+power-q*work);
            jac(6,6,1.+tau/ctx.step_s); jac(6,5,-work); jac(6,0,-q*gain);
        }
    }
};
struct Record { double time,fuel,steam,water; };
}
int main(int argc,char** argv) try {
    const bool dynamic=argc==17;
    if (argc<6 || (argc>9 && !dynamic)) throw std::runtime_error("p16 cap_MJ_per_K steps_per_s ramp_01 heat_factor UA_kW_per_K [flow|valve [ce2 [ks_per_MPa [Vr Ad Adc Td Vsd_ref fw_degC water_m3_or_0 init_mode]]]]");
    const bool extended=argc>=7;
    // TFRT-3191 D-4 overrides the generic Bt4 power coefficient for D105A.
    const double ce2=argc>=8 ? std::stod(argv[7]) : .5;
    if(!(ce2>0. && ce2<1.)) throw std::runtime_error("bad power coefficient");
    const bool valve=extended && std::string(argv[6])=="valve";
    const double ks=argc>=9 ? std::stod(argv[8])/1.e6 : 0.;
    if(ks<0. || (valve && ks!=0.)) throw std::runtime_error("correction only allowed on flow signal");
    if(extended && !valve && std::string(argv[6])!="flow") throw std::runtime_error("unknown mode");
    double cap=std::stod(argv[1])*1e6;
    int n=std::stoi(argv[2]);
    bool ramp=std::stoi(argv[3])!=0;
    double heat_factor=std::stod(argv[4]);
    double ua=std::stod(argv[5])*1e3;
    if (ua<0. || n<1 || n>100 || cap<0.) throw std::runtime_error("invalid setting");
    double p[3];
    for (auto& x:p) if (!(std::cin>>x)) throw std::runtime_error("missing initial pressure");
    double power0=0.,level0=0.,u0=0.,slope=0.;
    if (extended && !(std::cin>>power0>>level0>>u0>>slope)) throw std::runtime_error("missing output initial conditions");
    std::vector<Record> data;
    Record r{};
    while (std::cin>>r.time>>r.fuel>>r.steam>>r.water) {
        if ((!data.empty() && data.back().time>=r.time) || r.fuel<=0. || r.water<=0. || r.steam<=0.)
            throw std::runtime_error("bad boundary input");
        data.push_back(r);
    }
    if ((data.size()!=21 && data.size()!=32) || data[0].time!=30 || data[1].time!=60 || data[2].time!=90 ||
        data.back().time!=(data.size()==21?690:1080)) throw std::runtime_error("wrong sample grid");
    thermo::Seuif97PhaseBackend ph;
    const auto sat=ph.evaluate_saturation(p[2]);
    const double vr=dynamic?std::stod(argv[9]):38., V=51.+vr;
    const double tf=dynamic?std::stod(argv[14])+273.15:573.15;
    const double water=dynamic?std::stod(argv[15]):0.;
    if (dynamic && !(tf<sat.temperature_k && tf>273.15 && vr>0. && water>=0. && water<V))
        throw std::runtime_error("invalid initialization");
    const double hf=thermo::Seuif97Backend{}.evaluate(
        thermo::PressureTemperaturePoint{p[2],tf}).specific_enthalpy_j_kg;
    const double ml0=water>0.?water*sat.liquid_density_kg_m3:liquid_kg;
    const double a=1.-ml0/(V*sat.liquid_density_kg_m3);
    const double m0=ml0+V*a*sat.vapor_density_kg_m3;
    auto energy=[&](double m,double pressure) {
        const auto s=ph.evaluate_saturation(pressure);
        double v=(V*s.liquid_density_kg_m3-m)/(s.liquid_density_kg_m3-s.vapor_density_kg_m3);
        if (v<0 || v>V) throw std::runtime_error("prehistory inventory invalid");
        double mg=v*s.vapor_density_kg_m3;
        return mg*s.vapor_enthalpy_j_kg+(m-mg)*s.liquid_enthalpy_j_kg-pressure*V
            +cap*(s.temperature_k-sat.temperature_k);
    };
    double fuel0=0., net=0., loss=0., tref=0.;
    for(int i=0;i<3;++i) {
        double weight=i==1?.5:.25;
        tref+=weight*ph.evaluate_saturation(p[i]).temperature_k;
        fuel0+=weight*data[i].fuel;
        const double exit=data[i].steam+ks*(p[i]-p[2]);
        net+=weight*(data[i].water-exit);
        loss+=weight*(exit*ph.evaluate_saturation(p[i]).vapor_enthalpy_j_kg-data[i].water*hf);
    }
    const double q0=(energy(m0,p[2])-energy(m0-60.*net,p[0]))/60.+loss;
    const double steam0=data[2].steam;
    if(valve) {
        for(std::size_t j=3;j<data.size();++j)
            data[j].steam=steam0*(1.+slope*(data[j].steam-u0));
    }
    BasicNetworkModel netw;
    netw.nodes.push_back({.volume_m3=V});
    netw.phase_change={.enabled=true,.evaporation_relaxation_s=.05,.condensation_relaxation_s=.05};
    netw.equation_blocks.push_back(std::make_shared<Store>(cap,ua,tref,extended,valve?p[2]:0.,ce2,p[2],ks));
    core::ModelState state;
    state.nodes.push_back({p[2],a,sat.vapor_enthalpy_j_kg,sat.liquid_enthalpy_j_kg});
    state.device_values.push_back(sat.temperature_k);
    if(extended) {
        state.device_values.push_back(steam0);
        state.device_values.push_back(power0);
    }
    p16drum::Geometry geometry{V,vr,20.,cap,ua,tref,hf};
    std::optional<p16drum::Audit> audit;
    double initial_head=0.;
    if(dynamic) {
        geometry.area=std::stod(argv[10]); geometry.adc=std::stod(argv[11]);
        geometry.td=std::stod(argv[12]); geometry.reference=std::stod(argv[13]);
        if(!(geometry.area>0. && geometry.adc>0. && geometry.td>0. && geometry.reference>0.))
            throw std::runtime_error("invalid circulation parameters");
        const int init=std::stoi(argv[16]);
        if (init==2) {
            // Synthetic equilibrium check only. At finite phase relaxation
            // exactly saturated liquid would initially produce zero steam.
            if(p[0]!=p[2] || data[2].water!=steam0) throw std::logic_error("not stationary");
            auto& z=state.nodes[0];
            const auto vapor=ph.evaluate({thermo::Phase::vapor,p[2],sat.vapor_enthalpy_j_kg});
            double lo=sat.liquid_enthalpy_j_kg, hi=lo+2000.;
            for(int i=0;i<50;++i) {
                z.liquid_enthalpy_j_kg=(lo+hi)*.5;
                auto liquid=ph.evaluate({thermo::Phase::liquid,p[2],z.liquid_enthalpy_j_kg});
                const double q=V*physics::evaluate_phase_change({z,vapor,liquid,sat,netw.phase_change,1./n}).mass_transfer_kg_m3_s;
                if(q<steam0) lo=z.liquid_enthalpy_j_kg;
                else hi=z.liquid_enthalpy_j_kg;
            }
        } else if(init!=0 && init!=1) throw std::runtime_error("invalid initial state mode");
        const auto [x,vs]=p16drum::initial(geometry,sat,
            q0*heat_factor*data[2].fuel/fuel0-ua*(sat.temperature_k-tref),data[2].water,
            a,init==1 ? ph.evaluate_saturation(p[0]):sat);
        initial_head=p16drum::head(geometry,sat,a,x,vs);
        audit.emplace(geometry,sat,x,vs);
        state.device_values.push_back(x);
        state.device_values.push_back(vs);
        netw.equation_blocks.push_back(std::make_shared<p16drum::Circulation>(geometry));
    }
    NetworkStepSettings opt;
    opt.outer_step_s=1./n;
    opt.deadline_s=2.;
    opt.allowed_substep_count=1;
    opt.max_newton_iterations=16;
    opt.residual_tolerance=1e-9;
    FiveEquationNetworkStepper solver(netw);
    solver.prepare(state,opt.outer_step_s);
    auto inventory=[&]() {
        const auto& z=state.nodes[0];
        double mg=V*z.void_fraction*ph.evaluate({thermo::Phase::vapor,z.pressure_pa,z.vapor_enthalpy_j_kg}).density_kg_m3;
        double ml=V*(1.-z.void_fraction)*ph.evaluate({thermo::Phase::liquid,z.pressure_pa,z.liquid_enthalpy_j_kg}).density_kg_m3;
        return std::pair{mg+ml,mg*z.vapor_enthalpy_j_kg+ml*z.liquid_enthalpy_j_kg
                    -z.pressure_pa*V+cap*(state.device_values[0]-sat.temperature_k)};
    };
    const auto [mi,ui]=inventory();
    double dm=0.,du=0.,err_m=0.,err_u=0.;
    std::cout<<std::setprecision(15)<<q0<<' '<<hf<<' '<<mi<<' '<<a<<'\n';
    std::size_t j=3;
    for(int k=1;k<=(data.back().time-90)*n;++k) {
        double mid=90.+(k-.5)/n;
        while (data[j].time<mid) ++j;
        const auto &l=data[j-1], &h=data[j];
        double f=(mid-l.time)/(h.time-l.time);
        double steam=l.steam+f*(h.steam-l.steam);
        if (!ramp && (l.time==90 || l.time==390 || l.time==690 || l.time==870)) steam=mid<l.time+30?l.steam:h.steam;
        double fw=l.water+f*(h.water-l.water);
        double q=q0*heat_factor*(l.fuel+f*(h.fuel-l.fuel))/fuel0;
        solver.set_node_source(0,{extended?0.:-steam,fw,0.,q+fw*hf});
        solver.set_equation_block_input(0,0,steam);
        if(dynamic) {
            solver.set_equation_block_input(1,0,q*1.e-6);
            solver.set_equation_block_input(1,1,fw);
        }
        auto result=solver.step(state,opt);
        if (result.report.status!=runtime::StepStatus::committed || result.approximate_committed ||
            solver.phase_modes()[0]!=PhaseMode::two_phase) {
            std::cerr<<"failed near "<<mid<<" s, "<<network_failure_kind_id(result.failure_kind)
                     <<" alpha="<<state.nodes[0].void_fraction<<" p="<<state.nodes[0].pressure_pa<<'\n';
            return 2;
        }
        if(extended) steam=state.device_values[1];
        dm+=(fw-steam)/n;
        du+=(q-ua*(state.device_values[0]-tref)+fw*hf-steam*state.nodes[0].vapor_enthalpy_j_kg)/n;
        auto [m,u]=inventory();
        err_m=std::max(err_m,std::abs(m-mi-dm)/mi);
        err_u=std::max(err_u,std::abs(u-ui-du)/ui);
        const int t=90+k/n;
        double dynamic_level=0.;
        if(dynamic) {
            const auto& z=state.nodes[0];
            const auto now=ph.evaluate_saturation(z.pressure_pa);
            audit->check(geometry,now,z.void_fraction,state.device_values[3],state.device_values[4],
                         q-ua*(state.device_values[0]-tref),fw,1./n);
            dynamic_level=level0+1000.*(p16drum::head(geometry,now,
                z.void_fraction,state.device_values[3],state.device_values[4])-initial_head);
        }
        const bool transition=extended && k%n==0 &&
            (t==121 || t==421 || t==721 || t==901 || t==130 || t==430 || t==730 || t==910);
        if (k%(30*n)==0 || transition) {
            std::cout<<90+k/n<<' '<<state.nodes[0].pressure_pa;
            if(extended) {
                const double level=dynamic?dynamic_level:level0+1000.*vf/area*(m-mi+displacement*(steam-steam0));
                std::cout<<' '<<steam<<' '<<state.device_values[2]<<' '<<level<<' '<<m-mi;
            }
            std::cout<<'\n';
        }
    }
    std::cout<<err_m<<' '<<err_u;
    if (audit) std::cout<<' '<<audit->watts<<' '<<audit->kg_s;
    std::cout<<'\n';
    return 0;
} catch(const std::exception& ex) {std::cerr<<ex.what()<<'\n';return 1;}
