// Exercise public headers through find_package, without private source includes.
#include <eonwave/graph.hpp>
#include <eonwave/opening.hpp>
#include <eonwave/opening_law.hpp>
#include <eonwave/dispersive.hpp>
#include <eonwave/harmonic_cycle.hpp>
#include <eonwave/harmonic_balance.hpp>
#include <eonwave/periodic.hpp>
#include <eonwave/observation.hpp>
#include <eonwave/pressure_pair.hpp>
#include <eonwave/pulse.hpp>
#include <eonwave/shear.hpp>
#include <eonwave/second_order.hpp>
#include <eonwave/third_order.hpp>
#include <eonwave/separation.hpp>
#include <eonwave/wall.hpp>
#include <cmath>
#include <numbers>

int main() {
    using namespace eon::wave;
    const auto timing=foot_transit({0,.8,.002,.799},{.05,.802,.002,.001},.26,.8,.001);
    if (!timing.speed_m_s || std::abs(*timing.speed_m_s-5.)>1.e-12 ||
        !timing.min_speed_m_s || !timing.max_speed_m_s) return 33;
    constexpr auto area=std::numbers::pi*1.e-4;
    constexpr auto dt=1./32;
    Series t(32),a(32,12000.),b(32,11000.),u(32,.5);
    for (std::size_t j=0;j<t.size();++j) t[j]=j*dt;
    const auto fit=fit_observations(t,a,1.,4);
    const auto score=compare_observations(t,a,1.,fit.modes,ObservedField::pressure,true);
    if (observation_changes(t,a,1.,fit.modes,fit.modes,ObservedField::pressure).at(0).rmse!=0.) return 35;
    if (!score.clock || observation_range({&*score.clock,1},.002).maximum!=0.) return 20;
    auto pressure=analyze_pressure_pair(t,a,b,1.,.01,20.);
    if (fit_wall(a,u,dt,area,1060.,10).status!="flat_pressure") return 19;
    if (pwdb_landmarks(a).status!="flat" ||
        pwdb_landmarks(a,{PwdbFilter::kaiser}).filter!="kaiser2") return 18;
    if (pressure.lower_bound_pa!=980. || pressure.direction!="positive") return 1;
    const Station measurement{"tube",{},0.,{area,5.,"test"},{}};
    const auto steady=analyze(t,a,Series(32,1.e-6),measurement.vessel);
    const auto ac=separate_dispersive(steady,measurement,{1060.,.004});
    if (ac.modes.size()!=15 || ac.pf_rms_pa!=0. || ac.modes.front().reflection) return 16;
    if (estimate_load(ac.modes.front(),.05,steady.z).impedance) return 17;
    auto shear=wall_shear(u,dt,area,1060.,.004,10);
    if (std::abs(shear.womersley.tawss_pa-.8)>1.e-12) return 2;
    Graph graph;
    graph.nodes={"input","output"};
    graph.links={{"shunt","input","output",1.e7}};
    graph.loads={{"output",1.e7,9.e7,1.e-9}};
    std::vector<std::vector<Complex>> injection{{1.e-6,0.}};
    const std::vector<Orifice> losses{{"shunt",2.e-5,.8}};
    auto response=solve_graph_cycle(graph,1.,injection,losses);
    const HarmonicCycle grid(1.,32,Series{0.});
    const std::vector<Complex> q{response.bins[0].response.links[0].exchange};
    if (std::abs(grid.flow(q).net_m3-1.e-6)>1.e-17) return 3;
    if (std::abs(4.*rectangular_impedance(0.,4.,1.,1.,1.)-7.11353844239057)>1.e-12) return 6;
    injection.resize(3,std::vector<Complex>(2));
    injection.back()[0]=2.e-6;
    auto sampled=solve_graph_cycle(graph,1.,injection,losses,1.e8,{TimeSymbol::backward_euler,4});
    const HarmonicCycle discrete(1.,4,Series{0.,2.},CycleSampling::step_values);
    const std::vector<Complex> stepped{sampled.bins[0].response.links[0].exchange,
                                      sampled.bins[2].response.links[0].exchange};
    if (std::abs(discrete.flow(stepped).reverse_m3-.5e-6)>1.e-17) return 7;
    LinearModel model;
    model.viscosity=.004;
    model.friction=Friction::womersley;
    const Vessel vessel{area,5.,"known"};
    const std::vector<Station> reference{{"input",{},0.,vessel,{}},{"output",0,.1,vessel,{}}};
    auto tree=reference;
    const Series drive(32,1.e-6);
    auto wall=linearize_mean_wall(tree,graph.loads,drive,dt,model,0.);
    if (wall.relative_residual>1.e-10 || tree[1].vessel.speed_m_s<=vessel.speed_m_s) return 4;
    auto solution=solve_periodic(tree,graph.loads,drive,dt,10,model);
    model.friction=Friction::fixed_profile;
    auto quadratic=solve_second_order(tree,graph.loads,drive,dt,10,model);
    auto cubic=solve_third_order(tree,graph.loads,drive,dt,10,model);
    auto balance=solve_harmonic_balance(tree,graph.loads,drive,dt,10,model,{.probe_tail=true});
    if (balance.budgets.size()!=1 || balance.tail.size()!=10 ||
        balance.port_powers.size()!=2 || !balance.port_powers[1].rcr ||
        !(balance.port_powers[1].total_w()>0.) ||
        balance.budgets.front().speed_upper>=1. || balance.verification.relative_residual>1.e-9 ||
        balance.endpoints(1,true).end.area_m2.size()!=drive.size()) return 34;
    if (cubic.bins.size()!=11 || cubic.second.product_samples<=40 ||
        cubic.endpoints(1,true).end.area_m2.size()!=drive.size()) return 32;
    if (std::abs(quadratic.signals(0).second[0]-drive[0])>1.e-17) return 8;
    if (quadratic.endpoints(1,true).end.area_m2.size()!=drive.size() ||
        solution.endpoints(1).end.flow_m3_s.size()!=drive.size()) return 9;
    DispersiveSettings settings;
    settings.probe="output";
    settings.shifted_cq=true;
    // The reference tube has exactly 10 steps to the midpoint. The
    // pressurized working tree was updated in place and travels faster.
    auto trace=track_dispersive(reference,graph.loads,drive,.001,settings);
    if (std::abs(trace.conduit.q[9])>1.e-16 ||
        std::abs(trace.conduit.q[10]-drive[0])>1.e-16) return 10;
    const double steps_to_probe=.05/(tree[1].vessel.speed_m_s*.001);
    if (!(steps_to_probe>9 && steps_to_probe<10)) return 14;
    auto shifted=track_dispersive(tree,graph.loads,drive,.001,settings);
    const auto leading=drive[0]*std::exp(-1.5*(steps_to_probe-9.));
    if (std::abs(shifted.conduit.q[8])>1.e-16 ||
        std::abs(shifted.conduit.q[9]-leading)>1.e-16) return 15;
    const std::vector<OpeningStep> steps{{1.,1.e-6,1.e-6,0.,{1.e-7,0.,0.},{1.e-7,0.,0.},{}}};
    const auto opening=audit_opening(steps,1.,1,1);
    if (opening.direction!="forward" || !opening.critical_rtol ||
        audit_opening(steps,1.,1,1,1.e-15,*opening.critical_rtol).direction!="unresolved") return 11;
    const std::vector<OpeningSummary> levels{opening,opening};
    if (compare_openings(levels).direction!="forward") return 12;
    auto local=fit_opening_law(Series{1.,1.,1.,1.},Series{2.,3.,1.,0.},Series{2.,3.,1.,0.});
    if (local.rank!=3 || std::abs(local.resistance_pa_s_m3.value()-1.)>1.e-12) return 13;
    return solution.bins.size()==11 ? 0 : 5;
}
