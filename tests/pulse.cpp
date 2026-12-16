#include <eonwave/pulse.hpp>
#include <algorithm>
#include <cmath>
#include <iostream>
#include <numbers>
#include <stdexcept>

using namespace eon::wave;
namespace {
void check(bool ok,const char* why) {
    if (!ok) throw std::runtime_error(why);
}
void near(double actual, double ref, double tol=1e-9) {
    if (!(std::abs(actual-ref)<=tol)) {
        std::cerr<<"expected "<<ref<<", received "<<actual<<'\n';
        throw std::runtime_error("beat mismatch");
    }
}
constexpr double dt=.002;
Series pulse() {
    // Two visible systolic peaks, one notch and a smaller diastolic peak.
    Series p;
    const std::vector<std::pair<int,double>> points{
        {0,0},{25,0},{75,3200},{95,2900},{115,4000},{185,1600},{205,1900},{500,0}};
    for (std::size_t j=1; j<points.size(); ++j) {
        auto [a,pa]=points[j-1];
        auto [b,pb]=points[j];
        for (int i=a; i<b; ++i) p.push_back(10000+std::lerp(pa,pb,(i-a)/double(b-a)));
    }
    return p;
}
Beat analyze_signal(const Series& p, double direction=1) {
    Series u;
    for (double v:p) u.push_back(.02+direction*(v-10000)/5300);
    return analyze_beat(p,u,dt,1060,5);
}
void landmarks() {
    auto p=pulse();
    auto beat=analyze_signal(p);
    auto& r=beat.pulse;
    near(r.period_s,1);
    near(r.dbp,10000);
    near(r.sbp,14000);
    near(r.pp,4000);
    near(r.max_dp_dt,32000);
    near(r.peak_s.value(),.23);
    near(r.foot_s.value(),.05);
    near(r.notch_s.value(),.37);
    near(r.p1_s.value(),.15);
    near(r.p2_s.value(),.23);
    near(r.augmentation_pa.value(),800);
    near(r.aix.value(),.2);
    near(r.c_sos.value(),5);
    near(r.c_pu.value(),5);
    near(r.pu_r2.value(),1);
    near(r.early_wi_ratio.value(),0);
    for (auto& v:beat.waves) {
        near(v.dp_backward,0);
        near(v.intensity,v.forward+v.backward);
    }
    auto backward=analyze_signal(p,-1);
    check(!backward.pulse.c_pu,"reject negative slope");
    check(!backward.pulse.early_wi_ratio,"suppress vanishing forward denominator");
    for (auto& v:backward.waves) near(v.dp_forward,0);
    auto no_velocity=analyze_beat(p,Series(500,0),dt,1060,5);
    check(!no_velocity.pulse.c_sos && !no_velocity.pulse.c_pu,"zero velocity");
    auto flat=analyze_signal(Series(500,1e4));
    check(!flat.pulse.aix && !flat.pulse.foot_s && !flat.pulse.c_sos,"flat signal");
    check(!transit(flat,beat,.3).correlation,"flat correlation");
    // A single systolic maximum cannot identify P1 and P2.
    for (int i=25;i<=115;++i) p[i]=10000+(i-25)*4000./90;
    auto single=analyze_signal(p);
    check(!single.pulse.aix && single.pulse.notch_s,"unresolved pair");
}

void area_loops() {
    auto p=pulse();
    const double rho=1050,c=5,area=2e-4;
    Series a,q;
    for (double v:p) {
        double u=(v-10000)/(rho*c);
        a.push_back(area*std::exp(u/c));
        q.push_back(u*a.back());
    }
    auto b=analyze_flow_beat(p,q,a,dt,rho,7);
    near(b.pulse.c_pu.value(),c);
    near(b.pulse.early_wi_ratio.value(),std::pow((7-c)/(7+c),2));
    near(b.area_loops->ln_du.speed_m_s.value(),c);
    near(b.area_loops->mean_pu_ln_du.value(),c);
    // The supplied speed (7), not the estimated one (5), sets separation.
    near(b.waves[40].dp_backward,.5*(p[40]-p[39])*(1-7/c));
    double mean_radius=0;
    for (std::size_t i=0;i<p.size();++i) {
        a[i]=area*(1+(p[i]-10000)/(rho*c*c));
        q[i]=c*(a[i]-area);
        mean_radius+=std::sqrt(a[i])/p.size();
    }
    const double expected=c*mean_radius/std::sqrt(area);
    for (auto* x:{&a,&q,&p}) std::rotate(x->begin(),x->begin()+40,x->end());
    for (bool smooth:{false,true}) {
        b=analyze_flow_beat(p,q,a,dt,rho,c,smooth);
        const auto& fit=b.area_loops.value();
        check(b.pulse.pu_start+b.pulse.pu_points>p.size(),"PU window crosses zero");
        near(fit.qa.speed_m_s.value(),c);
        near(fit.qa.r2.value(),1);
        near(fit.d2p.speed_m_s.value(),expected,1e-6);
        near(fit.d2p_cycle.speed_m_s.value(),expected,1e-6);
    }
    for (double& x:q) x=-x;
    auto reverse=analyze_flow_beat(p,q,a,dt,rho,c).area_loops.value();
    check(!reverse.qa.speed_m_s && !reverse.ln_du.speed_m_s && !reverse.mean_pu_ln_du,
          "negative slopes must not yield speeds");
    near(reverse.d2p.speed_m_s.value(),expected);
    auto constant=analyze_flow_beat(p,q,Series(p.size(),area),dt,rho,c).area_loops.value();
    check(!constant.qa.speed_m_s && !constant.ln_du.speed_m_s && !constant.d2p.speed_m_s
          && !constant.d2p_cycle.speed_m_s,"constant area cannot resolve a loop");
    for (auto bad:{Series(7,area),Series(p.size(),0.),Series(p.size(),-area)}) {
        try {
            (void)analyze_flow_beat(p,q,bad,dt,rho,c);
            throw std::runtime_error("bad area accepted");
        } catch (const std::invalid_argument&) {}
    }
}

void pressure_only() {
    auto p=pulse();
    auto raw=analyze_pressure(p,dt);
    auto filtered=analyze_pressure(p,dt,false,.032);
    check(filtered.candidate.method=="two_peaks" && filtered.candidate.window_samples==17,
          "retain strict landmarks");
    near(filtered.aix.value(),filtered.candidate.aix.value());
    near(filtered.sbp,raw.sbp);
    near(filtered.map,raw.map);
    check(!raw.candidate.aix && !filtered.c_sos && !filtered.c_pu,"no velocity inference");
    // Two smooth increases separated by a shoulder, without a local maximum.
    for (std::size_t j=0; j<p.size(); ++j) {
        const double t=j*dt;
        auto sigmoid=[&](double x) {return 1./(1.+std::exp(-x/.012));};
        p[j]=10000+3200*sigmoid(t-.08)+800*sigmoid(t-.18)-4000*sigmoid(t-.32);
    }
    auto shoulder=analyze_pressure(p,dt,false,.032);
    check(!shoulder.aix && shoulder.candidate.method=="sg_early_shoulder","early shoulder");
    near(shoulder.candidate.aix.value(),.20,.05);
    std::rotate(p.begin(),p.begin()+80,p.end());
    auto shifted=analyze_pressure(p,dt,false,.032);
    near(shifted.candidate.aix.value(),shoulder.candidate.aix.value());
    near(std::remainder(*shifted.candidate.p1_s-*shoulder.candidate.p1_s+.16,1),0);
    auto flat=analyze_pressure(Series(500,1.e4),dt,false,.032);
    check(!flat.candidate.aix,"flat shoulder");
    for (double window:{-.1,.001,.4}) {
        try {
            (void)analyze_pressure(p,dt,false,window);
            throw std::runtime_error("bad SG window accepted");
        } catch (const std::invalid_argument&) {}
    }
}
void events() {
    // Known pressure increments including a forward compression across phase zero.
    Series f(20,0), b(20,0);
    f[19]=10; f[0]=20; f[1]=10; f[5]=-40;
    b[1]=20; b[2]=10; b[10]=-30;
    Series p(20), u(20);
    double pf=0,pb=0;
    for (int j=0; j<20; ++j) {
        pf+=f[j]; pb+=b[j];
        p[j]=10000+pf+pb;
        u[j]=(pf-pb)/5300;
    }
    auto beat=analyze_beat(p,u,.01,1060,5);
    auto list=wave_events(beat,.01);
    check(list.size()==4,"one event of each type");
    check(list[0].type=="BCW" && list[1].type=="FEW" &&
          list[2].type=="BEW" && list[3].type=="FCW","wave labels");
    auto& e=list[3];
    check(e.wraps && e.intervals==3,"wrap once");
    near(e.start_s,.18);
    near(e.end_s,.01);
    near(e.duration_s,.03);
    near(e.peak_s,0);
    near(e.delta_p_pa,40);
    near(e.peak_wi,400/5300./.0001);
    near(e.integral_wi,600/5300./.01);
    near(list[0].integral_wi,-500/5300./.01);
    near(list[1].delta_p_pa,-40);
    near(list[2].peak_wi,-900/5300./.0001);
    check(wave_events(beat,.75).size()==1,"global threshold");
    check(wave_events(analyze_signal(Series(32,10000)),.01).empty(),"flat events");
}

void retry_foot() {
    auto p=pulse();
    p[115]=16000; // force the largest positive derivative at a late spike
    auto r=analyze_pressure(p,dt);
    check(r.foot_method=="initial_rise","initial upstroke fallback");
    near(*r.foot_s,.05);
    check(r.max_dp_dt>1e5,"retain maximum derivative");
}
void delays() {
    auto p=pulse();
    std::rotate(p.begin(),p.begin()+35,p.end()); // foot near the cycle boundary
    auto up=analyze_signal(p);
    std::rotate(p.begin(),p.end()-25,p.end());
    for (auto& x:p) x=.8*x+500;
    auto down=analyze_signal(p);
    auto t=transit(up,down,.25);
    near(t.foot_delay_s.value(),.05);
    near(t.foot_pwv.value(),5);
    near(t.correlation_delay_s.value(),.05);
    near(t.correlation_pwv.value(),5);
    near(t.correlation.value(),1);
    near(t.pp_ratio.value(),.8);
    auto reversed=transit(down,up,.25);
    near(reversed.correlation_delay_s.value(),-.05);
    check(!reversed.foot_pwv && !reversed.correlation_pwv,"reverse path");
    auto uncertain=transit(up,down,.25,.06);
    check(!uncertain.correlation_pwv && !uncertain.foot_pwv,"timing uncertainty");
    Series repeated=p;
    repeated.insert(repeated.end(),p.begin(),p.end());
    auto twice=analyze_signal(repeated);
    auto ambiguous=transit(twice,twice,.2);
    check(ambiguous.ambiguous && !ambiguous.correlation_pwv,"alias detection");
    // Fractional sample offset and long-cycle averaging.
    Series x,y;
    for (int i=0;i<5000;++i) {
        x.push_back(1e4+1e3*std::sin(2*std::numbers::pi*i/5000));
        y.push_back(1e4+1e3*std::sin(2*std::numbers::pi*(i-25.25)/5000));
    }
    auto sub=transit(analyze_signal(x),analyze_signal(y),.2525);
    near(sub.correlation_delay_s.value(),.0505,1e-7);
}
} // namespace
int main() {
    landmarks();
    area_loops();
    pressure_only();
    events();
    retry_foot();
    delays();
}
