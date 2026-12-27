#include <eonwave/pulse.hpp>
#include "../src/signal.hpp"
#include <algorithm>
#include <cmath>
#include <iostream>
#include <limits>
#include <numeric>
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
Series shape(const std::vector<std::pair<int,double>>& points) {
    Series p;
    for (std::size_t j=1; j<points.size(); ++j) {
        auto [a,pa]=points[j-1];
        auto [b,pb]=points[j];
        for (int i=a; i<b; ++i) p.push_back(10000+std::lerp(pa,pb,(i-a)/double(b-a)));
    }
    return p;
}
Series pulse() {
    // Two visible systolic peaks, one notch and a smaller diastolic peak.
    return shape({{0,0},{25,0},{75,3200},{95,2900},{115,4000},{185,1600},{205,1900},{500,0}});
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

void phase_origin() {
    // The first two peaks have a quantized plateau. There is no
    // diastolic rebound to identify the notch under the strict rules.
    auto pair=shape({{0,0},{25,0},{75,3200},{76,3200},{95,2900},{115,4000},{118,4000},{500,0}});
    auto negative=shape({{0,0},{25,0},{75,4000},{95,2850},{115,3200},{500,0}});
    auto triple=shape({{0,0},{25,0},{60,3150},{78,2510},{97,3600},{110,3190},{131,4000},{500,0}});
    auto a=analyze_pressure(pair,dt,false,.032);
    auto b=analyze_pressure(negative,dt,false,.032);
    auto c=analyze_pressure(triple,dt,false,.032);
    check(!a.aix && a.candidate.method=="sg_pair" && a.candidate.aix.value()>0.,"positive SG pair");
    check(!b.aix && b.candidate.method=="sg_pair" && b.candidate.aix.value()<0.,"negative SG pair");
    check(!c.aix && !c.candidate.aix && c.candidate.method=="ambiguous","three peak ambiguity");
    near(a.peak_s.value(),.23);
    // Equal slopes on distinct parts of a rise. Starting a file in the
    // second part must not change the tangent intercept or the PU window.
    auto tied=shape({{0,0},{25,0},{45,1000},{65,1400},{117,4000},{500,0}});
    auto strict=pulse();
    strict[116]=strict[115];
    for (auto p:{pair,negative,triple,tied,strict}) {
        auto analyze=[&] {
            Series u(p.size());
            for (std::size_t i=0;i<p.size();++i) u[i]=.04+(p[i]-10000)/5300.;
            return analyze_beat(p,u,dt,1060,5,false,.032);
        };
        const auto ref=analyze().pulse;
        for (std::size_t k=1;k<=p.size();++k) {
            std::rotate(p.begin(),p.begin()+1,p.end());
            const auto beat=analyze();
            const auto& x=beat.pulse;
            check(beat.pressure==p && x.morphology==ref.morphology && x.foot_method==ref.foot_method
                  && x.candidate.method==ref.candidate.method && x.aix==ref.aix && x.candidate.aix==ref.candidate.aix,
                  "cyclic landmark invariance");
            auto phase=[&](Scalar t,Scalar target) {
                check(t.has_value()==target.has_value(),"missing phase");
                if (t) near(std::remainder(*t+k*dt-*target,1.),0.,2.e-14);
            };
            phase(x.foot_s,ref.foot_s); phase(x.peak_s,ref.peak_s); phase(x.notch_s,ref.notch_s);
            phase(x.p1_s,ref.p1_s); phase(x.p2_s,ref.p2_s);
            phase(x.candidate.p1_s,ref.candidate.p1_s);
            phase(x.candidate.p2_s,ref.candidate.p2_s);
            check(x.pu_points==ref.pu_points && (!x.pu_points || (x.pu_start+k)%p.size()==ref.pu_start),
                  "cyclic PU fit window");
            if (ref.c_pu) near(x.c_pu.value(),*ref.c_pu);
        }
    }
    auto repeat=pair;
    repeat.insert(repeat.end(),pair.begin(),pair.end());
    const auto twice=analyze_pressure(repeat,dt,false,.032);
    check(twice.morphology=="repeated_cycle" && !twice.peak_s && !twice.foot_s &&
          !twice.candidate.aix && twice.pp==a.pp,"two complete beats have no unique origin");
    // Compare with enumeration of every rotation for every nonconstant
    // binary sequence of the smallest accepted length.
    Series q(16);
    for (unsigned bits=1;bits<65535;++bits) {
        unsigned best=bits,origin=0,ties=1;
        for (unsigned i=0;i<16;++i) {
            q[i]=10000.+((bits>>(15-i))&1);
            if (!i) continue;
            const unsigned rotation=((bits<<i)&65535)|(bits>>(16-i));
            if (rotation<best) {best=rotation;origin=i;ties=1;}
            else if (rotation==best) ++ties;
        }
        const auto r=analyze_pressure(q,dt);
        if (ties>1) check(!r.peak_s && r.morphology=="repeated_cycle","subperiod detection");
        else {
            while (q[origin]==10000.) origin=(origin+1)%16;
            near(r.peak_s.value(),origin*dt,1.e-14);
        }
    }
}

void retry_foot() {
    auto p=pulse();
    p[115]=16000; // force the largest positive derivative at a late spike
    auto r=analyze_pressure(p,dt);
    check(r.foot_method=="initial_rise","initial upstroke fallback");
    near(*r.foot_s,.05);
    check(r.max_dp_dt>1e5,"retain maximum derivative");
}
void local_clocks() {
    // Each foot lies near its own time zero. Moving both clocks together
    // leaves the delay unchanged, as does reversing the common-period cut.
    FootClock a{.030,.798,.002,.797},b{.082,.802,.004,.003};
    auto t=foot_transit(a,b,.28,.800,.001);
    check(t.status=="resolved" && t.range_status=="resolved","two local clocks");
    near(t.delay_s.value(),.056);
    near(t.speed_m_s.value(),5.);
    near(t.min_speed_m_s.value(),.28/.057);
    near(t.max_speed_m_s.value(),.28/.055);
    const auto back=foot_transit(b,a,.28,.800);
    near(back.delay_s.value(),-.056);
    check(!back.speed_m_s && back.status=="nonpositive" && back.range_status=="not_requested",
          "reversed local clocks");
    a.onset_s-=.800;
    b.onset_s-=.800;
    near(foot_transit(a,b,.28,.800).delay_s.value(),.056);
    b.onset_s+=.800;
    near(foot_transit(a,b,.28,.800).delay_s.value(),.056);
    a={0,1,.002,0};
    b={.004,1,.004,0};
    t=foot_transit(a,b,.01,1,.001);
    near(t.speed_m_s.value(),2.5);
    check(t.range_status=="subsample" && !t.min_speed_m_s && !t.max_speed_m_s,
          "bound crosses coarser sample");
    t=foot_transit(a,b,.01,1,.004);
    check(t.status=="timing_bound" && !t.speed_m_s && t.range_status=="unresolved",
          "bound reaches zero");
    b.onset_s=.003;
    check(foot_transit(a,b,.01,1).status=="subsample","use coarser interval");
    b.onset_s=.499;
    t=foot_transit(a,b,.01,1,.001);
    check(t.range_status=="half_period" && t.speed_m_s && !t.min_speed_m_s &&
          !t.max_speed_m_s,"range touches half-period");
    b.onset_s=.5;
    t=foot_transit(a,b,.01,1);
    check(t.status=="half_period" && !t.delay_s && !t.speed_m_s,"ambiguous direction");
    b.foot_s=.5;
    b.onset_s=.75;
    t=foot_transit(a,b,.01,1,0.);
    near(t.delay_s.value(),.25);
    check(t.min_speed_m_s==t.speed_m_s && t.max_speed_m_s==t.speed_m_s,
          "local alias on same reference clock");
    t=foot_transit(a,b,.01,1.002);
    check(t.status=="local_half_period" && !t.delay_s,"local half on distinct clocks");
    b.foot_s.reset();
    t=foot_transit(a,b,.01,1);
    check(t.status=="missing" && !t.delay_s && !t.speed_m_s,"missing foot");
    const auto invalid=[&](FootClock clock,double length=.1,double period=1.,Scalar bound={}) {
        try { (void)foot_transit(a,clock,length,period,bound); }
        catch (const std::invalid_argument&) {return;}
        throw std::runtime_error("accepted invalid foot clock");
    };
    const auto nan=std::numeric_limits<double>::quiet_NaN();
    invalid({0,1,.002,nan});
    invalid({nan,1,.002,0});
    invalid({0,nan,.002,0});
    invalid({0,1,nan,0});
    invalid({0,1,.002,-.001});
    invalid({0,1,.002,1});
    invalid({-1.2,1,.002,0});
    invalid({0,1,0,0});
    invalid({0,1,.5,0});
    invalid(b,0.);
    invalid(b,.1,nan);
    invalid(b,.1,1,nan);
    invalid(b,.1,1,-.01);
    invalid(b,.1,.008);
    try {
        b={.1,1,.002,0};
        (void)foot_transit(a,b,std::numeric_limits<double>::max(),1.);
        throw std::runtime_error("accepted speed overflow");
    } catch (const std::overflow_error&) {}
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
    const auto f=foot_transit({0,1,dt,up.pulse.foot_s},{0,1,dt,down.pulse.foot_s},.25,1);
    near(f.delay_s.value(),t.foot_delay_s.value());
    near(f.speed_m_s.value(),t.foot_pwv.value());
    near(t.correlation_delay_s.value(),.05);
    near(t.correlation_pwv.value(),5);
    near(t.correlation.value(),1);
    near(t.pp_ratio.value(),.8);
    auto reversed=transit(down,up,.25);
    near(reversed.correlation_delay_s.value(),-.05);
    check(!reversed.foot_pwv && !reversed.correlation_pwv,"reverse path");
    auto uncertain=transit(up,down,.25,.06);
    check(!uncertain.correlation_pwv && !uncertain.foot_pwv,"timing uncertainty");
    auto bound=transit(up,down,.25,.05);
    check(!bound.correlation_pwv && !bound.foot_pwv,"timing equality");
    Series repeated=p;
    repeated.insert(repeated.end(),p.begin(),p.end());
    auto twice=analyze_signal(repeated);
    auto ambiguous=transit(twice,twice,.2);
    check(ambiguous.ambiguous && !ambiguous.correlation_pwv,"alias detection");
    // Fractional sample offset on a long cycle.
    Series x,y;
    for (int i=0;i<5000;++i) {
        x.push_back(1e4+1e3*std::sin(2*std::numbers::pi*i/5000));
        y.push_back(1e4+1e3*std::sin(2*std::numbers::pi*(i-25.25)/5000));
    }
    auto sub=transit(analyze_signal(x),analyze_signal(y),.2525);
    near(sub.correlation_delay_s.value(),.0505,1e-7);
}

void full_grid_delays() {
    // Three identical pulses give three equal global maxima. Resampling
    // to 2048 bins used to break this tie and even report a spurious PWV.
    for (int n:{1500,3000,3072,9000,12000}) {
        Series x(n), y(n);
        for (int i=0;i<n;++i) {
            const double phase=2*std::numbers::pi*(i%(n/3))/(n/3);
            x[i]=10000+1000*std::sin(phase)+400*std::cos(3*phase);
            y[(i+n/20)%n]=x[i];
        }
        auto t=transit(analyze_beat(x,Series(n),1./n,1060,5),analyze_beat(y,Series(n),1./n,1060,5),.25);
        check(t.ambiguous && !t.correlation_delay_s && !t.correlation_pwv,"three equal correlation peaks");
        near(*t.correlation,1);
        near(t.correlation_dt,1./n);
    }
    // Compare with an independent direct summation on both a power of
    // two and a prime number of samples, including a distorted pulse.
    for (int n:{256,2053}) {
        Series x(n),y(n),corr(n);
        for (int i=0;i<n;++i) {
            double theta=2*std::numbers::pi*i/n;
            x[i]=std::sin(theta)+.4*std::cos(3*theta)+.5*std::sin(8*theta);
            y[(i+37)%n]=x[i]+.02*std::sin(3*theta)-.1*std::cos(5*theta);
        }
        const double scale=std::sqrt(std::inner_product(x.begin(),x.end(),x.begin(),0.)*
                                     std::inner_product(y.begin(),y.end(),y.begin(),0.));
        for (int j=0;j<n;++j)
            for (int i=0;i<n;++i) corr[j]+=x[i]*y[(i+j)%n]/scale;
        const auto k=std::max_element(corr.begin(),corr.end())-corr.begin();
        const double offset=.5*(corr[k+1]-corr[k-1])/(2*corr[k]-corr[k-1]-corr[k+1]);
        auto t=transit(analyze_signal(x),analyze_signal(y),.25);
        near(*t.correlation,corr[k],2.e-12);
        near(*t.correlation_delay_s,(k+offset)*dt,1.e-11);
        near(*transit(analyze_signal(y),analyze_signal(x),.25).correlation_delay_s,-(k+offset)*dt,1.e-11);
    }
}

void timing_limits() {
    for (int n : {500,2053,10000,100000}) {
        Beat a{},b{};
        a.dt=b.dt=1./n;
        a.pulse.pp=b.pulse.pp=2400.;
        a.pressure.resize(n);
        b.pressure.resize(n);
        for (int i=0;i<n;++i)
            a.pressure[i]=1.e4+1200.*std::sin(2*std::numbers::pi*i/n);
        for (int shift : {1,n/20,n/2}) {
            for (int i=0;i<n;++i) b.pressure[(i+shift)%n]=a.pressure[i];
            const double delay=double(shift)/n;
            const auto t=transit(a,b,.25,shift==n/20?delay:0.);
            near(std::abs(t.correlation_delay_s.value()),delay,1.e-14);
            check(bool(t.correlation_pwv)==(shift==1 || (shift==n/2 && n%2)),
                  "one sample, timing bound and half-cycle limits");
            if (shift==n/20)
                check(transit(a,b,.25,delay-.01/n).correlation_pwv.has_value(),"resolved above timing bound");
        }
    }
    // A single broad peak can have non-adjacent samples within 1e-10
    // of its maximum. Only other local maxima are competing lags.
    constexpr int n=1<<20, delay=n/8;
    Beat a{},b{};
    a.dt=b.dt=1./n;
    a.pulse.pp=b.pulse.pp=2.;
    a.pressure.resize(n);
    b.pressure.resize(n);
    for (int i=0;i<n;++i)
        b.pressure[(i+delay)%n]=a.pressure[i]=std::cos(2*std::numbers::pi*i/n);
    auto single=transit(a,b,.25);
    check(!single.ambiguous && single.correlation_pwv.has_value(),"single broad peak");
    near(*single.correlation_pwv,2.);
}
void sliding_projection() {
    // Independent normal equations, including circular wrap, the switch
    // between stencils and moments, and centers adjacent to rebuilds.
    for (std::size_t h:{2,8,32,33,64,127,313,2048,16000}) {
        const auto n=10*h+19;
        Series x(n);
        for (std::size_t i=0;i<n;++i) {
            const auto a=2*std::numbers::pi*i/n;
            x[i]=8000+1200*std::cos(3*a)+80*std::sin(17*a)+.07*double((97*i)%127);
        }
        const auto [v,q]=detail::periodic_quadratic(x,6700.,h);
        const auto stride=std::max<std::size_t>(1,h/7);
        for (std::size_t i=0;i<n;++i) {
            if (i%h>1 && i%h<h-1 && i%stride && i+1<n) continue;
            long double s2=0,s4=0,b=0,d=0;
            for (int k=-int(h);k<=int(h);++k) {
                const long double t=k/(long double)h;
                const long double y=x[(i+n+k)%n]-6700.;
                s2+=t*t;
                s4+=t*t*t*t;
                b+=y;
                d+=y*t*t;
            }
            const long double m=2*h+1,det=m*s4-s2*s2;
            near(v[i],double((b*s4-d*s2)/det),5.e-8);
            near(q[i]*h*h,double((m*d-b*s2)/det),5.e-8);
        }
    }
    // The input rate must not make fixed-duration SG windows quadratic.
    for (std::size_t n:{500,10000,1000000}) {
        Series p(n);
        for (std::size_t i=0;i<n;++i) {
            auto bump=[&](double a,double w){return std::exp(-std::pow((double(i)/n-a)/w,2));};
            p[i]=1.e4+3000*(.83*bump(.115,.045)+bump(.222,.051)+.2*bump(.215,.16));
        }
        auto a=analyze_pressure(p,1./n,false,.032);
        check(a.candidate.method=="sg_pair","resampled pair");
        near(a.candidate.aix.value(),.18475,1.e-4);
    }
}

void pwdb_inputs() {
    auto reject=[](Series v,PwdbOptions o={}) {
        try { (void)pwdb_landmarks(v,o); }
        catch (const std::invalid_argument&) { return; }
        throw std::runtime_error("accepted invalid PWDB input");
    };
    reject(Series(15));
    reject(Series(200,std::numeric_limits<double>::quiet_NaN()));
    reject(Series(200),{PwdbFilter::butterworth,250});
    reject(Series(200),{PwdbFilter::butterworth,std::numeric_limits<double>::quiet_NaN()});
    reject(Series(200),{static_cast<PwdbFilter>(20)});
    reject(Series(200),{.p1_rule=static_cast<PwdbP1>(20)});
    Series large(200,std::numeric_limits<double>::max());
    large[0]=-large[0];
    try {
        (void)pwdb_landmarks(large);
        throw std::runtime_error("accepted overflowing pulse range");
    } catch (const std::overflow_error&) {}
    // The Kaiser window can span more than two copies of a short cycle.
    for (std::size_t n:{91,97,112,128,225,500}) {
        Series p(n);
        for (std::size_t i=0;i<n;++i) p[i]=2+std::sin(2*std::numbers::pi*i/n);
        for (auto f:{PwdbFilter::raw,PwdbFilter::kaiser,PwdbFilter::butterworth}) {
            const auto x=pwdb_landmarks(p,{f});
            auto y=p;
            std::rotate(y.begin(),y.begin()+17,y.end());
            const auto r=pwdb_landmarks(y,{f});
            check(x.status==r.status && x.origin_s && x.peak_s && x.ms_s,"short-cycle rotation");
            near(std::remainder(*r.peak_s-*x.peak_s+17*dt,n*dt),0.);
            near(std::remainder(*r.ms_s-*x.ms_s+17*dt,n*dt),0.);
        }
    }
}
} // namespace
int main() {
    sliding_projection();
    pwdb_inputs();
    landmarks();
    area_loops();
    pressure_only();
    phase_origin();
    events();
    retry_foot();
    local_clocks();
    delays();
    full_grid_delays();
    timing_limits();
}
