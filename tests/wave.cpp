#include <eonwave/wave.hpp>
#include <cmath>
#include <iostream>
#include <limits>
#include <numbers>
#include <stdexcept>

using namespace eon::wave;
namespace {
void check(bool test, const char* label) {
    if (!test) throw std::runtime_error(label);
}
void near(double actual, double reference, double tolerance=1e-10) {
    if (!(std::abs(actual-reference)<=tolerance*(1+std::abs(reference)))) {
        std::cerr<<"expected "<<reference<<" got "<<actual<<'\n';
        throw std::runtime_error("mismatch");
    }
}
template<class F> void rejects(F action) {
    try { action(); }
    catch (const std::invalid_argument&) { return; }
    throw std::runtime_error("accepted bad input");
}

const Vessel v{.0004,5,"fixture"};
constexpr double z=13250000;
constexpr double w=2*std::numbers::pi;

void separation() {
    near(v.impedance(1060),z);
    Series t{0,.01,.02,.03}, p{9000,9120,9030,9100}, q{0,80/z,50/z,-100/z};
    auto result=analyze(t,p,q,v);
    auto& a=result.samples[1];
    near(a.dpf,100);
    near(a.dpb,20);
    near(a.wi,120*80/z/.0004/.0001);
    near(a.wpf,10000/z);
    near(a.wpb,-400/z);
    near(a.hydraulic,9120*80/z);
    for (std::size_t i=0; i<t.size(); ++i) {
        auto& s=result.samples[i];
        near(s.pf+s.pb,p[i]-p[0]);
        near(s.qf+s.qb,q[i]-q[0],1e-16);
        near(s.wif+s.wib,s.wi);
        near(s.wpf+s.wpb,s.wp);
        check(s.wif>=0 && s.wib<=0,"wave signs");
    }
    for (double sign:{1.,-1.}) {
        for (std::size_t i=0; i<t.size(); ++i) q[i]=sign*(p[i]-p[0])/z;
        auto single=analyze(t,p,q,v);
        for (auto& s:single.samples) near(sign>0?s.pb:s.pf,0);
        if (sign>0) {
            near(single.reflection_magnitude.value(),0);
            near(single.reflected_power_ratio.value(),0);
        } else check(!single.reflection_magnitude && !single.bins[1].reflection,"pure backward");
    }
}

void reservoir() {
    Series t{0,.5,1,1.5}, p(4,20), q(4,2);
    Reservoir rc{4,.25,3,5};
    auto r=analyze(t,p,q,v,{},rc);
    for (int i=0; i<4; ++i) {
        double ref=11-6*std::exp(-t[i]);
        near(r.samples[i].reservoir.value(),ref);
        near(r.samples[i].excess.value(),20-ref);
    }
    r=analyze(t,p,t,v,{},rc);
    near(r.samples[2].reservoir.value(),3+6/std::exp(1.));
    rc.compliance=1e9;
    rc.initial_pa=rc.asymptote_pa=0;
    near(analyze(t,p,t,v,{},rc).samples[2].reservoir.value(),.5e-9,1e-18);
    rc.compliance=-1;
    rejects([&]{analyze(t,p,q,v,{},rc);});
}

void frequency() {
    Series t,p,q,down,flow;
    for (int i=0; i<256; ++i) {
        double x=i/256.;
        t.push_back(x);
        double u=100*std::cos(w*x)+50*std::sin(4*w*x);
        double d=80*std::cos(w*(x-.3))+25*std::sin(4*w*(x-.32));
        p.push_back(10000+u);
        q.push_back(.0001+u/z);
        down.push_back(10000+d);
        flow.push_back(.0001+d/z);
    }
    Settings cfg;
    cfg.smooth=true;
    cfg.harmonics=128;
    cfg.timing_bound_s=.001;
    auto a=analyze(t,p,q,v,cfg), b=analyze(t,down,flow,v,cfg);
    check(a.bins.size()==128,"exclude Nyquist");
    near(a.bins[0].zin.value().real(),1e8);
    near(a.bins[1].zin.value().real(),z);
    near(a.bins[1].p.real(),50*std::pow(std::cos(std::numbers::pi/256),2));
    near(a.bins[1].p.imag(),0);
    near(a.bins[4].timing_phase_bound_rad.value(),.004*w);
    check(!a.bins[3].zin && !a.bins[3].reflection,"unexcited harmonic");
    auto tr=transfer(a,b,1.5,.3);
    near(tr[0].delay_s.value(),.3);
    near(tr[0].phase_speed_m_s.value(),5);
    near(tr[0].attenuation_np_m.value(),-std::log(.8)/1.5);
    near(tr[3].delay_s.value(),.32);
    near(tr[3].phase_residual_rad.value(),-.02*w*4);
    near(tr[3].phase_speed_m_s.value(),1.5/.32);
    near(tr[3].attenuation_np_m.value(),std::log(2.)/1.5);
    check(!tr[2].gain,"unexcited transfer");
    b.start_s+=1;
    rejects([&]{transfer(a,b,1.5,.3);});
    auto zero=analyze(t,p,Series(t.size(),0),v);
    for (auto& bin:zero.bins) check(!bin.zin,"zero flow");
}

void topology() {
    std::vector<Station> tree{{"in",{},0,v,{}},{"a",0,.25,v,0},{"b",0,.25,v,3*z}};
    auto net=scatter(tree);
    near(net[0].reflection.value(),-1./3);
    near(net[0].transmission.value(),2./3);
    near(std::pow(net[0].reflection.value(),2)+net[1].incoming_power_fraction.value()
         +net[2].incoming_power_fraction.value(),1);
    near(net[1].echo_gain.value(),-4./9);
    near(net[2].echo_gain.value(),2./9);
    near(net[2].one_way_s,.05);
    Series t{0,.02,.04,.06,.08,.1,.12,.14}, p(8,10), q(8,0);
    auto a=analyze(t,p,q,v);
    auto echoes=locate(a,net);
    check(echoes.size()==3 && echoes[1].overlaps && echoes[2].overlaps,"overlap");
    check(!echoes[1].signed_match && !echoes[1].fitted_gain,"constant input");
    tree[2].length_m=2;
    check(locate(a,scatter(tree)).back().outside_record,"unsupported lag");
    tree[1].load.reset();
    check(!scatter(tree)[1].reflection,"unknown load");
    tree[0].load=z;
    rejects([&]{scatter(tree);});
    tree[0].load.reset();
    tree[1].parent=2;
    rejects([&]{scatter(tree);});
}

void invalid() {
    Series t{0,.5,1}, p(3,10), q(3,1);
    rejects([&]{analyze(t,p,q,Vessel{0,5,"bad"});});
    rejects([&]{analyze(t,p,q,Vessel{.01,5,""});});
    rejects([&]{analyze(Series{0,.5,.99},p,q,v);});
    rejects([&]{analyze(t,p,Series{1,2},v);});
    q[1]=std::numeric_limits<double>::quiet_NaN();
    rejects([&]{analyze(t,p,q,v);});
}
} // namespace

int main() {
    separation();
    reservoir();
    frequency();
    topology();
    invalid();
}
