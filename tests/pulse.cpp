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
    for (auto& v:beat.waves) {
        near(v.dp_backward,0);
        near(v.intensity,v.forward+v.backward);
    }
    auto backward=analyze_signal(p,-1);
    check(!backward.pulse.c_pu,"reject negative slope");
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
    delays();
}
