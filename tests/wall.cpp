#include <eonwave/wall.hpp>
#include <algorithm>
#include <cmath>
#include <iostream>
#include <limits>
#include <numbers>
#include <source_location>
#include <stdexcept>

using namespace eon::wave;
namespace {
constexpr double pi=std::numbers::pi,period=.83,omega=2*pi/period;
constexpr double rho=1060.,root=.007,a0=root*root,mean_root=1.08*root,c=7.6;
constexpr double K=2*rho*c*c/root,amp=.04*root,bmp=.015*root;

void check(bool ok,std::source_location at=std::source_location::current()) {
    if (!ok) throw std::runtime_error("wall fit invariant at line "+std::to_string(at.line()));
}
void near(Scalar x,double y,double tol=2.e-11) {
    if (!x || std::abs(*x-y)>tol*std::max(1.e-4,std::abs(y)) || !std::isfinite(*x)) {
        std::cerr<<(x?*x:-1.)<<" vs "<<y<<'\n';
        throw std::runtime_error("wall fit mismatch");
    }
}
void reject(auto test) {
    try { test(); } catch (const std::invalid_argument&) { return; }
    throw std::runtime_error("accepted invalid wall input");
}

struct Data {
    Series p,a;
    Data(std::size_t n,double tau,double shift=0,double dc=12345.) : p(n),a(n) {
        for (std::size_t j=0;j<n;++j) {
            const double t=2*pi*j/n,s=t+omega*shift;
            const double x=mean_root+amp*std::sin(3*t)+bmp*std::cos(7*t);
            a[j]=x*x;
            p[j]=dc+K*(amp*std::sin(3*s)+bmp*std::cos(7*s)+
                        tau*omega*(3*amp*std::cos(3*s)-7*bmp*std::sin(7*s)));
        }
    }
};

void exact(unsigned n,double tau) {
    Data y(n,tau);
    const double dt=period/n;
    const auto w=fit_wall(y.p,y.a,dt,a0,rho,5000,0.);
    check(w.harmonics==(n-1)/2 && w.status==(tau<0?"negative_loss":"resolved"));
    near(w.period_s,period);
    check(w.reference_position=="below" && w.min_area_m2>a0);
    check(fit_wall(y.p,y.a,dt,w.max_area_m2,rho,10).reference_position=="inside");
    const auto high=fit_wall(y.p,y.a,dt,2*a0,rho,10,.001);
    check(high.reference_position=="above");
    check(*high.min_reference_pressure_pa<*high.pressure_at_reference_pa &&
          *high.pressure_at_reference_pa<*high.max_reference_pressure_pa);
    near(w.stiffness_pa_m,K);
    near(w.rate_pa_s_m,K*tau);
    near(w.beta_n_m,K*a0);
    near(w.gamma_kg_s,.5*K*tau*a0);
    near(w.speed_m_s,c);
    near(w.operating_speed_m_s,c*std::sqrt(mean_root/root));
    near(w.operating_area_m2,mean_root*mean_root);
    near(w.pressure_at_reference_pa,12345.+K*(root-mean_root));
    check(w.min_reference_pressure_pa==w.pressure_at_reference_pa);
    near(w.wall_time_s,tau);
    check(w.min_wall_time_s==w.wall_time_s && w.max_speed_m_s==w.speed_m_s);
    check(*w.relative_residual<1.e-13 && *w.residual_rms_pa<1.e-9);
    const double z=9*amp*amp+49*bmp*bmp;
    near(w.pressure_rms_pa,K*std::sqrt(.5*(amp*amp+bmp*bmp+tau*tau*omega*omega*z)));
    // No resonant triples for these frequencies. Integral of x*x'^2
    // is the mean of x times the integral of x'^2.
    const double work=K*tau*mean_root*period*omega*omega*z;
    near(w.loop_work_n,work);
    double square=0.;
    for (std::size_t j=0;j<n;++j) {
        const double t=2*pi*j/n;
        const double rate=2*std::sqrt(y.a[j])*omega*(3*amp*std::cos(3*t)-7*bmp*std::sin(7*t));
        square+=rate*rate*dt;
    }
    near(w.loop_gamma_kg_s,work*a0*root/square);
    std::rotate(y.a.begin(),y.a.begin()+39,y.a.end());
    std::rotate(y.p.begin(),y.p.begin()+39,y.p.end());
    for (auto& u:y.p) u+=1.e6;
    if (n%2==0) for (std::size_t j=0;j<n;++j) y.p[j]+=j%2?5000.:-5000.;
    const auto rotated=fit_wall(y.p,y.a,dt,a0,rho,n);
    near(rotated.wall_time_s,tau);
    near(rotated.loop_work_n,work);
    near(rotated.pressure_at_reference_pa,*w.pressure_at_reference_pa+1.e6);
    check(!rotated.timing_bound_s && !rotated.min_wall_time_s);
    check(fit_wall(y.p,y.a,dt,a0,rho,2).status=="unresolved_band");
    near(fit_wall(y.p,y.a,dt,a0,rho,3).wall_time_s,tau);
}

void bounds(double delta,double tau) {
    constexpr std::size_t n=127;
    const Data y(n,tau);
    const auto w=fit_wall(y.p,y.a,period/n,a0,rho,15,delta);
    auto inside=[&](Scalar lo,Scalar x,Scalar hi) {
        if (!(lo && hi && x && *lo<=*x && *x<=*hi)) {
            std::cerr.precision(17);
            std::cerr<<delta<<' '<<tau<<' '<<lo.value_or(-999.)<<' '<<x.value_or(-999.)<<' '<<hi.value_or(-999.)<<'\n';
        }
        check(lo && hi && x && *lo<=*x && *x<=*hi);
    };
    for (int j=-50;j<=50;++j) {
        const Data z(n,tau,j*delta/50);
        const auto v=fit_wall(z.p,z.a,period/n,a0,rho,15);
        inside(w.min_stiffness_pa_m,v.stiffness_pa_m,w.max_stiffness_pa_m);
        inside(w.min_reference_pressure_pa,v.pressure_at_reference_pa,w.max_reference_pressure_pa);
        inside(w.min_gamma_kg_s,v.gamma_kg_s,w.max_gamma_kg_s);
        if (delta<=period/2 && j==-50) near(w.gamma_lag_kg_s,*v.gamma_kg_s);
        if (delta<=period/2 && j==50) near(w.gamma_lead_kg_s,*v.gamma_kg_s);
        if (w.min_speed_m_s) {
            inside(w.min_speed_m_s,v.speed_m_s,w.max_speed_m_s);
            inside(w.min_wall_time_s,v.wall_time_s,w.max_wall_time_s);
        }
    }
    if (delta>=period/2) check(!w.min_wall_time_s && !w.max_speed_m_s);
    else check(w.min_wall_time_s && w.max_wall_time_s);
    if (delta<.0002) check(w.loss_under_timing==(tau<0?"negative":"positive"));
    if (delta==.016) check(w.loss_under_timing=="sign_change");
    near(w.probe_shift_s,std::min(delta,period/2));
}
} // namespace

int main() {
    for (auto n:{511U,512U}) for (auto tau:{.005,-.001}) exact(n,tau);
    for (auto delta:{.0001,.004,.016,period/2,2*period})
        for (auto tau:{.006,-.0008}) bounds(delta,tau);
    const double nan=std::numeric_limits<double>::quiet_NaN();
    Data y(128,0.);
    auto w=fit_wall(y.p,y.a,period/128,a0,rho,16,.001);
    check(w.status=="resolved" && *w.min_gamma_kg_s<0 && *w.max_gamma_kg_s>0);
    check(w.loss_under_timing=="sign_change");
    check(fit_wall(y.p,y.a,period/128,a0,rho,16,0.).loss_under_timing=="uncertain");
    for (auto& p:y.p) p=-p;
    w=fit_wall(y.p,y.a,period/128,a0,rho,16,.001);
    check(w.status=="nonpositive_stiffness" && !w.speed_m_s && !w.wall_time_s && !w.min_speed_m_s);
    check(fit_wall(y.p,Series(128,a0),.01,a0,rho,4).status=="flat_area");
    check(fit_wall(Series(128,0.),y.a,.01,a0,rho,4).status=="flat_pressure");
    reject([&]{fit_wall(y.p,y.a,.01,a0,rho,0);});
    reject([&]{fit_wall(y.p,y.a,.01,a0,rho,4,-.1);});
    reject([&]{fit_wall(y.p,y.a,.01,a0,rho,4,nan);});
    reject([&]{fit_wall(y.p,y.a,.01,a0,nan,4);});
    reject([&]{fit_wall(y.p,y.a,.01,0.,rho,4);});
    reject([&]{fit_wall(y.p,y.a,0.,a0,rho,4);});
    reject([&]{fit_wall(Series(15,1.),Series(15,a0),.001,a0,rho,4);});
    reject([&]{fit_wall(y.p,Series(129,a0),.01,a0,rho,4);});
    y.p[0]=nan;
    reject([&]{fit_wall(y.p,y.a,.01,a0,rho,4);});
    y.p[0]=1.;
    y.a[3]=-1.;
    reject([&]{fit_wall(y.p,y.a,.01,a0,rho,4);});
}
