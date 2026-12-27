#include <eonwave/opening_law.hpp>
#include <algorithm>
#include <array>
#include <cmath>
#include <iostream>
#include <limits>
#include <random>
#include <stdexcept>

using namespace eon::wave;
namespace {
void require(bool ok) {
    if (!ok) throw std::runtime_error("opening law invariant failed");
}
void near(double a,double b,double atol=1.e-12) {
    require(std::abs(a-b)<=atol+1.e-11*std::max(std::abs(a),std::abs(b)));
}
void rejected(auto op) {
    try { op(); } catch (const std::invalid_argument&) { return; }
    throw std::runtime_error("accepted inconsistent local pressure data");
}

void exact(double sign,double time,double amplitude,double pressure) {
    Series dt{.14,.23,.03,.1,.22,.08},q{1.,0.,-2.,-3.,.5,4.},p;
    for (auto& v:q) v*=sign*amplitude;
    for (auto& v:dt) v*=time;
    const double r=.7*pressure/amplitude,l=.14*pressure*time/amplitude,k=.28*pressure/amplitude/amplitude;
    double avg=0.,work=0.,period=0.,loss=0.;
    for (std::size_t i=0;i<dt.size();++i) {
        double d=q[i]-q[i?i-1:q.size()-1];
        double v=(r+k*std::abs(q[i]))*q[i]+l*d/dt[i];
        p.push_back(v);
        period+=dt[i]; avg+=v*dt[i]; work+=v*q[i]*dt[i];
        loss+=(r+k*std::abs(q[i]))*q[i]*q[i]*dt[i]+.5*l*d*d;
    }
    const auto a=fit_opening_law(dt,p,q);
    require(a.rank==3 && a.error_rms_pa<=1.e-12*pressure && a.optimality_error<1.e-12);
    near(a.resistance_pa_s_m3.value(),r,0.);
    near(a.inertance_pa_s2_m3.value(),l,0.);
    near(a.quadratic_pa_s2_m6.value(),k,0.);
    near(a.observed_mean_pa,avg/period,pressure*1.e-13);
    near(a.fitted_mean_pa,a.observed_mean_pa,pressure*1.e-13);
    near(a.observed_work_w,work/period,0.);
    near(a.fitted_work_w,loss/period,0.);
    require(a.minimum_mean_pa.value()<=a.observed_mean_pa && a.observed_mean_pa<=a.maximum_mean_pa.value());
    require(a.moment_bound_pa<=pressure*1.e-12);
    for (std::size_t i=0;i<dt.size();++i) near(a.fitted_pa[i],p[i],pressure*1.e-12);
}
} // namespace

int main() {
    for (double sign:{1.,-1.}) {
        exact(sign,1.,1.,1.);
        exact(sign,1.,1.e-8,1.e-3);
        exact(sign,200.,1.e6,1.e-15);
    }
    Series dt(4,.1),p{2.,4.,-1.,3.},q(4,0.);
    auto z=fit_opening_law(dt,p,q);
    require(!z.rank && !z.resistance_pa_s_m3 && !z.inertance_pa_s2_m3 && !z.quadratic_pa_s2_m6);
    near(z.error_rms_pa,std::sqrt(7.5));
    near(z.moment_bound_pa,z.error_rms_pa);
    std::fill(q.begin(),q.end(),2.);
    z=fit_opening_law(dt,p,q);
    require(z.rank==1 && !z.resistance_pa_s_m3);
    near(z.minimum_mean_pa.value(),2.);
    near(z.maximum_mean_pa.value(),2.);
    for (auto value:z.fitted_pa) near(value,2.);
    q={-1.,1.,-1.,1.};
    z=fit_opening_law(dt,q,q);
    require(z.rank==1 && !z.quadratic_pa_s2_m6);
    near(z.error_rms_pa,0.);
    q={1.,2.,1.,0.};
    p={-1.,-2.,-1.,0.};
    z=fit_opening_law(dt,p,q);
    require(z.rank==3 && z.observed_work_w<0 && !z.minimum_mean_pa && !z.maximum_mean_pa);
    near(z.fitted_work_w,0.);
    near(z.moment_bound_pa,z.observed_rms_pa);
    near(z.error_rms_pa,z.observed_rms_pa);
    // Positive pressure work but negative mean drop for a nonnegative
    // through-flow. No nonnegative combination has this mean.
    p={-1.,3.,-1.,-4.};
    z=fit_opening_law(dt,p,q);
    require(z.observed_work_w>0 && z.observed_mean_pa<0 && z.fitted_mean_pa>=0);
    near(z.minimum_mean_pa.value(),0.);
    near(z.moment_bound_pa,.75);
    // Independent dual and complementarity checks for noisy nonuniform samples.
    std::mt19937 random(237);
    std::uniform_real_distribution<double> sample(-1.,1.);
    dt.resize(19); q.resize(19); p.resize(19);
    unsigned active=0;
    for (int trial=0;trial<500;++trial) {
        for (std::size_t i=0;i<dt.size();++i) {
            dt[i]=.05+.03*sample(random);
            q[i]=sample(random);
            p[i]=sample(random);
        }
        z=fit_opening_law(dt,p,q);
        require(z.rank==3 && z.error_rms_pa+1.e-11>=z.moment_bound_pa &&
                z.error_rms_pa<=z.observed_rms_pa+1.e-11);
        const std::array<double,3> coefficients{*z.resistance_pa_s_m3,*z.inertance_pa_s2_m3,*z.quadratic_pa_s2_m6};
        std::array<double,3> dual{};
        for (std::size_t i=0;i<dt.size();++i) {
            const auto dq=q[i]-q[i?i-1:q.size()-1];
            std::array<double,3> v{q[i],dq/dt[i],q[i]*std::abs(q[i])};
            double fit=0.;
            for (int k=0;k<3;++k) {
                fit+=coefficients[k]*v[k];
                dual[k]+=(z.fitted_pa[i]-p[i])*dt[i]*v[k];
            }
            near(fit,z.fitted_pa[i]);
        }
        for (int k=0;k<3;++k) {
            require(coefficients[k]>=0. && dual[k]>-1.e-11);
            near(coefficients[k]*dual[k],0.);
            active+=coefficients[k]==0.;
        }
    }
    require(active>0 && active<1500);
    rejected([&]{fit_opening_law({},p,q);});
    rejected([&]{fit_opening_law({},{},{});});
    q[0]=std::numeric_limits<double>::infinity();
    rejected([&]{fit_opening_law(dt,p,q);});
    q[0]=0.; dt.back()=0.;
    rejected([&]{fit_opening_law(dt,p,q);});
    std::cout<<"500 primal and dual checks, "<<active<<" inactive terms\n";
}
