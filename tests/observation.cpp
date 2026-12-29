#include <eonwave/observation.hpp>
#include <algorithm>
#include <array>
#include <cmath>
#include <iomanip>
#include <iostream>
#include <limits>
#include <numbers>
#include <stdexcept>

using namespace eon::wave;
namespace {
constexpr double pi=std::numbers::pi;
using Spectrum=std::vector<Complex>;
void require(bool condition) {
    if (!condition) throw std::runtime_error("observation check failed");
}
void close(Complex x,Complex y,double tol=2.e-11) {
    if (!(std::abs(x-y)<=tol)) {
        std::cerr<<std::setprecision(17)<<x<<" vs "<<y<<", tolerance "<<tol<<'\n';
        throw std::runtime_error("observation mismatch");
    }
}
void reject(auto fn) {
    try {fn();} catch (const std::invalid_argument&) {return;} catch (const std::domain_error&) {return;}
    throw std::runtime_error("invalid observation accepted");
}

double signal(double t,const Spectrum& modes) {
    double y=modes[0].real();
    for (std::size_t h=1;h<modes.size();++h) {
        const double a=2*pi*h*t;
        y+=2*(modes[h].real()*std::cos(a)-modes[h].imag()*std::sin(a));
    }
    return y;
}

void fit() {
    const Spectrum ref={43.,{1.,2.},-.6,{.3,-.4},0.,.2};
    constexpr double period=.779;
    Series t,y;
    for (int j=0;j<63;++j) if (j%7 && (j<20 || j>26)) {
        t.push_back(period*(-.17+(j+.1*std::sin(1.3*j))/61));
        y.push_back(signal(t.back()/period,ref));
    }
    const auto f=fit_observations(t,y,period,5);
    for (std::size_t i=0;i<ref.size();++i) close(f.modes[i],ref[i],5.e-14);
    require(f.condition_bound>=1 && f.condition_bound<30 && f.residual_rms<1.e-13);
    require(f.largest_gap_s>.08 && f.largest_gap_s<.14);
    auto sim=ref;
    sim[1]*=-1.;
    sim[2]*=2.;
    const auto r=*compare_band(f,sim,1,3);
    close(r.amplitude_mae_pct,100*.6/(3*std::sqrt(5.)));
    close(r.phase_rms_pct,200/std::sqrt(3.));
    close(std::hypot(r.phase_rms_pct,r.magnitude_rms_pct),r.complex_rms_pct);
    const auto flat=fit_observations(t,Series(t.size(),7.),period,5);
    require(!compare_band(flat,sim,1,5));
    close(fit_observations(t,y,period,0).modes[0],compare_observations(t,y,period,Spectrum{0.},
          ObservedField::pressure).bias*(-1.));
    reject([&]{fit_observations(t,y,period,300);});
    reject([&]{fit_observations(Series{0.,1.,2.,3.},Series(4,1.),1.,1);});
    reject([&]{fit_observations(Series{1.,1.},Series(2,1.),1.,0);});
    reject([&]{fit_observations(t,y,0.,1);});
    reject([&]{compare_band(f,sim,2,1);});
    reject([&]{compare_band(f,sim,1,6);});
    reject([&]{compare_observations(t,y,period,Spectrum{Complex(2.,3.)},ObservedField::flow);});
    reject([&]{compare_observations(t,y,period,Spectrum{0.,std::numeric_limits<double>::infinity()},
                                    ObservedField::pressure);});
    const auto negative=compare_observations(t,Series(t.size(),-2.),period,Spectrum{0.},ObservedField::flow,true);
    require(!negative.clock && !negative.ac_l2_pct && !negative.relative_rms_pct);
    close(negative.rmse,2.);
    close(negative.bias,2.);
}

void common() {
    Series t,y;
    for (int i=0;i<32;++i) {
        t.push_back(i/32.);
        y.push_back(2+std::cos(2*pi*t.back()));
    }
    auto curve=[&](double phase) {
        return *compare_observations(t,y,1.,Spectrum{2.,std::polar(.5,phase)},ObservedField::flow,true).clock;
    };
    const std::array a{curve(.4)},b{curve(-.4)};
    const std::array pair{a[0],b[0]};
    const double k=100*std::sqrt(2.)/3;
    const auto exact=observation_range(a,0.);
    close(exact.minimum,k*std::sin(.2));
    close(exact.maximum,exact.minimum);
    const auto all=observation_range(a,2.);
    close(all.minimum,0.,1.e-9);
    close(all.maximum,k,1.e-7);
    const auto both=observation_range(pair,.4/(2*pi));
    close(both.minimum,.5*k*std::sin(.4),1.e-8);
    close(both.maximum,k*std::sin(.2),1.e-8);
    require(both.min_gap<1.e-7 && both.max_gap<1.e-7);
    const auto diff=observation_range(a,.2/(2*pi),b);
    close(diff.maximum,k*(std::sin(.3)-std::sin(.1)),1.e-7);
    close(diff.minimum,-diff.maximum,1.e-7);
    const std::array bad{*compare_observations(t,y,.7,Spectrum{2.,.5},ObservedField::flow,true).clock};
    close(a.front().rms_at(-.4/(2*pi)),0.,1.e-12);
    reject([&]{a.front().rms_at(std::numeric_limits<double>::infinity());});
    reject([&]{observation_range(a,.1,bad);});
    reject([&]{observation_range(pair,.1,b);});
    reject([&]{observation_range(a,-1.);});
    reject([&]{observation_range({},1.);});
}

void changes() {
    const Series at_zero{0.},value{2.};
    const auto field=ObservedField::pressure;
    // At one timestamp a DC increase and a larger negative first harmonic
    // partly cancel. Orthogonal-frequency energy accounting would fail.
    const auto by_mode=observation_changes(at_zero,value,1.,Spectrum{3.,-1.},Spectrum{2.},field);
    require(by_mode.size()==2);
    close(by_mode[0].rmse,-1.);
    close(by_mode[1].rmse,2.);
    close(by_mode[0].relative_rms_pp.value(),-50.);
    close(by_mode[1].relative_rms_pp.value(),100.);
    // Two exact fits on this clock, despite their different spectra.
    const auto both=observation_changes(at_zero,value,1.,Spectrum{4.,-1.},Spectrum{2.},field);
    for (const auto& change:both) {
        close(change.rmse,0.);
        close(change.relative_rms_pp.value(),0.);
    }
    const auto missing=observation_changes(at_zero,Series{-2.},1.,Spectrum{0.},Spectrum{-1.},ObservedField::flow);
    require(!missing[0].relative_rms_pp);
    close(missing[0].rmse,1.);
    reject([&]{observation_changes(at_zero,value,1.,Spectrum{2.},{},field);});
    reject([&]{observation_changes(at_zero,value,1.,Spectrum{{2.,1.}},Spectrum{2.},field);});
}

void irregular() {
    const Spectrum model={6.,{.31,-.74},.8,-.44,0.,{-.35,.63}};
    const Series t={-.4,-.23,.03,.15,.181,.63,.74,1.01,1.04},y={4.,6.,5.,4.,5.,9.,4.,4.1,6.};
    for (auto field:{ObservedField::pressure,ObservedField::flow}) {
        const auto score=compare_observations(t,y,1.,model,field,true);
        const Spectrum other={4.,{.9,-.2},-.7};
        const auto baseline=compare_observations(t,y,1.,other,field);
        const auto forward=observation_changes(t,y,1.,model,other,field);
        const auto reverse=observation_changes(t,y,1.,other,model,field);
        require(forward.size()==model.size() && forward.size()==reverse.size());
        double absolute=0.,points=0.;
        for (std::size_t j=0;j<forward.size();++j) {
            absolute+=forward[j].rmse;
            points+=forward[j].relative_rms_pp.value();
            close(forward[j].rmse,-reverse[j].rmse);
            close(*forward[j].relative_rms_pp,-*reverse[j].relative_rms_pp);
        }
        close(absolute,score.rmse-baseline.rmse);
        close(points,*score.relative_rms_pct-*baseline.relative_rms_pct);
        const auto& clock=*score.clock;
        const auto range=observation_range(std::array{clock},.24);
        double lo=1e6,hi=0;
        for (int j=-4000;j<=4000;++j) {
            const double shift=.24*j/4000;
            double sum=0;
            for (std::size_t i=0;i<t.size();++i) {
                const double divisor=field==ObservedField::pressure?y[i]:9.;
                sum+=std::pow(100*(signal(t[i]+shift,model)-y[i])/divisor,2);
            }
            const double rms=std::sqrt(sum/t.size());
            lo=std::min(lo,rms);
            hi=std::max(hi,rms);
            double polynomial=clock.rms_pct()*clock.rms_pct();
            for (std::size_t h=1;h<=clock.squared_modes().size();++h)
                polynomial+=2*std::real(clock.squared_modes()[h-1]*(std::polar(1.,2*pi*h*shift)-1.));
            close(std::sqrt(polynomial),rms,1e-10);
            close(clock.rms_at(shift),rms,1e-10);
            require(range.minimum<=rms+1e-11 && rms<=range.maximum+1e-11);
        }
        close(range.minimum,lo,1.e-4);
        close(range.maximum,hi,1.e-4);
        require(range.min_gap<1.e-7 && range.max_gap<1.e-7);
    }
}
} // namespace

int main() {
    fit();
    changes();
    common();
    irregular();
}
