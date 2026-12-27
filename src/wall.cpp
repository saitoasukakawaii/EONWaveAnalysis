#include <eonwave/wall.hpp>
#include "fft.hpp"
#include <algorithm>
#include <cmath>
#include <limits>
#include <numbers>
#include <stdexcept>

namespace eon::wave {
namespace {
constexpr double pi=std::numbers::pi;
constexpr double eps=64*std::numeric_limits<double>::epsilon();

double finite(double x) {
    if (!std::isfinite(x)) throw std::overflow_error("pressure-area fit outside numerical range");
    return x;
}

struct Bounds {
    double lo{},hi{},weight{};

    // Sum of real projections of circular arcs. Each frequency may
    // move independently, so this also encloses any common time shift.
    void add(Complex z,double width) {
        const double r=std::abs(z);
        if (r==0.) return;
        const double angle=std::abs(std::arg(z));
        lo+=r*std::cos(std::min(pi,angle+width));
        hi+=r*std::cos(std::max(0.,angle-width));
        weight+=r;
    }

    void rescale(double factor,double center,double width) {
        if (!width) {lo=hi=center;return;}
        lo=std::min(center,finite((lo-eps*weight)*factor));
        hi=std::max(center,finite((hi+eps*weight)*factor));
    }
};
} // namespace

WallFit fit_wall(std::span<const double> p,std::span<const double> area,double dt,
                 double a0,double rho,std::size_t harmonics,Scalar timing) {
    const auto n=p.size();
    if (n!=area.size() || n<16 || !harmonics || !(dt>0 && a0>0 && rho>0) ||
        !std::isfinite(dt*n) || !std::isfinite(a0) || !std::isfinite(rho) ||
        (timing && !(*timing>=0 && std::isfinite(*timing))))
        throw std::invalid_argument("invalid wall fit dimensions, constants or clock bound");
    for (std::size_t i=0;i<n;++i)
        if (!(area[i]>0 && std::isfinite(area[i]) && std::isfinite(p[i])))
            throw std::invalid_argument("expected finite P and positive finite area");
    WallFit r{};
    r.period_s=n*dt;
    r.harmonics=std::min(harmonics,(n-1)/2);
    r.reference_area_m2=a0;
    r.density_kg_m3=rho;
    r.timing_bound_s=timing;

    const auto [pmin,pmax]=std::minmax_element(p.begin(),p.end());
    const auto [amin,amax]=std::minmax_element(area.begin(),area.end());
    r.min_area_m2=*amin;
    r.max_area_m2=*amax;
    r.reference_position=a0<*amin?"below":a0>*amax?"above":"inside";
    const double dp=finite(*pmax-*pmin),da=*amax-*amin;
    if (dp<=eps*std::max(std::abs(*pmin),std::abs(*pmax))) {r.status="flat_pressure";return r;}
    if (da<=eps*(*amax)) {r.status="flat_area";return r;}

    // Scale before taking products. Rationalizing the square-root
    // difference preserves small pulsations about a large reference area.
    const auto root_min=std::sqrt(*amin),root_max=std::sqrt(*amax);
    const double dx=da/(root_min+root_max);
    Series x(n),y(n),a(n);
    for (std::size_t i=0;i<n;++i) {
        y[i]=(p[i]-*pmin)/dp;
        a[i]=(area[i]-*amin)/da;
        x[i]=a[i]*(root_max+root_min)/(std::sqrt(area[i])+root_min);
    }
    const detail::Transform plan(n);
    const auto P=plan.coefficients(y,r.harmonics);
    const auto X=plan.coefficients(x,r.harmonics);
    const auto A=plan.coefficients(a,r.harmonics);
    const double w=finite(2*pi/r.period_s);
    const double probe=timing?std::min(*timing,r.period_s/2):0.;
    const double width=probe*w;
    long double xx=0,zz=0,yy=0,px=0,pz=0,pa=0,aa=0;
    long double lag=0,lead=0;
    Bounds elastic,loss;
    for (std::size_t j=1;j<=r.harmonics;++j) {
        const double h=double(j);
        const auto cross=P[j]*std::conj(X[j]);
        xx+=std::norm(X[j]);
        zz+=h*h*std::norm(X[j]);
        yy+=std::norm(P[j]);
        px+=cross.real();
        pz+=h*cross.imag();
        pa+=h*std::imag(P[j]*std::conj(A[j]));
        aa+=h*h*std::norm(A[j]);
        if (timing) {
            elastic.add(cross,h*width);
            loss.add(Complex{0.,-h}*cross,h*width);
            const auto rotation=std::polar(1.,h*width);
            lag+=h*std::imag(cross*std::conj(rotation));
            lead+=h*std::imag(cross*rotation);
        }
    }
    // The DC offset is free. sqrt(A) and its time derivative are
    // orthogonal on a full period, so the two normal equations decouple.
    if (xx<=eps*eps || yy<=eps*eps) {r.status="unresolved_band";return r;}
    const double k=double(px/xx),d=double(pz/zz);
    const double scale=finite(dp/dx);
    const double K=finite(k*scale),D=finite(d*scale/w);
    r.stiffness_pa_m=K;
    r.rate_pa_s_m=D;
    r.beta_n_m=finite(K*a0);
    r.gamma_kg_s=finite(.5*D*a0);
    r.pressure_rms_pa=finite(dp*std::sqrt(2*double(yy)));
    long double residual=0;
    for (std::size_t j=1;j<=r.harmonics;++j)
        residual+=std::norm(P[j]-Complex{k,d*j}*X[j]);
    r.relative_residual=finite(std::sqrt(double(residual/yy)));
    r.residual_rms_pa=finite(dp*std::sqrt(2*double(residual)));

    // Signed pressure work per unit length, and the small-excursion
    // loop estimate with sqrt(A) replaced by sqrt(A_ref).
    r.loop_work_n=finite(4*pi*double(pa)*dp*da);
    if (aa>eps*eps)
        r.loop_gamma_kg_s=finite(double(pa/aa)*(dp/da)*(a0*std::sqrt(a0))/w);

    const auto speed=[rho](double m,double root) {
        return finite(std::sqrt(m)*std::sqrt(.5*root/rho));
    };
    const double root0=std::sqrt(a0);
    const double mean_dx=dx*X[0].real();
    const double mean_p=std::fma(dp,P[0].real(),*pmin);
    const double offset=(a0-*amin)/(root0+root_min)-mean_dx;
    const auto reference_pressure=[&](double stiffness) {
        return finite(std::fma(stiffness,offset,mean_p));
    };
    r.operating_area_m2=finite((root_min+mean_dx)*(root_min+mean_dx));
    r.pressure_at_reference_pa=reference_pressure(K);
    const double floor=eps*std::sqrt(double(yy/xx))*scale;
    if (K>floor) {
        r.speed_m_s=speed(K,root0);
        r.operating_speed_m_s=speed(K,root_min+mean_dx);
        r.wall_time_s=finite(D/K);
        r.status=d < -eps*std::sqrt(double(yy/zz))?"negative_loss":"resolved";
    } else r.status="nonpositive_stiffness";
    if (timing) {
        elastic.rescale(scale/double(xx),K,width);
        loss.rescale(scale/w/double(zz),D,width);
        r.min_stiffness_pa_m=elastic.lo;
        r.max_stiffness_pa_m=elastic.hi;
        r.min_reference_pressure_pa=reference_pressure(offset<0?elastic.hi:elastic.lo);
        r.max_reference_pressure_pa=reference_pressure(offset<0?elastic.lo:elastic.hi);
        r.min_gamma_kg_s=finite(.5*loss.lo*a0);
        r.max_gamma_kg_s=finite(.5*loss.hi*a0);
        r.probe_shift_s=probe;
        r.gamma_lag_kg_s=finite(.5*(double(lag/zz)*scale/w)*a0);
        r.gamma_lead_kg_s=finite(.5*(double(lead/zz)*scale/w)*a0);
        const double noise=eps*std::sqrt(double(yy/zz))*scale/w*.5*a0;
        if (*r.min_gamma_kg_s>noise) r.loss_under_timing="positive";
        else if (*r.max_gamma_kg_s < -noise) r.loss_under_timing="negative";
        else {
            // An outer bound crossing zero alone does not prove that
            // any common shift changes the sign. Require actual witnesses.
            const auto samples={*r.gamma_lag_kg_s,*r.gamma_kg_s,*r.gamma_lead_kg_s};
            r.loss_under_timing=std::min(samples)<-noise && std::max(samples)>noise
                                ?"sign_change":"uncertain";
        }
        if (elastic.lo>floor) {
            r.min_speed_m_s=speed(elastic.lo,root0);
            r.max_speed_m_s=speed(elastic.hi,root0);
            r.min_wall_time_s=finite(loss.lo/(loss.lo<0?elastic.lo:elastic.hi));
            r.max_wall_time_s=finite(loss.hi/(loss.hi<0?elastic.hi:elastic.lo));
        }
    }
    return r;
}
} // namespace eon::wave
