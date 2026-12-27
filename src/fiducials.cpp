#include <eonwave/pulse.hpp>
#include "fft.hpp"
#include "signal.hpp"
#include <algorithm>
#include <array>
#include <cmath>
#include <limits>
#include <numbers>
#include <stdexcept>

namespace eon::wave {
namespace {
constexpr double rate=500.;
using Index=std::size_t;
using Point=std::optional<Index>;

// Taylor series restricted to the small argument used in the Kaiser window.
double i0(double x) {
    double v=1.,term=1.;
    for (int j=1;j<=20;++j) {
        term*=x*x/(4*j*j);
        v+=term;
    }
    return v;
}

// 15--20 Hz transition, 40 dB nominal attenuation, 500 Hz sampling.
// The standard Kaiser length estimate gives order 224. Store half of
// the symmetric kernel, normalized for unit DC gain.
struct Kaiser {
    static constexpr Index half=112;
    std::array<double,half+1> h{};
    double cutoff;
    Kaiser() {
        constexpr double pi=std::numbers::pi;
        const auto beta=.5842*std::pow(19.,.4)+.07886*19.;
        h[0]=2*17.5/rate;
        double sum=h[0];
        for (Index j=1;j<=half;++j) {
            const double t=double(j)/half;
            h[j]=std::sin(pi*h[0]*j)/(pi*j)*i0(beta*std::sqrt(1-t*t))/i0(beta);
            sum+=2*h[j];
        }
        for (auto& x:h) x/=sum;
        double lo=15.,hi=20.;
        for (int i=0;i<50;++i) {
            const auto mid=(lo+hi)/2;
            double mag=h[0];
            for (Index j=1;j<=half;++j) mag+=2*h[j]*std::cos(2*pi*mid*j/rate);
            if (mag*mag>std::numbers::sqrt2/2) lo=mid;
            else hi=mid;
        }
        cutoff=(lo+hi)/2;
    }

    Series apply(const Series& x) const {
        const auto n=x.size();
        Series padded(n+2*half),y(n);
        for (Index i=0;i<padded.size();++i) padded[i]=x[(i+n-half%n)%n];
        for (Index i=0;i<n;++i) y[i]=x[i]*h[0];
        for (Index k=1;k<=half;++k)
            for (Index i=0;i<n;++i) y[i]+=h[k]*(padded[i+half-k]+padded[i+half+k]);
        return y;
    }
};

Series butterworth(const Series& x,double cutoff) {
    const detail::Transform plan(x.size());
    auto spectrum=plan.coefficients(x,(x.size()-1)/2);
    for (Index h=1;h<spectrum.size();++h) {
        const auto u=(h*rate/x.size())/cutoff;
        spectrum[h]/=std::hypot(1.,u*u*u*u);
    }
    return plan.reconstruct(spectrum);
}

// Slope of a centered five-point least-squares quadratic. Only extrema
// are used below, so derivatives are in sample units.
Series derivative(const Series& x) {
    const auto n=x.size();
    Series dx(n);
    for (Index i=0;i<n;++i)
        dx[i]=(.1*(x[(i+1)%n]-x[(i+n-1)%n])+.2*(x[(i+2)%n]-x[(i+n-2)%n]));
    return dx;
}

enum class Pick { first,last,highest,lowest };
// x has unit pulse range, and each SG stencil has l1 norm below one.
// Treat roundoff in equal slopes/curvatures identically with and without
// fused multiply-add. This is not a noise threshold.
constexpr double tol=64*std::numeric_limits<double>::epsilon();

Index maximum_index(const Series& x) {
    const auto maximum=*std::max_element(x.begin(),x.end());
    return std::find_if(x.begin(),x.end(),[=](double v){return v>=maximum-tol;})-x.begin();
}

// Half-open intervals in the trough-aligned record. Ties favor the
// leading sample of a plateau.
Point extremum(const Series& x,bool maximum,Index begin,Index end,Pick which) {
    Point result;
    const auto n=x.size();
    const double sign=maximum?1.:-1.;
    for (Index i=begin;i<end;++i) {
        const auto b=x[i];
        if (sign*(b-x[(i+n-1)%n])<=tol) continue;
        auto j=(i+1)%n;
        while (j!=i && std::abs(x[j]-b)<=tol) j=(j+1)%n;
        if (sign*(b-x[j])<=tol) continue;
        if (which==Pick::first) return i;
        if (!result || which==Pick::last ||
            (which==Pick::lowest?b<x[*result]-tol:b>x[*result]+tol)) result=i;
    }
    return result;
}

// Nine-point centered least-squares slope on the third derivative.
Series fourth(const Series& d3) {
    const auto n=d3.size();
    Series y(n);
    for (Index i=0;i<n;++i) {
        for (Index j=1;j<=4;++j) y[i]+=j*(d3[(i+j)%n]-d3[(i+n-j)%n]);
        y[i]/=60;
    }
    return y;
}

Point early(const Series& d1,const Series& d3,Index b,PwdbP1 rule,std::string& method) {
    const auto n=d1.size();
    const Index offset=(rule==PwdbP1::fourth_indexed || rule==PwdbP1::archive)?1:0;
    const Index t100=50-offset,t180=90-offset;
    auto p=extremum(d1,false,t100+1,n,Pick::first);
    if (auto first=extremum(d1,false,b+1,n,Pick::first)) {
        const auto next=extremum(d1,false,*first+1,n,Pick::first).value_or(*first);
        if (!p || next<*p) p=next;
    }
    method="d1";
    if (p && *p>t180) {
        if (rule==PwdbP1::archive) {
            // Prefer a d4 trough in [100,180) ms. In the absence of
            // such a trough, retain the last one before that window.
            const auto d4=fourth(d3);
            method="d4";
            auto k=extremum(d4,false,t100+1,t180+1,Pick::first);
            if (k) return k;
            method="last_d4";
            return extremum(d4,false,1,t100+1,Pick::last);
        }
        const bool use_fourth=rule!=PwdbP1::table;
        method=use_fourth?"d4":"d3";
        p=use_fourth?extremum(fourth(d3),false,t100+1,n,Pick::first)
                    :extremum(d3,false,t100+1,n,Pick::first);
    }
    if (p && *p>t180) {
        method="last_d1";
        p=extremum(d1,false,1,t180,Pick::last);
    }
    return p;
}
} // namespace

PwdbLandmarks pwdb_landmarks(std::span<const double> p,PwdbOptions options) {
    const auto n=p.size();
    if (n<16 || !std::all_of(p.begin(),p.end(),[](double v){return std::isfinite(v);}))
        throw std::invalid_argument("expected a finite 500 Hz pressure cycle with at least 16 points");
    const auto [lo,hi]=std::minmax_element(p.begin(),p.end());
    const double pp=*hi-*lo;
    if (!std::isfinite(pp)) throw std::overflow_error("pressure range overflow");
    PwdbLandmarks r{};
    switch (options.p1_rule) {
    case PwdbP1::table: r.p1_fallback="d3"; break;
    case PwdbP1::fourth: r.p1_fallback="d4"; break;
    case PwdbP1::fourth_indexed: r.p1_fallback="d4_index"; break;
    case PwdbP1::archive: r.p1_fallback="archive"; break;
    default: throw std::invalid_argument("unknown PWDB P1 rule");
    }
    static const Kaiser kernel;
    switch (options.filter) {
    case PwdbFilter::raw:
        r.filter="raw";
        break;
    case PwdbFilter::kaiser:
        r.filter="kaiser2";
        r.cutoff_hz=kernel.cutoff;
        break;
    case PwdbFilter::butterworth:
        if (!(options.butterworth_hz>0 && options.butterworth_hz<rate/2))
            throw std::invalid_argument("expected cutoff in (0,250) Hz");
        r.filter="butterworth4";
        r.cutoff_hz=options.butterworth_hz;
        break;
    default:
        throw std::invalid_argument("unknown PWDB filter");
    }
    if (pp<=1.e-13*std::max(std::abs(*hi),std::abs(*lo))) {
        r.status="flat";
        return r;
    }
    const auto start=detail::pulse_origin(p);
    if (!start) { r.status="repeated_cycle"; return r; }
    if (n<=90) {r.status="short_cycle";return r;}
    Series x(n);
    for (Index i=0;i<n;++i) x[i]=(p[(i+*start)%n]-*lo)/pp;
    if (options.filter==PwdbFilter::kaiser) x=kernel.apply(kernel.apply(x));
    if (options.filter==PwdbFilter::butterworth) x=butterworth(x,options.butterworth_hz);
    // Align *after* filtering. Zero phase does not guarantee that the
    // minimum of a multiharmonic waveform remains at its original sample.
    const auto trough=std::min_element(x.begin(),x.end());
    const Index origin=(*start+(trough-x.begin()))%n;
    std::rotate(x.begin(),trough,x.end());
    auto time=[&](Index i){return ((i+origin)%n)/rate;};
    r.origin_s=time(0);
    const auto d1=derivative(x),d2=derivative(d1),d3=derivative(d2);
    const Index s=maximum_index(x),ms=maximum_index(d1);
    r.peak_s=time(s);
    r.ms_s=time(ms);
    if (ms>=s || !(d1[ms]>tol)) {r.status="rise_order";return r;}
    auto a=extremum(d2,true,3,ms,Pick::highest);
    if (!a) a=extremum(d2,true,0,std::min<Index>(ms,3),Pick::last);
    if (!a) {r.status="no_a";return r;}
    r.a_s=time(*a);
    const auto b=extremum(d2,false,*a+1,(n+3)/4,Pick::lowest);
    if (!b) {r.status="no_b";return r;}
    r.b_s=time(*b);
    std::string method;
    const auto p1=early(d1,d3,*b,options.p1_rule,method);
    // Only the second d1 candidate must be after b. The time-based
    // candidate may precede or coincide with b, especially peripherally.
    if (!p1 || *p1<=ms) {r.status="no_p1in";return r;}
    r.p1_method=method;
    r.p1in_s=time(*p1);

    const auto limit=(3*n+4)/5;
    auto e=extremum(d2,true,ms+1,limit,Pick::highest);
    if (e && !extremum(d2,true,ms+1,*e,Pick::first) &&
        !extremum(d3,false,*b+1,*e,Pick::first) && !extremum(d2,true,*e+1,limit,Pick::first))
        e=extremum(d2,true,limit,n,Pick::first);
    if (!e || *e<=*p1 || *e<=s) {r.status="no_e";return r;}
    r.e_s=time(*e);
    auto c=extremum(d2,true,*b+1,*e,Pick::highest);
    if (!c) c=extremum(d3,false,*b+1,*e,Pick::lowest);
    if (!c) {r.status="no_c";return r;}
    r.c_s=time(*c);
    const auto d=extremum(d2,false,*c+1,*e,Pick::lowest).value_or(*c);
    r.d_s=time(d);
    auto p2=extremum(d3,false,0,d,Pick::last);
    if (!p2 || *p2<*p1) p2=extremum(d3,false,0,*e,Pick::last);
    if (!p2) {r.status="no_p2in";return r;}
    if (auto last=extremum(x,true,*p2+1,*e,Pick::last)) p2=last;
    if (*p2<=*p1) {r.status="pair_order";return r;}
    r.p2in_s=time(*p2);

    auto first=*p1,second=*p2;
    if (2*s<=first+second) first=s;
    else second=s;
    const auto split=first+second;
    if (auto k=extremum(x,true,ms+1,(split+1)/2,Pick::highest);k && x[*k]>x[first]+tol) first=*k;
    if (auto k=extremum(x,true,split/2+1,*e,Pick::highest);k && x[*k]>x[second]+tol) second=*k;
    if (first>=second || *p1>=second) {r.status="pair_order";return r;}
    r.p1pk_s=time(first);
    r.p2pk_s=time(second);
    r.ap_pa=p[(second+origin)%n]-p[(*p1+origin)%n];
    r.aix=*r.ap_pa/pp;
    r.status="resolved";
    return r;
}
} // namespace eon::wave
