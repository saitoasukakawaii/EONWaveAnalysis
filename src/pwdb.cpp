#include <eonwave/pwdb.hpp>
#include <algorithm>
#include <cfenv>
#include <cmath>
#include <limits>
#include <stdexcept>
#include <utility>

namespace eon::wave {
namespace {
using Index=std::size_t;
using Point=std::optional<Index>;
constexpr double pa_per_mmhg=133.33;
constexpr double rate=500.;

// The PWDB history contains a linear continuity correction. With m=n-1,
// y_i=x_i+d*i/m and d=x_0-(2*x_m-x_(m-1)), the three stored samples
// give d=m*(2*y_m-y_(m-1)-y_0). Verify the inferred 0.01 Pa lattice by
// reproducing the *whole* exported beat, including binary64 rounding.
double quantized(double x) {
    const auto scaled=100*x;
    if (!std::isfinite(scaled) || std::abs(scaled)>=0x1p52)
        throw std::invalid_argument("PWDB pressure outside centipascal precision");
    return std::round(scaled)/100;
}

Series derivative(const Series& x,bool grid) {
    // Apply the 5-point stencil in sample order. Exact ties affect the
    // number of local extrema in this particular archived algorithm.
    const auto n=x.size();
    Series d(n);
    for (Index i=0;i<n;++i) {
        const auto sum=((-2*x[(i+n-2)%n]-x[(i+n-1)%n])+x[(i+1)%n])+2*x[(i+2)%n];
        d[i]=grid?sum:sum/10*rate;
    }
    return d;
}

Series fourth(const Series& d3,bool grid) {
    // Here the nine-point window is applied to just the extracted beat.
    Series d(d3.size());
    for (Index i=4;i+4<d.size();++i) {
        double sum=0;
        for (Index j=0;j<9;++j) {
            // Separate rounding of each product also on FMA targets.
            const volatile double term=(static_cast<double>(j)-4)*d3[i+j-4];
            sum+=term;
        }
        d[i]=grid?sum:sum/60;
    }
    std::fill_n(d.begin(),4,d[4]);
    std::fill_n(d.end()-4,4,d[d.size()-5]);
    return d;
}

enum class Pick {first,last,strongest};

// Finite record, open ends. A flat extremum of length two is assigned
// to its earlier sample. Wider plateaus are excluded in the archive.
Point locate(const Series& x,bool peak,Index begin,Index end,Pick which=Pick::first) {
    Point found;
    auto stronger=[&](Index i,Index j){ return peak?x[i]>x[j]:x[i]<x[j]; };
    end=std::min(end,x.size()-1);
    for (Index i=std::max(Index(1),begin);i<end;++i) {
        if (!stronger(i,i-1)) continue;
        const auto j=i+1+(x[i]==x[i+1]);
        if (j>=x.size() || !stronger(i,j)) continue;
        if (which==Pick::first) return i;
        if (!found || which==Pick::last || stronger(i,*found)) found=i;
    }
    return found;
}

Point inflection(const Series& d1,const Series& d3,Index b,bool grid,std::string& rule) {
    const auto m=d1.size();
    auto candidate=locate(d1,false,50,m);
    if (!candidate) return {};
    if (auto t=locate(d1,false,b+1,m)) {
        const auto second=locate(d1,false,*t+1,m).value_or(*t);
        candidate=std::min(*candidate,second);
    }
    if (*candidate<90) {rule="d1";return candidate;}
    const auto d4=fourth(d3,grid);
    auto high=locate(d4,false,50,m);
    if (!high) return {};
    if (*high<90) {rule="d4";return high;}
    rule="last_d4";
    return locate(d4,false,1,50,Pick::last);
}

Point later(const Series& x,const Series& d3,Index d,Index p1,Index e) {
    auto p=locate(d3,false,1,d,Pick::last);
    if (p && *p<p1) p=locate(d3,false,1,e,Pick::last);
    if (!p) return {};
    const auto first=locate(x,true,*p+1,e);
    if (!first) return p;
    const auto next=locate(x,true,*first+1,e);
    if (!next) return first;
    return locate(x,true,*next+1,e)?p:next;
}

Index distance(Index a,Index b) {return a>b?a-b:b-a;}

PwdbHistory recover(std::span<const double> exported,Series* grid) {
    if (!std::numeric_limits<double>::is_iec559 || std::numeric_limits<double>::digits!=53 ||
        std::fegetround()!=FE_TONEAREST)
        throw std::runtime_error("PWDB replay requires binary64 round-to-nearest arithmetic");
    if (exported.size()<16) throw std::invalid_argument("expected a full PWDB pressure beat");
    const Index m=exported.size()-1;
    PwdbHistory history;
    auto& x=history.pressure_pa;
    x.reserve(m+1);
    for (const auto v:exported) {
        if (!(v>0 && std::isfinite(v))) throw std::invalid_argument("invalid PWDB pressure");
        x.push_back(v*pa_per_mmhg);
    }
    const auto d=quantized((2*x[m]-x[m-1]-x[0])*m);
    for (Index i=0;i<=m;++i) x[i]=quantized(x[i]-d*i/m);
    if (grid) {
        // For q_i=100*x_i, form integer numerators m*q_i+i*(q_0-2*q_m+q_(m-1)).
        // Each is bounded by 5*m*max|q|. The four stencil l1 norms
        // are 6,6,6,20. Require an exact integer in binary64 at every
        // intermediate step, omitting all positive derivative scales.
        grid->resize(m+1);
        for (Index i=0;i<=m;++i) {
            const double q=std::round(100*x[i]);
            if (std::abs(q)*m*(5*6*6*6*20)>=0x1p53)
                throw std::invalid_argument("PWDB integer stencil outside exact precision");
            (*grid)[i]=q;
        }
        const auto change=grid->front()-2*grid->back()+(*grid)[m-1];
        for (Index i=0;i<=m;++i) (*grid)[i]=m*(*grid)[i]+i*change;
    }
    // Use the reconstructed end samples, retaining the rounding in the
    // extrapolation. The rounded value d is only used for inversion.
    history.ramp_pa=x[0]-(x[m]+(x[m]-x[m-1]));
    for (Index i=0;i<=m;++i) {
        x[i]+=i==m?history.ramp_pa:history.ramp_pa*i/m;
        if (x[i]/pa_per_mmhg!=exported[i])
            throw std::invalid_argument("PWDB history does not round-trip; expected unrounded MAT pressure in original order");
        history.changed+=x[i]!=exported[i]*pa_per_mmhg;
    }
    return history;
}

PwdbSelection detect(Series x,const Series& pa,bool grid) {
    PwdbSelection out{};
    auto& r=out.landmarks;
    r.filter=grid?"integer":"history";
    r.p1_fallback="archive";
    auto missing=[&](const char* reason){r.status=reason;return out;};
    const Index n=x.size();
    if (n<=90) return missing("short_cycle");
    const auto trough=std::min_element(x.begin(),x.end());
    const Index origin=trough-x.begin();
    auto time=[&](Index i){return ((origin+i)%n)/rate;};
    r.origin_s=time(0);
    std::rotate(x.begin(),trough,x.end());
    x.push_back(x.front());
    const Index m=x.size();
    const Index s=std::max_element(x.begin(),x.end())-x.begin();
    if (x[s]==x[0]) return missing("flat");
    const auto d1=derivative(x,grid),d2=derivative(d1,grid),d3=derivative(d2,grid);
    const Index ms=std::max_element(d1.begin(),d1.end())-d1.begin();
    r.peak_s=time(s);
    r.ms_s=time(ms);
    auto a=locate(d2,true,2,ms,Pick::strongest);
    if (!a) a=locate(d2,true,1,2);
    if (!a) return missing("no_a");
    r.a_s=time(*a);
    const auto b=locate(d2,false,*a+1,n/4,Pick::strongest);
    if (!b || d2[*b]>=0) return missing("no_b");
    r.b_s=time(*b);
    const auto p1=inflection(d1,d3,*b,grid,r.p1_method);
    if (!p1) return missing("no_p1in");
    r.p1in_s=time(*p1);
    auto e=locate(d2,true,ms,3*m/5,Pick::strongest);
    if (e && !locate(d2,true,ms,*e) && !locate(d3,false,*b+1,*e))
        e=locate(d2,true,*e+1,m);
    if (!e) return missing("no_e");
    r.e_s=time(*e);
    auto c=locate(d2,true,*b+1,*e,Pick::strongest);
    if (!c) c=locate(d3,false,*b+1,*e,Pick::strongest);
    if (!c) return missing("no_c");
    const auto d=locate(d2,false,*c+1,*e,Pick::strongest).value_or(*c);
    r.c_s=time(*c);
    r.d_s=time(d);
    const auto f=locate(d2,false,*e+1,m);
    if (!f) return missing("no_f");
    out.f_s=time(*f);
    auto dia=locate(x,true,*e+1,4*m/5-1);
    if (!dia) dia=locate(d1,true,*e+1,4*m/5-1);
    if (!dia) return missing("no_dia");
    out.dia_s=time(*dia);
    auto p2=later(x,d3,d,*p1,*e);
    if (!p2) return missing("no_p2in");
    r.p2in_s=time(*p2);
    Index first=*p1,second=*p2;
    if (distance(s,first)<=distance(s,second)) first=s;
    else second=s;
    if (auto k=locate(x,true,(first+second)/2+1,*e,Pick::strongest); k && x[*k]>x[second]) second=*k;
    if (auto k=locate(x,true,ms+1,(first+second+1)/2,Pick::strongest); k && x[*k]>x[first]) first=*k;
    r.p1pk_s=time(first);
    r.p2pk_s=time(second);
    const auto [lo,hi]=std::minmax_element(pa.begin(),pa.end());
    r.ap_pa=pa[(second+origin)%n]-pa[(*p1+origin)%n];
    r.aix=*r.ap_pa/(*hi-*lo);
    out.order="ordered";
    if (ms>=s || *p1<=ms) out.order="rise_order";
    else if (first>=second || *p1>=second || *p1>=*p2) out.order="pair_order";
    else if (*e<=s || *e<=*p1) out.order="early_e";
    r.status=out.order=="ordered"?"resolved":"archive_only";
    return out;
}

std::string contrast(const PwdbLandmarks& a,const PwdbLandmarks& b) {
    if (bool(a.aix)!=bool(b.aix)) return "availability";
    if (!a.aix) return "missing";
    if (a.ms_s!=b.ms_s || a.peak_s!=b.peak_s || a.p1in_s!=b.p1in_s ||
        a.p1pk_s!=b.p1pk_s || a.p2in_s!=b.p2in_s || a.p2pk_s!=b.p2pk_s)
        return "landmark";
    return "same";
}
} // namespace

PwdbHistory pwdb_history(std::span<const double> exported) {
    return recover(exported,nullptr);
}

PwdbReplay pwdb_replay(std::span<const double> exported) {
    Series grid;
    const auto h=recover(exported,&grid);
    auto archived=detect(h.pressure_pa,h.pressure_pa,false);
    auto exact=detect(std::move(grid),h.pressure_pa,true);
    auto change=contrast(archived.landmarks,exact.landmarks);
    const auto& p=h.pressure_pa;
    const auto minima=std::count(p.begin(),p.end(),*std::min_element(p.begin(),p.end()));
    return {std::move(archived),std::move(exact),std::move(change),h.ramp_pa,h.changed,Index(minima)};
}
} // namespace eon::wave
