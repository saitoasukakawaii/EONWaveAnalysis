#include <eonwave/pwdb.hpp>
#include <algorithm>
#include <cmath>
#include <limits>
#include <source_location>
#include <stdexcept>

using namespace eon::wave;
namespace {
void check(bool ok,std::source_location at=std::source_location::current()) {
    if (!ok) throw std::runtime_error("PWDB replay invariant at line "+std::to_string(at.line()));
}
template<class F> void reject(F f) {
    try {f();} catch (const std::invalid_argument&) {return;}
    throw std::runtime_error("invalid archive input accepted");
}
} // namespace

int main() {
    // Build the original records on the decimal grid. A different
    // terminal slope for each length exercises both ramp directions.
    std::size_t changed=0;
    for (std::size_t n=16;n<531;++n) {
        Series x(n);
        for (std::size_t i=0;i<n;++i)
            x[i]=(980001+((i+1)*57+(i*13+n)%511)%34821)/100.;
        if (n%2) std::reverse(x.begin(),x.end());
        const auto m=n-1;
        const double ramp=x[0]-(x[m]+(x[m]-x[m-1]));
        Series exported(n);
        for (std::size_t i=0;i<n;++i) {
            x[i]+=i==m?ramp:ramp*i/m;
            exported[i]=x[i]/133.33;
        }
        const auto h=pwdb_history(exported);
        check(h.pressure_pa==x && h.ramp_pa==ramp);
        const auto r=pwdb_replay(exported);
        check(r.changed==h.changed && r.ramp_pa==h.ramp_pa);
        changed+=h.changed;
        if (n<=90) check(r.archive.landmarks.status=="short_cycle");
        for (const auto* selection:{&r.archive,&r.grid}) {
            const auto& a=selection->landmarks;
            if (a.aix) {
                const auto j=std::lround(*a.p1in_s*500);
                const auto k=std::lround(*a.p2pk_s*500);
                check(*a.ap_pa==x.at(k)-x.at(j));
                check(a.status=="resolved" || a.status=="archive_only");
            } else check(!a.ap_pa && selection->order.empty());
        }
        exported[n/2]=std::nextafter(exported[n/2],0.);
        reject([&]{pwdb_history(exported);});
    }
    check(changed>0);
    const auto flat=pwdb_replay(Series(180,13333./133.33));
    check(flat.change=="missing" && flat.archive.landmarks.status=="flat");
    for (auto value:{0.,-1.,std::numeric_limits<double>::infinity(),
                     std::numeric_limits<double>::quiet_NaN(),std::numeric_limits<double>::max()})
        reject([&]{pwdb_replay(Series(128,value));});
    reject([]{pwdb_replay(Series(15,100.));});
    reject([]{pwdb_replay(Series(512,1.e8));});
}
