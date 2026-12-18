#pragma once
#include "inverse_detail.hpp"
#include <algorithm>
#include <array>
#include <unordered_map>

namespace eon::wave::inverse_detail {
using Spectrum=std::vector<Complex>;
constexpr double amplitude=1.e-6;

struct Frequency {
    double omega;
    Spectrum z,flow;
    std::vector<Spectrum> feedback,transfer; // [receiving port or channel][excited port]
    Spectrum observed,drive;
    Series weight;
};

// An added series pressure u_j Z_j Q'_j produces linear changes in every
// port current and channel. Calibrate a column with a doubled impedance,
// then solve the coupled feedback equations for arbitrary new loads.
struct Network {
    std::span<const Station> tree;
    std::span<const RCR> baseline;
    const InverseOptions& options;
    std::span<const Measurement> sensors;
    double period;
    std::vector<Frequency> bins;

    PeriodicSolution unit(std::span<const RCR> loads) const {
        Series impulse(2*std::size_t(options.harmonics)+1);
        impulse[0]=amplitude*impulse.size();
        auto model=options.model;
        model.outflow_pa=0;
        return solve_periodic(tree,loads,impulse,period/impulse.size(),options.harmonics,model);
    }
    Network(std::span<const Station> t,std::span<const RCR> loads,const InverseOptions& o,
            std::span<const Measurement> channels,std::span<const double> inflow,
            double dt,std::span<const double> before={})
        :tree(t),baseline(loads),options(o),sensors(channels),period(inflow.size()*dt) {
        require(inflow.size()>=3 && dt>0 && std::isfinite(period) && o.harmonics>0 &&
                o.harmonics<=(inflow.size()-1)/2 && !baseline.empty(),"invalid design grid or loads");
        const auto n=loads.size(),m=channels.size();
        std::unordered_map<std::string,std::size_t> ids;
        for (std::size_t i=0;i<t.size();++i) ids.emplace(t[i].id,i);
        const auto ref=unit(loads);
        std::vector<std::size_t> stations;
        for (const auto& r:loads) stations.push_back(ids.at(r.id));
        const unsigned start=o.include_mean?0:1;
        for (unsigned k=start;k<=o.harmonics;++k) {
            const auto& a=ref.bins[k];
            const auto q=coefficient(inflow,k)/amplitude;
            const auto dq=before.empty()?Complex{}:q-coefficient(before,k)/amplitude;
            Frequency f{};
            f.omega=two_pi*a.hz;
            for (std::size_t i=0;i<n;++i) {
                f.z.push_back(loads[i].impedance(a.hz));
                f.flow.push_back(a.fields[stations[i]].q*q);
            }
            for (const auto& ch:channels) {
                if (!before.empty()) {
                    f.observed.push_back(coefficient(ch.after,k)-coefficient(ch.before,k));
                    f.drive.push_back(value(a,ch)*dq);
                }
                const double divisor=before.empty()?1.:double(m);
                f.weight.push_back(std::sqrt((k?2.:1.)/divisor)/ch.scale);
            }
            f.feedback.assign(n,Spectrum(n));
            f.transfer.assign(m,Spectrum(n));
            bins.push_back(std::move(f));
        }
        std::vector<RCR> trial(loads.begin(),loads.end());
        for (std::size_t j=0;j<n;++j) {
            const auto& r=loads[j];
            trial[j]={r.id,2*r.proximal,2*r.distal,.5*r.compliance};
            const auto doubled=unit(trial);
            trial[j]=r;
            for (unsigned k=start;k<=o.harmonics;++k) {
                const auto& a=ref.bins[k];
                const auto& b=doubled.bins[k];
                auto& f=bins[k-start];
                const auto port=b.fields[stations[j]].q;
                require(std::abs(port)>0,"unresolved terminal transfer, reduce bandwidth");
                for (std::size_t i=0;i<n;++i) {
                    const auto p=stations[i];
                    f.feedback[i][j]=(b.fields[p].q-a.fields[p].q)/port;
                    check(std::abs(f.feedback[i][j]));
                }
                for (std::size_t c=0;c<m;++c) {
                    f.transfer[c][j]=(value(b,channels[c])-value(a,channels[c]))/port;
                    check(std::abs(f.transfer[c][j]));
                }
            }
        }
    }
};
struct Port {
    Complex u,dr,dc;
};
inline Port change(const RCR& r,const Frequency& f,std::size_t j,double rd_factor,double c_factor) {
    const double rd=r.distal*rd_factor;
    const Complex s{0,f.omega*rd*r.compliance*c_factor},v=1.+s;
    const auto dr=rd/(f.z[j]*v*v);
    return {(r.proximal+rd/v-f.z[j])/f.z[j],dr,-s*dr};
}

template<int N>
struct LeastSquares {
    using Vector=std::array<double,N>;
    using Matrix=std::array<Vector,N>;
    struct Normal {
        double loss=0;
        Vector g{};
        Matrix h{};
    };

    // Damped positive definite normal equations, with variables pinned at
    // a box face only when the negative gradient points out of the box.
    static Vector direction(const Normal& s,const Vector& x,const Vector& active,double lo,double hi,double damping) {
        Matrix a=s.h;
        Vector b=s.g;
        double scale=0;
        for (int i=0;i<N;++i) scale=std::max(scale,a[i][i]);
        if (!scale) return {};
        for (int i=0;i<N;++i) {
            a[i][i]+=scale*damping;
            b[i]=-b[i];
            if (!active[i] || (x[i]<=lo && b[i]<0) || (x[i]>=hi && b[i]>0)) {
                for (int j=0;j<N;++j) a[i][j]=a[j][i]=0;
                a[i][i]=1;
                b[i]=0;
            }
        }
        for (int i=0;i<N;++i) {
            for (int j=i+1;j<N;++j) {
                const auto t=a[j][i]/a[i][i];
                b[j]-=t*b[i];
                for (int k=i;k<N;++k) a[j][k]-=t*a[i][k];
            }
        }
        for (int i=N-1;i>=0;--i) {
            for (int k=i+1;k<N;++k) b[i]-=a[i][k]*b[k];
            b[i]/=a[i][i];
        }
        return b;
    }

    // Jacobi rotations on the active Gram matrix.
    static std::pair<double,double> sensitivities(Matrix h,const Vector& active) {
        for (int sweep=0;sweep<20;++sweep) {
            bool done=true;
            for (int i=0;i<N;++i) for (int j=i+1;j<N;++j) {
                if (!active[i] || !active[j] || std::abs(h[i][j])<=1.e-15*(h[i][i]+h[j][j])) continue;
                done=false;
                const auto angle=.5*std::atan2(2*h[i][j],h[j][j]-h[i][i]);
                const auto c=std::cos(angle),s=std::sin(angle);
                for (int k=0;k<N;++k) {
                    const auto u=h[i][k],v=h[j][k];
                    h[i][k]=c*u-s*v; h[j][k]=s*u+c*v;
                }
                for (int k=0;k<N;++k) {
                    const auto u=h[k][i],v=h[k][j];
                    h[k][i]=c*u-s*v; h[k][j]=s*u+c*v;
                }
                h[i][j]=h[j][i]=0;
            }
            if (done) break;
        }
        double low=INFINITY,high=0;
        for (int i=0;i<N;++i) if (active[i]) {
            low=std::min(low,h[i][i]); high=std::max(high,h[i][i]);
        }
        return {std::sqrt(std::max(0.,low)),std::sqrt(high)};
    }
};
} // namespace eon::wave::inverse_detail
