#include <eonwave/transient.hpp>
#include <algorithm>
#include <cmath>
#include <numeric>
#include <stdexcept>
#include <unordered_map>

namespace eon::wave {
double CharacteristicTree::Tube::read(const Series& x,double lag) const {
    const auto offset=static_cast<std::size_t>(lag);
    const auto j=(cursor+x.size()-offset)%x.size();
    return std::lerp(x[j],x[j?j-1:x.size()-1],lag-offset);
}

CharacteristicTree::CharacteristicTree(std::span<const Station> tree,std::span<const RCR> loads,
                                       double dt,double rho,double pout,
                                       std::span<const Stenosis> stenoses):pout_(pout),dt_(dt) {
    scatter(tree,rho);
    const auto n=tree.size();
    if (n<2 || !(dt>0) || !std::isfinite(dt+pout))
        throw std::invalid_argument("invalid transient network");
    tubes_.resize(n);
    conductance_.resize(n);
    pressure_.resize(n);
    incoming_.resize(n);
    returning_.resize(n);
    std::unordered_map<std::string,const RCR*> by_id;
    for (const auto& load:loads)
        if (!by_id.emplace(load.id,&load).second)
            throw std::invalid_argument("duplicate RCR terminal");
    std::vector<bool> branch(n);
    for (std::size_t i=1;i<n;++i) branch[*tree[i].parent]=true;
    for (std::size_t i=1;i<n;++i) {
        const auto& s=tree[i];
        auto& v=tubes_[i];
        v.parent=*s.parent;
        if (!v.parent && i>1) throw std::invalid_argument("expected single inlet");
        tubes_[v.parent].children.push_back(i);
        v.z=s.vessel.impedance(rho);
        v.delay=s.length_m/(dt*s.vessel.speed_m_s);
        if (!(v.delay>=2 && v.delay<1.e7))
            throw std::invalid_argument("need at least two substeps per shortest segment and fewer than 1e7 per tube");
        v.forward.resize(static_cast<std::size_t>(v.delay)+2);
        v.backward.resize(v.forward.size());
        conductance_[i]+=1/v.z;
        conductance_[v.parent]+=1/v.z;
        if (branch[i]) continue;
        if (!by_id.contains(s.id) || s.load)
            throw std::invalid_argument("expected one RCR per terminal");
        const auto& r=*by_id.at(s.id);
        r.impedance(0);
        // P = 2F-Zc Q = pc+Rp Q, so Q = (2F-pc)/(Zc+Rp).
        // Integrate C pc' = Q-pc/Rd exactly for linearly varying F.
        v.half_sum=std::midpoint(r.proximal,v.z);
        v.incident_gain=r.proximal/v.half_sum;
        v.compliance=r.compliance;
        v.distal=r.distal;
        v.weight=1/(r.compliance/dt+.5/v.half_sum+1/r.distal);
        v.slope=v.weight/r.distal;
        v.ratio=r.distal/(r.distal+2*v.half_sum);
        const double h=dt/(2*v.half_sum*v.ratio*r.compliance);
        if (!(h>0 && std::isfinite(h))) throw std::invalid_argument("invalid terminal relaxation");
        v.b=-std::expm1(-h);
        v.a=h<1.e-4?h*(.5-h*(1./6-h/24)):1-v.b/h;
        by_id.erase(s.id);
    }
    if (!by_id.empty()) throw std::invalid_argument("RCR outside leaf set");
    samples_.resize(stenoses.size());
    for (std::size_t j=0;j<stenoses.size();++j) {
        const auto& s=stenoses[j];
        auto it=std::find_if(tree.begin()+1,tree.end(),[&](const Station& v){return v.id==s.id;});
        if (it==tree.end() || s.length_m>it->length_m)
            throw std::invalid_argument("unknown or too short stenosis host "+s.id);
        auto& v=tubes_[it-tree.begin()];
        if (v.lesion) throw std::invalid_argument("duplicate stenosis "+s.id);
        v.lesion=j;
        v.loss=s.coefficients(it->vessel.area_m2,rho);
        tubes_[v.parent].nonlinear=true;
    }
}

CirculationPorts CharacteristicTree::ports(double venous_pa,double compliance) const {
    if (!(compliance>0) || !std::isfinite(compliance/dt_) || !std::isfinite(venous_pa))
        throw std::invalid_argument("invalid venous compliance or pressure");
    // For zero-based current cursor, the next arrival is delay-1 steps old.
    const auto& first=tubes_[1];
    const double p0=pout_+2*first.read(first.backward,first.delay-1);
    double y=compliance/dt_,rhs=y*(venous_pa-pout_);
    for (const auto& v:tubes_) if (v.ratio>0) {
        const double incident=v.read(v.forward,v.delay-1);
        const double base=v.weight*(v.compliance/dt_*v.pc+incident/v.half_sum);
        rhs+=base/v.distal;
        y+=(1-v.slope)/v.distal;
    }
    return {p0,first.z,pout_+rhs/y,1/y,first.loss};
}

double CharacteristicTree::stored_volume_change() const {
    double volume=0;
    for (std::size_t i=1;i<tubes_.size();++i) {
        const auto& v=tubes_[i];
        // A linearly interpolated delay of m+f samples stores m complete
        // samples and fraction f of the next oldest, in each direction.
        const auto m=static_cast<std::size_t>(v.delay);
        double sum=0;
        for (std::size_t j=0;j<=m;++j) {
            const auto k=(v.cursor+v.forward.size()-j)%v.forward.size();
            sum+=(j==m?v.delay-m:1.)*(v.forward[k]+v.backward[k]);
        }
        volume+=dt_*sum/v.z+v.compliance*v.pc;
    }
    return volume;
}

void CharacteristicTree::step(double inflow) {
    advance(inflow,{});
}

void CharacteristicTree::step_coupled(double inflow,double venous_end_pa) {
    if (!std::isfinite(venous_end_pa)) throw std::invalid_argument("invalid venous pressure");
    advance(inflow,venous_end_pa);
}

std::span<const StenosisSample> CharacteristicTree::stenosis_samples() const {
    if (!started_) throw std::logic_error("no transient state");
    return samples_;
}

double CharacteristicTree::junction_pressure(std::size_t i) const {
    // Each outward flow is strictly increasing in node pressure. Their
    // sum changes sign between the smallest and largest zero-flow heads.
    const auto& parent=tubes_[i];
    double lo=2*incoming_[i],hi=lo;
    for (auto j:parent.children) {
        lo=std::min(lo,2*returning_[j]);
        hi=std::max(hi,2*returning_[j]);
    }
    double p=std::clamp(pressure_[i]/conductance_[i],lo,hi);
    for (int k=0;k<80;++k) {
        double balance=(p-2*incoming_[i])/parent.z,derivative=1/parent.z;
        for (auto j:parent.children) {
            const auto& v=tubes_[j];
            const double q=v.loss.flow(p-2*returning_[j],v.z);
            balance+=q;
            derivative+=1/(v.z+v.loss.slope(q));
        }
        if (balance==0) return p;
        if (balance<0) lo=p;
        else hi=p;
        const double trial=p-balance/derivative;
        if (trial==p) return p;
        p=trial>lo && trial<hi ? trial : std::midpoint(lo,hi);
        if (p==lo || p==hi) return p;
    }
    throw std::runtime_error("stenosis junction failed to converge");
}

void CharacteristicTree::advance(double inflow,Scalar venous_end_pa) {
    if (!std::isfinite(inflow)) throw std::invalid_argument("nonfinite inflow");
    flow_=inflow;
    std::fill(pressure_.begin(),pressure_.end(),0.);
    for (std::size_t i=1;i<tubes_.size();++i) {
        auto& v=tubes_[i];
        if (started_) v.cursor=(v.cursor+1)%v.forward.size();
        incoming_[i]=v.read(v.forward,v.delay);
        returning_[i]=v.read(v.backward,v.delay);
        pressure_[i]+=2*incoming_[i]/v.z;
        pressure_[v.parent]+=2*returning_[i]/v.z;
    }
    pressure_[0]=(pressure_[0]+inflow)/conductance_[0]+tubes_[1].loss.drop(inflow);
    for (std::size_t i=1;i<tubes_.size();++i) {
        auto& v=tubes_[i];
        if (v.ratio>0) {
            if (venous_end_pa) {
                // Backward Euler, same RCR elimination as in ports().
                v.pc=v.weight*(v.compliance/dt_*v.pc+incoming_[i]/v.half_sum)
                    +v.slope*(*venous_end_pa-pout_);
            } else v.pc+=v.b*(2*v.ratio*v.last_incident-v.pc)
                  +2*v.ratio*v.a*(incoming_[i]-v.last_incident);
            v.last_incident=incoming_[i];
            pressure_[i]=v.incident_gain*incoming_[i]+(.5*v.z/v.half_sum)*v.pc;
        } else if (v.nonlinear) pressure_[i]=junction_pressure(i);
        else pressure_[i]/=conductance_[i];
        const double up=pressure_[v.parent];
        if (v.lesion) {
            const double q=v.parent?v.loss.flow(up-2*returning_[i],v.z):inflow;
            const double dp=v.loss.drop(q),slope=v.loss.slope(q);
            // Evaluate downstream from the characteristic to avoid
            // cancellation in up-dp for severe stenoses.
            v.forward[v.cursor]=returning_[i]+v.z*q;
            samples_[*v.lesion]={pout_+up,pout_+2*returning_[i]+v.z*q,q,dp,q*dp,
                                 slope,slope/(2*v.z+slope)};
            if (!std::isfinite(q*dp) || !std::isfinite(slope) || !std::isfinite(up))
                throw std::overflow_error("stenosis overflow");
        } else v.forward[v.cursor]=up-returning_[i];
        v.backward[v.cursor]=pressure_[i]-incoming_[i];
        if (!std::isfinite(v.forward[v.cursor]) || !std::isfinite(v.backward[v.cursor]))
            throw std::overflow_error("characteristic overflow");
    }
    started_=true;
}

TransientSample CharacteristicTree::sample() const {
    if (!started_) throw std::logic_error("no transient state");
    const auto n=tubes_.size();
    TransientSample s{Series(n),Series(n),Series(n)};
    s.pressure[0]=pressure_[0]+pout_;
    s.flow[0]=flow_;
    for (std::size_t i=1;i<n;++i) {
        const auto& v=tubes_[i];
        const auto f=v.read(v.forward,.5*v.delay),b=v.read(v.backward,.5*v.delay);
        s.pressure[i]=pout_+f+b;
        s.flow[i]=(f-b)/v.z;
        if (v.ratio>0) s.terminal_flow[i]=(incoming_[i]-.5*v.pc)/v.half_sum;
    }
    return s;
}
} // namespace eon::wave
