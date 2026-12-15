#include <eonwave/transient.hpp>
#include <algorithm>
#include <cmath>
#include <stdexcept>
#include <unordered_map>

namespace eon::wave {
double CharacteristicTree::Tube::read(const Series& x,double lag) const {
    const auto offset=static_cast<std::size_t>(lag);
    const auto j=(cursor+x.size()-offset)%x.size();
    return std::lerp(x[j],x[j?j-1:x.size()-1],lag-offset);
}

CharacteristicTree::CharacteristicTree(std::span<const Station> tree,std::span<const RCR> loads,
                                       double dt,double rho,double pout):pout_(pout) {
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
        if (std::abs(r.proximal-v.z)>v.z*1.e-10) throw std::invalid_argument("expected Rp=Zc");
        // pc' = (2 Rd F/(Rd+2Zc) - pc)/tau, F is the incident pressure.
        // Exact step for linearly varying F. The reflected pressure is pc/2.
        v.ratio=r.distal/(r.distal+2*v.z);
        const double h=dt/(2*v.z*v.ratio*r.compliance);
        if (!(h>0 && std::isfinite(h))) throw std::invalid_argument("invalid terminal relaxation");
        v.b=-std::expm1(-h);
        v.a=h<1.e-4?h*(.5-h*(1./6-h/24)):1-v.b/h;
        by_id.erase(s.id);
    }
    if (!by_id.empty()) throw std::invalid_argument("RCR outside leaf set");
}

void CharacteristicTree::step(double inflow) {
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
    pressure_[0]=(pressure_[0]+inflow)/conductance_[0];
    for (std::size_t i=1;i<tubes_.size();++i) {
        auto& v=tubes_[i];
        if (v.ratio>0) {
            v.pc+=v.b*(2*v.ratio*v.last_incident-v.pc)
                  +2*v.ratio*v.a*(incoming_[i]-v.last_incident);
            v.last_incident=incoming_[i];
            pressure_[i]=incoming_[i]+.5*v.pc;
        } else pressure_[i]/=conductance_[i];
        v.forward[v.cursor]=pressure_[v.parent]-returning_[i];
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
        if (v.ratio>0) s.terminal_flow[i]=(incoming_[i]-.5*v.pc)/v.z;
    }
    return s;
}
} // namespace eon::wave
