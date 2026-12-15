#include <eonwave/transient.hpp>
#include <cmath>
#include <numbers>
#include <stdexcept>

using namespace eon::wave;
namespace {
void check(bool ok) {
    if (!ok) throw std::runtime_error("stenosis test failed");
}
void near(double a,double b,double tol=1.e-9) {
    check(std::abs(a-b)<=tol);
}
template<class F> void rejects(F f) {
    try { f(); } catch (const std::invalid_argument&) { return; }
    throw std::runtime_error("invalid stenosis accepted");
}
constexpr double rho=1060,area=.0001,z=rho*5/area,dt=.001,q0=2.e-5,p0=9000;
const Vessel v{area,5,"test"};
const std::vector<Station> tree{{"root",{},0,v,{}},{"a",0,.02,v,{}},
                                {"b",1,.02,v,{}},{"c",1,.02,v,{}}};
const std::vector<RCR> loads{{"b",z,1.e8,1.e-8},{"c",z,2.e8,1.e-8}};
}

int main() {
    const Stenosis s{"b",.015,.75};
    const auto law=s.coefficients(area,rho);
    const double diameter=std::sqrt(4*area/std::numbers::pi),u=q0/area;
    const double re=rho*u*diameter/.004,kv=32*.015/diameter*16;
    const double expected=rho*u*u*(kv/re+1.52/2*9);
    for (double sign:{1.,0.,-1.}) {
        const double q=q0*sign;
        near(law.drop(q),sign*expected);
        near(law.flow(z*q+sign*expected,z),q,1.e-19);
        const double h=1.e-10;
        if (sign) near(law.slope(q),(law.drop(q+h)-law.drop(q-h))/(2*h),.01);
        check(law.drop(q)*q>=0);
    }
    const auto plain=Stenosis{"b",.015,0}.coefficients(area,rho);
    near(plain.drop(q0),128*.004*.015*q0/(std::numbers::pi*std::pow(diameter,4)));
    near(plain.flow(z*q0+plain.drop(q0),z),q0,1.e-19);

    // Three losses, including both daughters of the same bifurcation.
    // Launch a pulse and its negative. No terminal echo reaches this node
    // before step 12. Input order is deliberately different from tree order.
    const std::vector<Stenosis> specs{{"c",.01,.5},{"a",.01,.25},s};
    CharacteristicTree net(tree,loads,dt,rho,p0,specs);
    double last=0;
    for (int i=0;i<=7;++i) {
        const double q=i==0?q0:i==1?-q0:0;
        const auto port=net.ports(p0,1.e-8);
        net.step(q);
        const auto x=net.stenosis_samples();
        near(net.sample().pressure[0],port.intercept+port.z0*q+port.inlet.drop(q));
        near(x[1].downstream_pa,p0+z*q);
        near(x[1].q_m3_s,q,1.e-19);
        if (i<4) near(x[2].q_m3_s,0,1.e-19);
        for (auto a:x) {
            near(a.upstream_pa-a.downstream_pa,a.drop_pa);
            check(a.power_w>=0 && a.reflection>0 && a.reflection<1);
        }
        if (i==4 || i==5) {
            const double incident=i==4?q0:-q0;
            near(x[0].upstream_pa,x[2].upstream_pa);
            const double node=x[2].upstream_pa-p0;
            near(2*incident-node/z,x[0].q_m3_s+x[2].q_m3_s,1.e-18);
            near(x[2].downstream_pa,p0+z*x[2].q_m3_s);
            check(x[0].q_m3_s/incident>x[2].q_m3_s/incident);
            if (i==4) last=node;
            else near(node,-last);
        }
        if (i==6 || i==7) {
            const auto y=net.sample();
            const double reflected=(i==6?1:-1)*(last-z*q0);
            near(y.pressure[1],p0+reflected);
            near(y.flow[1],-reflected/z,1.e-18);
            near(y.flow[2]+y.flow[3],(i==6?1:-1)*(2*q0-last/z),1.e-18);
        }
    }
    auto bad=[](std::vector<Stenosis> cases) {
        rejects([&]{ CharacteristicTree tmp(tree,loads,dt,rho,p0,cases); });
    };
    bad({s,s});
    for (Stenosis a:std::vector<Stenosis>{{"d",.01,.7},{"a",.021,.5},{"b",.01,1},
        {"b",.01,-.01},{"b",0,.5},{"b",.01,.7,0},{"b",.01,.7,.004,-1}}) bad({a});
}
