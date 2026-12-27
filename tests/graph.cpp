#include <eonwave/graph.hpp>
#include <eonwave/periodic.hpp>
#include <algorithm>
#include <cmath>
#include <iostream>
#include <numbers>
#include <stdexcept>

using namespace eon::wave;
namespace {
constexpr auto pi = std::numbers::pi;
void require(bool ok, const char* s) {
    if (!ok) throw std::runtime_error(s);
}
void close(Complex a, Complex b, double abs, const char* s) {
    if (!(std::abs(a-b) <= abs + 2.e-10*std::max(std::abs(a),std::abs(b)))) {
        std::cerr << s << " " << a << " != " << b << '\n';
        throw std::runtime_error(s);
    }
}
void rejects(auto&& function) {
    try { function(); }
    catch (const std::exception&) { return; }
    throw std::runtime_error("malformed or singular network accepted");
}
const Vessel v{2.e-4,5.,"test"}, w{8.e-5,7.,"test"};
void existing_tree(Friction friction) {
    const std::vector<Station> tree{{"a",{},0,v,{}},{"b",0,.2,v,{}},{"c",1,.08,w,{}},{"d",1,.1,w,{}}};
    Graph g{{"a","b","c","d"},
        {{"ab","a","b",.2,v,v,9,.015},{"bc","b","c",.08,w,w,1,.015},{"bd","b","d",.1,w,w,6,.015}},
        {},{{"c",2.e7,2.e8,1.e-9},{"d",3.e7,3.e8,2.e-9}},1060,.0035,2};
    const Series q{0,1.e-5,3.e-5,2.e-5,1.e-5,-3.e-6,-1.e-6,1.e-6};
    g.friction=friction;
    LinearModel model{g.rho,g.viscosity,g.profile,0,.015};
    model.friction=friction;
    const auto tree_result = solve_periodic(tree,g.loads,q,.1,3,model);
    for (const auto& bin : tree_result.bins) {
        std::vector<Complex> input(4);
        input[0]=bin.fields[0].q;
        for (double scale : {1.e6,1.e8,1.e9}) {
            const auto r=solve_graph(g,bin.hz,input,scale);
            for (std::size_t i=0; i<4; ++i) {
                close(r.pressure[i],bin.fields[i].p,1.e-10,"recursive pressure");
                if (i) close(r.flow[i-1].end,bin.fields[i].q,1.e-18,"recursive flow");
            }
            require(r.max_imbalance_m3_s<1.e-16 && r.scaled_residual<1.e-12,"node balance");
        }
    }
}
void loop() {
    Graph g{{"i","a","b","o"},{},
        {{"ia","i","a",1.e8},{"ao","a","o",3.e8},{"ib","i","b",2.e8},{"bo","b","o",2.e8},
         {"ab","a","b",1.e8,1.e5,2.e-9}},{{"o",1.e7,9.e7,1.e-9}}};
    const std::vector<Complex> q{1.e-6,0.,0.,0.};
    const auto r=solve_graph(g,0,q);
    // With unit pressure across the bridge, a=15/22 and b=13/22.
    // Transfer = 1/11, total inflow = 23/44, so 4/23 of injected flow crosses.
    close(r.pressure[3],100,1.e-10,"load");
    close(r.links[4].exchange,4.e-6/23.,1.e-19,"bridge");
    close(r.links[4].storage,0.,0.,"zero DC storage");
    const auto h=solve_graph(g,4,q);
    const Complex jw{0.,8*pi};
    const auto dp=h.pressure[1]-h.pressure[2];
    close(h.links[4].storage,dp*jw*2.e-9,1.e-18,"storage");
    close(h.links[4].exchange,dp/(1.e8+jw*1.e5),1.e-18,"exchange");
    close(h.terminal[0],q[0],1.e-18,"internal links cancel");
    std::swap(g.links[4].start,g.links[4].end);
    const auto reverse=solve_graph(g,4,q);
    close(reverse.links[4].exchange,-h.links[4].exchange,1.e-18,"reverse");
    g.links[4].resistance=g.links[4].inertance=0;
    const auto wall=solve_graph(g,4,q);
    close(wall.links[4].exchange,0.,0.,"impermeable septum");
    require(std::abs(wall.links[4].storage)>1.e-12,"membrane storage vanished");
}
void taper() {
    Graph g{{"a","b"},{{"ab","a","b",.23,v,w}}, {}, {{"b",2.e7,2.e8,1.e-9}},1060,.0035,2};
    const std::vector<Complex> input{1.e-6,0.};
    const double expected = 2.2e8+8*pi*g.viscosity*.23/(v.area_m2*w.area_m2);
    double previous=1.e99;
    for (auto n : {8u,16u,32u,64u,128u}) {
        g.segments.front().slices=n;
        auto f=solve_graph(g,0,input);
        const auto error=std::abs(f.pressure[0]/input[0]-expected);
        require(error<previous*.26,"linear taper DC refinement");
        previous=error;
    }
    auto f=solve_graph(g,3.25,input);
    std::swap(g.segments[0].inlet,g.segments[0].outlet);
    std::swap(g.segments[0].start,g.segments[0].end);
    const auto flipped=solve_graph(g,3.25,input);
    close(f.pressure[0],flipped.pressure[0],1.e-10,"taper reversal");
    close(f.flow[0].end,-flipped.flow[0].start,1.e-18,"taper flow reversal");
    g.segments[0].length_m=1.e6;
    close(solve_graph(g,100.,input).terminal.front(),0.,1.e-25,"long attenuating segment");
    g.nodes.emplace_back("orphan");
    rejects([&]{ solve_graph(g,0,std::vector<Complex>(3)); });
    g.nodes.pop_back();
    g.segments[0].slices=0;
    rejects([&]{ solve_graph(g,1,input); });
    g.segments[0].slices=1;
    rejects([&]{ solve_graph(g,-1,input); });
    g.links.push_back({"ab","a","b",1.e7});
    rejects([&]{ solve_graph(g,0,input); });
    g.links[0].id="septum";
    g.links[0].compliance=-1.;
    rejects([&]{ solve_graph(g,0,input); });
    g.links.clear();
    g.viscosity=0;
    g.segments.push_back({"ideal_parallel","a","b",1.,v,v});
    rejects([&]{ solve_graph(g,0,input); });
}
} // namespace

int main() {
    existing_tree(Friction::fixed_profile);
    existing_tree(Friction::womersley);
    loop();
    taper();
    std::cout << "PASS recursive tree, passive bridge, septum, taper and singular circuits\n";
}
