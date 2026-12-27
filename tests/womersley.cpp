#include <eonwave/impedance.hpp>
#include <cmath>
#include <iostream>
#include <numbers>
#include <stdexcept>

using namespace eon::wave;
namespace {
constexpr double pi=std::numbers::pi;

void close(double x,double expected,double tolerance) {
    if (!(std::abs(x-expected)<=tolerance)) {
        std::cerr<<x<<" != "<<expected<<" within "<<tolerance<<'\n';
        throw std::runtime_error("longitudinal impedance mismatch");
    }
}

// Unit radius, density and viscosity. Multiply by pi so that Z(0) = 8.
Complex normalized(Complex t) {
    return pi*longitudinal_impedance(t,pi,1.,1.,Friction::womersley);
}

void table3() {
    // J. R. Womersley (1955), Table 3. Epsilon is relative to sine
    // for a cosine pressure gradient, hence 90 degrees minus the lag.
    struct Point { double alpha,amplitude,epsilon_deg; };
    constexpr Point points[]={{.5,.1249,87.61},{1,.1232,80.55},{2,.1031,56.74},
                             {3,.0685,35.70},{4,.0441,24.43},{6,.0220,15.18},
                             {8,.0131,11.06},{9.5,.0096,9.18}};
    for (auto [alpha,amplitude,epsilon]:points) {
        const auto admittance=1./normalized({0,alpha*alpha});
        close(std::abs(admittance),amplitude,.00005);
        close(90+std::arg(admittance)*180/pi,epsilon,.005);
    }
}

void limits() {
    close(std::abs(normalized(0.)-8.),0.,2.e-15);
    close(normalized({0,1.e-12}).imag()/1.e-12,4./3,1.e-14);
    close(std::abs(longitudinal_impedance({0,2},.01,1050,0,Friction::womersley)
                   -Complex{0,210000}),0.,1.e-10);
    // Independent references: scipy.special.ive(0,sqrt(t))/ive(2,sqrt(t))*t.
    // Sample both sides of |sqrt(t)|=64 and complex CQ frequencies.
    struct Reference { Complex t,expected; };
    const Reference samples[]={
        {{0,1},{8.006936016914155,1.3331021671624341}},
        {{0,400},{31.416688027570068,428.1421233563256}},
        {{0,4095.872001},{93.54968095074926,4186.33790083674}},
        {{0,4096},{93.55109451718161,4186.467314726567}},
        {{0,4096.128001},{93.55250808363445,4186.596730616372}},
        {{0,1.e8},{14145.135888900084,100014142.13535853}},
        {{3,2},{11.964032502616236,2.593014619124641}},
        {{4000,2000},{4133.225496034061,2030.7157447067516}},
        {{1.e8,0},{100020003.00037502,0}}};
    for (auto [t,ref]:samples) {
        const auto z=normalized(t);
        close(z.real(),ref.real(),2.e-12*ref.real());
        close(z.imag(),ref.imag(),2.e-13*ref.imag());
        close(std::abs(normalized(std::conj(t))-std::conj(z)),0.,1.e-14*std::abs(z));
    }
    for (auto s:{Complex{-1,1},Complex{0,INFINITY}}) {
        try { normalized(s); }
        catch (const std::invalid_argument&) { continue; }
        throw std::runtime_error("invalid Laplace point accepted");
    }
}
} // namespace

int main() {
    table3();
    limits();
    std::cout<<"PASS Womersley 1955 Table 3, Laplace samples and limits\n";
}
