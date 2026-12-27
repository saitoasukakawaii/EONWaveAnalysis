#pragma once
#include <eonwave/wave.hpp>
#include <algorithm>
#include <bit>
#include <limits>
#include <numbers>
#include <numeric>
#include <stdexcept>

namespace eon::wave::detail {
// Unnormalized complex FFT in both directions. Forward uses exp(-i*w*t).
struct Radix2 {
    std::size_t size;
    std::vector<Complex> roots;
    explicit Radix2(std::size_t n):size(n),roots(n/2+1) {
        if (n<2 || !std::has_single_bit(n)) throw std::invalid_argument("invalid FFT length");
        for (std::size_t i=0;i<roots.size();++i) roots[i]=std::polar(1.,-2*std::numbers::pi*i/size);
        roots.back()=-1.;
    }
    void transform(std::span<Complex> work,bool inverse) const {
        if (work.size()!=size) throw std::invalid_argument("FFT size mismatch");
        for (std::size_t i=1,j=0;i<size;++i) {
            auto bit=size/2;
            for (;j&bit;bit>>=1) j^=bit;
            j^=bit;
            if (i<j) std::swap(work[i],work[j]);
        }
        for (std::size_t half=1;half<size;half*=2) {
            const auto jump=size/(2*half);
            for (std::size_t start=0;start<size;start+=2*half)
                for (std::size_t i=0;i<half;++i) {
                    const auto w=roots[i*jump];
                    const auto a=work[start+i],b=work[start+i+half]*(inverse?std::conj(w):w);
                    work[start+i]=a+b;
                    work[start+i+half]=a-b;
                }
        }
    }
};

// Plan for the actual period, including prime lengths. The convolution
// is zero-padded internally, never the original time history. Inverse
// and forward transforms are both unscaled, just as in Radix2.
class Transform {
    std::optional<Radix2> fft;
    std::vector<Complex> roots,chirp,kernel;
public:
    const std::size_t size;
    explicit Transform(std::size_t n):size(n) {
        if (n<2 || n>std::numeric_limits<std::size_t>::max()/4)
            throw std::invalid_argument("invalid transform length");
        if (std::has_single_bit(n)) {
            fft.emplace(n);
        } else if (n<256) {
            // Direct convolution for short stepped orifice cycles.
            roots.resize(n);
            roots[0]=1.;
            for (std::size_t j=1;j<=(n-1)/2;++j) {
                roots[j]=std::polar(1.,-2.*std::numbers::pi*j/n);
                roots[n-j]=std::conj(roots[j]);
            }
            if (!(n%2)) roots[n/2]=-1.;
        } else {
            // Bluestein (1970). Compute j^2 modulo 2n by differences
            // to retain small phases at high orders without overflow.
            const auto m=std::bit_ceil(2*n-1);
            fft.emplace(m);
            chirp.resize(n);
            kernel.resize(m);
            std::size_t phase=0;
            for (std::size_t j=0;j<n;++j) {
                chirp[j]=phase==n?Complex{-1.}:std::polar(1.,-std::numbers::pi*phase/n);
                kernel[j]=std::conj(chirp[j]);
                if (j) kernel[m-j]=kernel[j];
                phase=(phase+2*j+1)%(2*n);
            }
            fft->transform(kernel,false);
            for (auto& v:kernel) v/=double(m);
        }
    }

    void transform(std::vector<Complex>& v,bool inverse) const {
        if (v.size()!=size) throw std::invalid_argument("transform size mismatch");
        if (!roots.empty()) {
            std::vector<Complex> y(size);
            for (std::size_t h=0;h<size;++h)
                for (std::size_t i=0;i<size;++i) {
                    const auto w=roots[(i*h)%size];
                    y[h]+=v[i]*(inverse?std::conj(w):w);
                }
            v.swap(y);
            return;
        }
        if (chirp.empty()) return fft->transform(v,inverse);
        std::vector<Complex> y(kernel.size());
        for (std::size_t j=0;j<size;++j) y[j]=(inverse?std::conj(v[j]):v[j])*chirp[j];
        fft->transform(y,false);
        for (std::size_t j=0;j<kernel.size();++j) y[j]*=kernel[j];
        fft->transform(y,true);
        for (std::size_t j=0;j<size;++j) {
            const auto t=y[j]*chirp[j];
            v[j]=inverse?std::conj(t):t;
        }
    }

    // Contiguous normalized two-sided bins from DC to high, excluding
    // Nyquist. Center the data to isolate a potentially large DC offset.
    std::vector<Complex> coefficients(std::span<const double> data,std::size_t high) const {
        if (data.size()!=size || high>(size-1)/2) throw std::invalid_argument("invalid transform band");
        const auto [lo,hi]=std::minmax_element(data.begin(),data.end());
        const double offset=std::midpoint(*lo,*hi);
        std::vector<Complex> y(size);
        for (std::size_t j=0;j<size;++j) y[j]=(data[j]-offset)/double(size);
        transform(y,false);
        y[0]=y[0].real()+offset;
        y.resize(high+1);
        return y;
    }
    Series reconstruct(std::span<const Complex> bins) const {
        if (bins.empty() || bins.size()-1>(size-1)/2 || bins.front().imag()!=0)
            throw std::invalid_argument("expected real DC and frequencies below Nyquist");
        std::vector<Complex> y(size);
        for (std::size_t h=1;h<bins.size();++h) {
            y[h]=bins[h];
            y[size-h]=std::conj(bins[h]);
        }
        transform(y,true);
        Series result(size);
        for (std::size_t j=0;j<size;++j) result[j]=bins[0].real()+y[j].real();
        return result;
    }
};

// Sparse analyses keep the original direct projection. A wide band
// benefits from the FFT and avoids large trigonometric arguments.
inline constexpr std::size_t fft_band=256;
} // namespace eon::wave::detail
