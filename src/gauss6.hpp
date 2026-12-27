#pragma once
#include <array>

namespace eon::wave::detail::gauss6 {
// Six-point Gauss-Legendre quadrature on [0,1]. Integrate each cardinal
// polynomial to each node. Reversing both indices gives the integral
// from the node to 1. The exponential factor is applied panel by panel.
inline constexpr std::array x{.033765242898423975,.16939530676686775,.38069040695840155,
                       .61930959304159845,.83060469323313225,.966234757101576025};
inline constexpr std::array weight{.08566224618958517,.1803807865240693,.2339569672863453,
                            .2339569672863453,.1803807865240693,.08566224618958517};
inline constexpr auto partial=[] {
    std::array<std::array<double,6>,6> m{};
    for (int j=0;j<6;++j) for (int k=0;k<6;++k) for (int l=0;l<6;++l) {
        double a=x[j]*weight[l];
        for (int i=0;i<6;++i) if (i!=k) a*=(x[j]*x[l]-x[i])/(x[k]-x[i]);
        m[j][k]+=a;
    }
    return m;
}();

} // namespace eon::wave::detail::gauss6
