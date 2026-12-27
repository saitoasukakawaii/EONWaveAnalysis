"""Wu & Zhu (JFM, 10.1017/jfm.2023.996), Table 1 and Fig. 6.

Generate inviscid input impedance and flow transfer at 20 positive
harmonics for each wall. Verify independent integration before writing.
Only regeneration of the reference data requires SciPy.
"""
import csv
import math
from pathlib import Path
import sys

import numpy as np
from scipy.integrate import solve_ivp
from scipy.special import jv, jvp, yv, yvp

rho, length, rin, rout = 1060., .126, .004, .002
rp, rd, compliance = 6.8548e8, 1.433e9, 1.7529e-10
period, eh_in = 1.1, 237.6
slope = (rout-rin)/length
c_in = math.sqrt(2*eh_in/(3*rho*rin))


def reference(alpha, h):
    omega = 2*math.pi*h/period
    s = 1j*omega
    load = rp+rd/(1+s*rd*compliance)
    nu = 1/(3-alpha)

    def basis(r):
        # Each column is (P,Q) for a solution of (r^2 P')' + (omega r/c)^2 P = 0.
        c = c_in*(r/rin)**((alpha-1)/2)
        arg = 2*nu*omega*r/(abs(slope)*c)
        bessel = np.array([jv(nu, arg), yv(nu, arg)])
        derivative = np.array([jvp(nu, arg), yvp(nu, arg)])
        p = bessel/math.sqrt(r)
        dp_dr = (arg*derivative/nu-bessel)/(2*r**1.5)
        q = -math.pi*r*r*slope*dp_dr/(s*rho)
        return np.array([p, q])

    # Set Q(L)=1 and march back analytically using the Bessel basis.
    p, q = basis(rin) @ np.linalg.solve(basis(rout), [load, 1.])
    # Separate check in the axial coordinate, with pressure scaled by R1.
    def rhs(x, state):
        radius = rin+slope*x
        area = math.pi*radius**2
        c2 = 2*eh_in*(radius/rin)**alpha/(3*rho*radius)
        return [-s*rho*state[1]/(area*rp), -s*area*rp*state[0]/(rho*c2)]

    solution = solve_ivp(rhs, (length, 0.), [load/rp, 1.+0j], method="DOP853",
                         rtol=1e-12, atol=1e-14)
    if not solution.success:
        raise ArithmeticError(solution.message)
    np.testing.assert_allclose([p/rp, q], solution.y[:, -1], rtol=1e-10, atol=1e-12)
    return p/q, 1/q


def generate(path):
    data = []
    for alpha in (0, 1, 2):
        for h in range(1, 21):
            zin, ratio = reference(alpha, h)
            data.append([alpha, h, zin.real, zin.imag, ratio.real, ratio.imag])
    with path.open("x", newline="") as stream:
        writer = csv.writer(stream, lineterminator="\n")
        writer.writerow(["alpha", "h", "zin_re", "zin_im", "q_ratio_re", "q_ratio_im"])
        writer.writerows(data)


if __name__ == "__main__":
    generate(Path(sys.argv[1]))
