"""Independent spatial shooting in pressure and velocity with direct Fourier convolution."""
import argparse
import math
from pathlib import Path
import subprocess
import sys
import tempfile

try:
    import numpy as np
    from scipy.integrate import solve_ivp
except ImportError:
    if __name__ == "__main__" and "--check" in sys.argv:
        print("Independent shooting requires NumPy and SciPy")
        sys.exit(77)
    raise

from validate_graph9 import dump, rows

rho, c, area, length, period = 1040., 4.7, 8.7e-5, .413, .81
z0, modulus, flux = rho*c/area, rho*c*c, area*c
pout = 7120.
tones = {0: .018, 1: .014+.003j, 5: -.004+.006j, 8: .004-.002j}
top = max(tones)
k = 3*top
modes = np.arange(-k, k+1)
s = 2j*np.pi*modes/period
w = s*length/c
rp, rd = .71*z0, 4.2*z0
cap = .29/rd


def product(a, b):
    # Complete two-sided coefficients, index 0 is -3*top. No FFT grid.
    return np.convolve(a, b, "same")


def fields(state, gain):
    """p=(P-P*)/rho/c^2, u=U/c. Expand A=(1+gain(p)/2)^2 and Q=A u."""
    p, u = state[:, 0], state[:, 1]
    d = p*gain
    a, q, total = d.copy(), u.copy(), p.copy()
    for n in range(1, len(p)):
        for j in range(n):
            a[n] += .25*product(d[j], d[n-1-j])
            total[n] += .5*product(u[j], u[n-1-j])
            q[n] += product(a[j], u[n-1-j])
    return p, q, total, a


def shoot(mu, terminal, tau):
    beta = 22*math.pi*mu*length/(rho*area*c)
    gain = 1/(1+s*tau)

    def rhs(_, y):
        # In x/L and tc/L: d_t + u d_x + (1+d/2) u_x = 0,
        # u_t + u u_x + p_x = -beta u/(1+d/2)^2, d=2*(sqrt(A/A*)-1).
        v = y.reshape(-1, 2, len(modes))
        p, u = v[:, 0], v[:, 1]
        d = p*gain
        dp, du = -(w+beta)*u, -w*d
        for n in range(1, len(v)):
            for j in range(n):
                i = n-1-j
                dp[n] += beta*product(d[j], u[i])-product(u[j], du[i])
                du[n] -= product(u[j], gain*dp[i])+.5*product(d[j], du[i])
            if n == 2:
                dp[n] -= .75*beta*product(product(d[0], d[0]), u[0])
        return np.stack((dp, du), axis=1).ravel()

    def integrate(ic):
        ivp = solve_ivp(rhs, (0., 1.), ic.ravel(), method="DOP853", t_eval=[0, .5, 1.],
                        rtol=3e-13, atol=1e-16)
        if not ivp.success:
            raise ArithmeticError(ivp.message)
        return ivp.y.T.reshape(3, *ic.shape)

    def residual(end):
        p, q, _, _ = fields(end, gain)
        r = p-terminal*q
        r[0, k] += mean
        return r

    start = np.zeros((3, 2, len(modes)), dtype=complex)
    for h, z in tones.items():
        start[0, 1, k+h] = z
        start[0, 1, k-h] = np.conj(z)
    mean = (terminal[k]+.5*beta)*tones[0]
    gamma = np.sqrt(w*(w+beta)*gain)
    slope = np.cosh(gamma)
    slope[modes != 0] += (terminal*w*gain*np.sinh(gamma))[modes != 0]/gamma[modes != 0]
    for n in range(3):
        ic = start[:n+1]
        if n:
            ic[n, 1] = -fields(ic, gain)[1][n]
        end = integrate(ic)[-1]
        # Transfer of a unit initial pressure increment with zero change in inlet velocity.
        start[n, 0] = -residual(end)[n]/slope
    result = integrate(start)
    if np.max(np.abs(residual(result[-1]))) > 1e-12:
        raise ArithmeticError("reference terminal residual")
    return result, mean.real+pout/modulus


def compare(exe, directory, mu, load, high, tau):
    directory.mkdir(parents=True)
    time = np.arange(2*high+1)/(2*high+1)
    q = np.full_like(time, tones[0])
    for h, z in tones.items():
        if h:
            q += 2*np.real(z*np.exp(2j*np.pi*time*h))
    dump(directory/"q.csv", [dict(t=float(t*period), q_m3_s=float(v*flux)) for t, v in zip(time, q)])
    dump(directory/"tree.csv", [dict(id="tube", **{"from": "0"}, to="1", length_m=length, area_m2=area,
                                     c_m_s=c, c_source="test", r_from="", r_to="")])
    if load == "pure":
        terminal = np.ones_like(w)*1.3
        row = dict(id="tube", r_pa_s_m3=1.3*z0)
    else:
        terminal = (rp+rd/(1+s*rd*cap))/z0
        row = dict(id="tube", rp_pa_s_m3=rp, rd_pa_s_m3=rd, c_m3_pa=cap)
    dump(directory/"rcr.csv", [row])
    out = directory/"out"
    subprocess.run([exe, directory/"tree.csv", directory/"rcr.csv", directory/"q.csv", out,
                    "--resistance", load, "--third-order", "--area", "--ends", "--bins", str(high),
                    "--rho", str(rho), "--pout", str(pout), "--mu", str(mu), "--profile", "9",
                    "--wall-time", str(tau)],
                   check=True, stdout=subprocess.DEVNULL)
    ref, mean = shoot(mu, terminal, tau)
    data = [r for r in rows(out/"third_order_harmonics.csv") if r["id"] == "tube"]
    if len(data) != high+1:
        raise ValueError("bad spectrum")
    errors = {}
    for location, state in zip(("start", "mid", "end"), ref):
        p, q, total, a = fields(state, 1/(1+s*tau))
        for key, values, scale, offset in (("p", p, modulus, mean), ("q", q, flux, 0.),
                                          ("total", total, modulus, mean), ("area", a, area, 1.)):
            if key == "total" and location == "mid":
                continue
            name = key+"_"+location
            expected = values[:, k:k+high+1].sum(axis=0)
            expected[0] += offset
            if key == "area" and location != "mid":
                ends = rows(out/"third_order_ends.csv")
                actual = np.fft.rfft([float(r[name+"_m2"]) for r in ends])/len(ends)
            else:
                actual = np.array([complex(float(r[name+"_re"]), float(r[name+"_im"])) for r in data])
            errors[name] = float(np.max(abs(actual/scale-expected)))
    if not max(errors.values()) < 1e-9:
        raise ValueError(errors)
    return dict(load=load, mu=mu, harmonics=high, wall_time_s=tau, **errors)


def main():
    ap = argparse.ArgumentParser(description=__doc__)
    ap.add_argument("exe", type=Path)
    ap.add_argument("dest", nargs="?", type=Path)
    ap.add_argument("--check", action="store_true", help="skip if NumPy or SciPy is unavailable")
    args = ap.parse_args()
    with tempfile.TemporaryDirectory() as tmp:
        dest = args.dest or Path(tmp)
        cases = [compare(args.exe.resolve(), dest/f"{mu}-{load}-{high}-{tau}", mu, load, high, tau)
                 for tau in (0., .0025, .018) for mu in (0., .004) for load in ("pure", "explicit")
                 for high in (top, 3*top)]
        dump(dest/"cubic-shooting.csv", cases)
        print("maximum dimensionless error", max(max(list(r.values())[4:]) for r in cases))


if __name__ == "__main__":
    main()
