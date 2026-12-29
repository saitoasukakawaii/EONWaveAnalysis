"""Independent harmonic-balance check with dense Fourier and Chebyshev matrices."""
import argparse
from pathlib import Path
import subprocess
import sys
import tempfile

try:
    import numpy as np
    from numpy.polynomial import chebyshev
except ImportError:
    if __name__ == "__main__" and "--check" in sys.argv:
        sys.exit(77)
    raise

from validate_graph9 import dump, rows

RHO, PERIOD, POUT = 1040., .81, 7120.
A = np.array([8.7e-5, 3.5e-5, 6.e-5])
C = np.array([4.7, 5.1, 4.4])
L = np.array([.31, .12, .18])
D, Q = RHO*C*C, A*C
Z = D/Q
RP, RD = np.array([.71, .9, .55])*Z, np.array([3.1, 2.8, 3.5])*Z
CAP = np.array([.29, .22, .38])/RD
R = np.array([1.3, 2.1, 1.55])*Z


def integrate(degree):
    """Matrices integrating nodal data from 0 or to 1 in normalized distance."""
    x = -np.cos(np.pi*np.arange(degree+1)/degree)
    basis = chebyshev.chebvander(x, degree)
    # Each column contains the values of the primitive of a Chebyshev polynomial.
    coeff = chebyshev.chebint(np.eye(degree+1), lbnd=-1., scl=.5, axis=0)
    primitive = chebyshev.chebvander(x, degree+1)@coeff
    left = np.linalg.solve(basis.T, primitive.T).T
    return left, left[-1]-left


def symbol(values):
    """Complex multiplier in the orthonormal real basis 1, sqrt(2) cos, sqrt(2) sin."""
    matrix = np.zeros((2*len(values)-1,)*2)
    matrix[0, 0] = values[0].real
    for h, v in enumerate(values[1:], 1):
        j = 2*h-1
        matrix[j:j+2, j:j+2] = [[v.real, v.imag], [-v.imag, v.real]]
    return matrix


def drive(phase):
    return .034+.048*np.cos(phase+.29)+.023*np.sin(3*phase-.57)


def next_band(y, load, tau, beta, phase, basis, left, right, high):
    """Independent integral equations for a single update of the absent modes."""
    count, _, nx, _ = y.shape
    result = {}
    d, q = (y[:, j]@basis.T for j in (0, 1))
    area = (1+.5*d)**2
    velocity = q/area
    # The linear terms of the retained state have exactly zero projection.
    # Integrate the full velocity and pressure laws before splitting them.
    for h in range(high+1, 2*high+1):
        weight = np.exp(-1j*h*phase)/len(phase)
        rate = 2j*np.pi*h/PERIOD
        kinetic, storage = (.5*velocity**2)@weight, (area-1)@weight
        acc, force = velocity@weight, (velocity/area)@weight
        matrix = np.zeros((count, 2, nx)*2, dtype=complex)
        rhs = np.empty((count, 2, nx), dtype=complex)
        for i in range(count):
            # Unknowns are static pressure / D and flow / (A*c).
            chi = L[i]/C[i]
            matrix[i, 0, :, i, 1] = np.eye(nx)
            matrix[i, 0, :, i, 1, 0] -= 1
            matrix[i, 0, :, i, 0] = chi*rate/(1+tau[i]*rate)*left
            rhs[i, 0] = -chi*rate*(left@storage[i])
            matrix[i, 1, :, i, 0] = np.eye(nx)
            matrix[i, 1, :, i, 0, -1] -= 1
            matrix[i, 1, :, i, 1] = -(chi*rate+beta[i])*right
            rhs[i, 1] = kinetic[i, -1]-kinetic[i]+right@(chi*rate*acc[i]+beta[i]*force[i])
            if i == 0:
                matrix[i, 0, 0, i, 1, 0] = 1
                rhs[i, 0, 0] = 0
            else:
                matrix[i, 0, 0, i, 0, 0] = 1
                matrix[i, 0, 0, 0, 0, -1] = -D[0]/D[i]
                rhs[i, 0, 0] = D[0]/D[i]*kinetic[0, -1]-kinetic[i, 0]
            if i == 0 and count == 3:
                matrix[0, 1, -1, 0, 1, -1] = 1
                for j in (1, 2):
                    matrix[0, 1, -1, j, 1, 0] = -Q[j]/Q[0]
            else:
                z = RP[i]+RD[i]/(1+rate*RD[i]*CAP[i]) if load == "explicit" else R[i]
                matrix[i, 1, -1, i, 0, -1] = 1
                matrix[i, 1, -1, i, 1, -1] = -z/Z[i]
            rhs[i, 1, -1] = 0
        field = np.linalg.solve(matrix.reshape(rhs.size, rhs.size), rhs.ravel()).reshape(rhs.shape)
        for i, (p, f) in enumerate(field):
            for name, data in (("p", p), ("q", f), ("total", p+kinetic[i]),
                               ("area", p/(1+rate*tau[i])+storage[i])):
                for label, j in (("start", 0), ("mid", nx//2), ("end", -1)):
                    if name == "area" and label != "mid" or name == "total" and label == "mid":
                        continue
                    result.setdefault((i, name, label), []).append(data[j])
    return {key: np.array(value) for key, value in result.items()}


def reference(count, load, mu, tau, high, degree):
    # Unlike the solver, retain no characteristic or perturbation variables.
    # Unknowns are d=2(r/r*-1) and Q/(A*c) on a common Lobatto mesh.
    left, right = integrate(degree)
    m, nx = 2*high+1, degree+1
    nt = (8 if degree == 12 else 12)*high+17  # odd, independent of the C++ FFT grids
    phase = (np.arange(nt)+.37)*2*np.pi/nt
    h = np.arange(high+1)
    angles = np.outer(phase, h[1:])
    basis = np.ones((nt, m))
    basis[:, 1::2], basis[:, 2::2] = np.sqrt(2)*np.cos(angles), np.sqrt(2)*np.sin(angles)
    project = basis.T/nt
    rate = 2j*np.pi*h/PERIOD
    diff = symbol(rate)
    eye = np.eye(m)
    flow = project@drive(phase)
    beta = 22*np.pi*mu*L/(RHO*A*C)
    line = beta*Z
    terminal = RP+RD if load == "explicit" else R
    steady = np.full(count, flow[0]*Q[0])
    if count == 3:
        y = 1/(line[1:]+terminal[1:])
        steady[1:] *= y/y.sum()
    base = steady*(terminal[:count]+.5*line[:count])
    if count == 3:
        base[0] = steady[1]*(line[1]+terminal[1])+.5*line[0]*steady[0]

    def mult(v):
        # Matrix for projection after multiplication by a sampled function.
        return (project*v[:, None, :])@basis

    def assemble(y):
        res = np.zeros_like(y)
        jac = np.zeros(y.shape+y.shape)
        totals, slopes, fields = [], [], []
        for i, (d, q) in enumerate(y):
            chi = L[i]/C[i]
            wall = eye+tau[i]*diff
            radius = 1+.5*(d@basis.T)
            a = radius**2
            v = (q@basis.T)/a
            if np.min(radius) <= 0. or np.max(abs(v)/np.sqrt(radius)) >= 1.:
                raise ArithmeticError("inadmissible collocation state")
            p = d@wall.T
            kinetic = .5*v*v
            total = p+kinetic@project.T
            acc = chi*(v@project.T)@diff.T+beta[i]*(v/a)@project.T
            volume = (a-1)@project.T
            # Integral continuity from inlet and total pressure from outlet.
            res[i, 0] = q-q[0]+chi*left@volume@diff.T
            res[i, 1] = total-total[-1]-right@acc
            totals.append(total)
            dt = d@diff.T@basis.T
            weights = left[-1]
            drag = beta[i]*(weights@np.mean(v*v, axis=1))
            loss = chi*tau[i]*(weights@np.mean(radius*dt*dt, axis=1))
            high_rate = radius*dt-volume@diff.T@basis.T
            transfer = -chi*(weights@np.mean(kinetic*high_rate, axis=1))
            fields.append((p, q, total, volume, np.array([drag, loss, transfer])))
            local = jac[i, :, :, :, i]
            idx = np.arange(nx)
            local[0, :, :, 0] = left[:, None, :, None]*(chi*diff@mult(radius)).transpose(1, 0, 2)
            local[0, idx, :, 1, idx, :] = eye
            local[0, :, :, 1, 0, :] -= eye
            # Differentiate u=q/r^2 and the drag q/r^4 before projecting.
            dh = [wall+mult(-v*v/radius), mult(v/a)]
            slopes.append(dh)
            for j, (du, df) in enumerate(((-v/radius, -2*v/(a*radius)), (1/a, 1/(a*a)))):
                g = chi*diff@mult(du)+beta[i]*mult(df)
                local[1, :, :, j] = -right[:, None, :, None]*g.transpose(1, 0, 2)
                local[1, idx, :, j, idx, :] += dh[j]
                local[1, :, :, j, -1, :] -= dh[j][-1]

            jac[i, 0, 0] = 0.
            if i == 0:
                res[i, 0, 0] = q[0]-flow
                jac[i, 0, 0, :, i, 1, 0] = eye
            else:
                res[i, 0, 0] = total[0]-D[0]/D[i]*totals[0][-1]
                res[i, 0, 0, 0] += (base[i]-base[0])/D[i]
                for j in (0, 1):
                    jac[i, 0, 0, :, i, j, 0] = dh[j][0]
                    jac[i, 0, 0, :, 0, j, -1] = -D[0]/D[i]*slopes[0][j][-1]
            jac[i, 1, -1] = 0.
            if i == 0 and count == 3:
                res[0, 1, -1] = q[-1]
                jac[0, 1, -1, :, 0, 1, -1] = eye
                for j in (1, 2):
                    res[0, 1, -1] -= Q[j]/Q[0]*y[j, 1, 0]
                    jac[0, 1, -1, :, j, 1, 0] = -Q[j]/Q[0]*eye
            else:
                z = ((RP[i]+RD[i]/(1+rate*RD[i]*CAP[i])) if load == "explicit" else
                     np.full_like(rate, R[i]))
                impedance = symbol(z/Z[i])
                res[i, 1, -1] = p[-1]-impedance@q[-1]
                res[i, 1, -1, 0] += base[i]/D[i]
                jac[i, 1, -1, :, i, 0, -1] = wall
                jac[i, 1, -1, :, i, 1, -1] = -impedance
        return res, jac.reshape(y.size, y.size), fields

    state = np.zeros((count, 2, nx, m))
    for _ in range(10):
        res, jac, fields = assemble(state)
        defect = np.max(abs(res))
        if defect < 2.e-14:
            break
        state -= np.linalg.solve(jac, res.ravel()).reshape(state.shape)
    else:
        raise ArithmeticError("Newton did not converge")
    values, powers = {}, []
    for i, (p, q, total, a, losses) in enumerate(fields):
        powers.append(losses)
        for field, v, offset in (("p", p, (base[i]+POUT)/D[i]), ("q", q, 0.),
                                 ("total", total, (base[i]+POUT)/D[i]), ("area", a, 1.)):
            for pos, j in (("start", 0), ("mid", degree//2), ("end", -1)):
                if field == "total" and pos == "mid":
                    continue
                values[i, field, pos] = np.r_[v[j, 0]+offset, (v[j, 1::2]-1j*v[j, 2::2])/np.sqrt(2)]
    tail = next_band(state, load, tau, beta, phase, basis, left, right, high)
    return values, np.array(powers), defect, tail


def port_errors(out, names, load, high, fields):
    """Use the Newton waveforms to check cycle means, with time-domain products."""
    ports = rows(out/"balance_ports.csv")
    leaves = range(1 if len(names) > 1 else 0, len(names))
    expected = [("root", 0, "start")]+[(names[i], i, "end") for i in leaves]
    if [p["id"] for p in ports] != [name for name, _, _ in expected]:
        raise ValueError("external port order")
    theta = (np.arange(2*high+1)+.23)*(2*np.pi/(2*high+1))
    synthesis = np.exp(1j*np.outer(theta, np.arange(high+1)))
    synthesis[:, 1:] *= 2.
    errors = dict(port_work=0., load_work=0., stored_energy=0.)
    for port, (_, i, pos) in zip(ports, expected):
        p, q, total = ((synthesis@fields[i, key, pos]).real for key in ("p", "q", "total"))
        p, q, total = p*D[i]-POUT, q*Q[i], total*D[i]-POUT
        scale = D[i]*Q[i]
        checks = dict(static_w=np.mean(p*q), static_ac_w=np.mean((p-p.mean())*(q-q.mean())),
                      kinetic_w=np.mean((total-p)*q), total_w=np.mean(total*q))
        for key, value in checks.items():
            errors["port_work"] = max(errors["port_work"], abs(value-float(port[key]))/scale)
        if pos == "start":
            continue
        series = RP[i] if load == "explicit" else R[i]
        pc2 = np.mean((p-series*q)**2) if load == "explicit" else 0.
        for key, value in (("series_w", series*np.mean(q**2)), ("distal_w", pc2/RD[i])):
            errors["load_work"] = max(errors["load_work"], abs(value-float(port[key]))/scale)
        stored = abs(.5*CAP[i]*pc2-float(port["stored_j"]))/(scale*PERIOD)
        errors["stored_energy"] = max(errors["stored_energy"], stored)
    return errors


def compare(exe, directory, count, load, mu, tau, high):
    directory.mkdir(parents=True)
    names = ["trunk", "left", "right"][:count]
    dump(directory/"graph.csv", [
        dict(id=k, **{"from": int(i != 0)}, to=i+1, length_m=L[i], area_m2=A[i], c_m_s=C[i],
             c_source="test", r_from="", r_to="") for i, k in enumerate(names)])
    dump(directory/"walls.csv", [dict(id=s, wall_time_s=t) for s, t in zip(names, tau)])
    terminals = []
    for i in ([0] if count == 1 else [1, 2]):
        if load == "pure":
            terminals.append(dict(id=names[i], r_pa_s_m3=R[i]))
        else:
            terminals.append(dict(id=names[i], rp_pa_s_m3=RP[i], rd_pa_s_m3=RD[i], c_m3_pa=CAP[i]))
    dump(directory/"loads.csv", terminals)
    t = np.arange(41)/41
    dump(directory/"inlet.csv", [dict(t=x*PERIOD, q_m3_s=q*Q[0]) for x, q in zip(t, drive(2*np.pi*t))])
    out = directory/"out"
    subprocess.run([exe, directory/"graph.csv", directory/"loads.csv", directory/"inlet.csv", out,
                    "--resistance", load, "--rho", str(RHO), "--mu", str(mu), "--pout", str(POUT),
                    "--walls", directory/"walls.csv", "--bins", str(high), "--area", "--ends",
                    "--harmonic-balance", "--balance-tol", "1e-12", "--balance-tail"],
                   check=True, stdout=subprocess.DEVNULL)
    coarse, low, _, rough = reference(count, load, mu, tau, high, 12)
    expected, power, defect, tail = reference(count, load, mu, tau, high, 18)
    grid_change = max(np.max(abs(low-power)), max(np.max(abs(coarse[k]-v)) for k, v in expected.items()))
    modes = rows(out/"balance_harmonics.csv")
    ports = rows(out/"balance_ends.csv")
    errors = {}
    trial = rows(out/"balance_tail_harmonics.csv")
    errors["tail_grid_change"] = max(np.max(abs(rough[k]-v)) for k, v in tail.items())
    for (i, field, pos), target in tail.items():
        name = field+"_"+pos
        scale = {"p": D, "q": Q, "total": D, "area": A}[field][i]
        actual = np.array([complex(float(r[name+"_re"]), float(r[name+"_im"]))
                           for r in trial if r["id"] == names[i]])
        error = np.max(abs(actual/scale-target))
        errors["tail_error"] = max(error, errors.get("tail_error", 0.))
    for (i, field, pos), target in expected.items():
        name = field+"_"+pos
        scale = {"p": D, "q": Q, "total": D, "area": A}[field][i]
        if field == "area" and pos != "mid":
            data = [float(r[name+"_m2"]) for r in ports if r["id"] == names[i]]
            actual = (np.fft.rfft(data)/len(data))[:high+1]
        else:
            actual = np.array([complex(float(r[name+"_re"]), float(r[name+"_im"]))
                               for r in modes if r["id"] == names[i]])
        error = np.max(abs(actual/scale-target))
        if not error < 2.e-10:
            raise ValueError((names[i], name, error))
        errors[name] = max(error, errors.get(name, 0.))
    table = rows(out/"balance_budget.csv")
    if [r["id"] for r in table] != names:
        raise ValueError("budget order")
    scale = (D*Q)[:count]
    for j, field in enumerate(("drag", "wall", "projection")):
        actual = np.array([float(r[field+"_w"]) for r in table])
        errors[field] = np.max(abs(actual/scale-power[:, j]))
    errors["closure"] = np.max(abs(np.array([float(r["residual_w"]) for r in table])/scale))
    errors.update(port_errors(out, names, load, high, expected))
    if not (grid_change < 1.e-10 and max(errors.values()) < 2.e-10
            and np.isfinite(list(errors.values())).all()):
        raise ValueError((grid_change, errors))
    return dict(vessels=count, load=load, mu=mu, voigt=int(any(tau)), harmonics=high,
                newton_defect=defect, grid_change=grid_change, **errors)


def main():
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("solver", type=Path)
    p.add_argument("output", nargs="?", type=Path)
    p.add_argument("--check", action="store_true", help="cross-check without persistent CSVs")
    args = p.parse_args()
    if bool(args.output) == args.check:
        p.error("provide a new output directory or --check")
    with tempfile.TemporaryDirectory() as tmp:
        folder = args.output or Path(tmp)
        results = []
        for count in (1, 3):
            for load in ("pure", "explicit"):
                for mu in (0., .004):
                    for tau in ([0.]*3, [.005, 0., .012]):
                        for high in (3, 6):
                            r = compare(args.solver.resolve(), folder/str(len(results)), count, load, mu,
                                        tau, high)
                            results.append(r)
        metadata = {"vessels", "load", "mu", "voigt", "harmonics", "newton_defect",
                    "grid_change", "tail_grid_change"}
        print(len(results), "cases, largest scaled field or power error",
              max(v for r in results for k, v in r.items() if k not in metadata),
              "largest tail reference refinement", max(r["tail_grid_change"] for r in results))
        if args.output:
            dump(folder/"balance-collocation.csv", results)


if __name__ == "__main__":
    main()
