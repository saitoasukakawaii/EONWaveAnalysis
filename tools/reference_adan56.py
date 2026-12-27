"""Independent continuous-taper model for the fixed-wall ADAN56 series (NumPy, SciPy)."""
import argparse
from pathlib import Path

import numpy as np
from scipy.integrate import solve_ivp
from scipy.special import roots_legendre

from adan56 import drive, fields, geometry, read, samples, sites, write

# Solve for pressure and a globally scaled flow (in Pa). Do not use the C++
# impedance recursion, sliced geometry or its sampled waveform as input.
scale = 1.e9


def source(s):
    x, w = roots_legendre(160)
    knots = drive()
    q = np.zeros_like(s)
    for (a, qa), (b, qb) in zip(knots, knots[1:]):
        t = a+(x+1)*(b-a)/2
        q += (b-a)/2*(np.exp(-s[:, None]*t)@(w*(qa+(qb-qa)*(x+1)/2)))
    return q*scale


def transfer(s, tube, tol):
    length, r0, r1 = (float(tube[k]) for k in ("length_m", "radius_in_m", "radius_out_m"))
    rho, viscosity, E = 1040., .004, 225000.

    def rhs(x, flat):
        radius = r0+(r1-r0)*x/length
        area = np.pi*radius**2
        wall = radius*(.2802*np.exp(-5.053*100*radius)+.1324*np.exp(-.1114*100*radius))
        z = (rho*s+8*viscosity/radius**2)/area
        y = s*3*area*radius/(2*E*wall)
        m = flat.reshape(-1, 2, 2)
        result = np.empty_like(m)
        result[:, 0, :] = -(z/scale)[:, None]*m[:, 1, :]
        result[:, 1, :] = -(y*scale)[:, None]*m[:, 0, :]
        return result.ravel()

    ic = np.tile(np.eye(2, dtype=complex), (len(s), 1, 1))
    sol = solve_ivp(rhs, (length, 0.), ic.ravel(), t_eval=(length/2, 0.), rtol=tol, atol=tol*.001,
                    method="DOP853")
    if not sol.success:
        raise RuntimeError(sol.message)
    return sol.y.T.reshape(2, -1, 2, 2)


def continuous(h, tol):
    s = 2j*np.pi*np.arange(h+1)
    mesh, loads = geometry()
    nodes = {k: i for i, k in enumerate(["0"]+[v["end"] for v in mesh])}
    starts = np.array([nodes[v["start"]] for v in mesh])
    ends = np.array([nodes[v["end"]] for v in mesh])
    flows = np.arange(len(mesh))+len(nodes)
    # Node rows impose flux conservation, with an inlet and RCR drains.
    # Edge rows impose the pressure part of the two-port relation.
    size = len(mesh)+len(nodes)
    matrix = np.zeros((len(s), size, size), complex)
    right = np.zeros((len(s), size, 1), complex)
    right[:, 0, 0] = source(s)
    mid, start = np.stack([transfer(s, v, tol) for v in mesh], axis=2)
    defect = np.max(np.abs(np.linalg.det(start)-1.))
    matrix[:, ends, flows] = -1.
    matrix[:, starts, ends] = start[:, :, 1, 0]
    matrix[:, starts, flows] = start[:, :, 1, 1]
    matrix[:, flows, starts] = 1.
    matrix[:, flows, ends] = -start[:, :, 0, 0]
    matrix[:, flows, flows] = -start[:, :, 0, 1]
    for load in loads:
        j = nodes[load["node"]]
        rp, rd, c = (float(load[k]) for k in ("rp_pa_s_m3", "rd_pa_s_m3", "c_m3_pa"))
        matrix[:, j, j] = scale/(rp+1/(1/rd+s*c))
    solution = np.linalg.solve(matrix, right)
    residual = np.max(np.abs(matrix@solution-right))/np.max(np.abs(right))
    if residual > 1.e-11 or defect > 1000*tol:
        raise ValueError(f"inaccurate network solution, {residual=}, {defect=}")
    distal = np.stack([solution[:, ends], solution[:, flows]], axis=2)
    middle = (mid@distal)[:, :, :, 0]
    middle[:, :, 1] /= scale
    traces = {(v["id"], f): np.fft.irfft(middle[:, i, j], n=samples)*samples*unit
              for i, v in enumerate(mesh) if v["id"] in sites for j, (f, _, unit) in enumerate(fields)}
    return traces, defect, residual


def score(model, candidate, ref):
    result = dict(model=model)
    for f in ("p", "q"):
        for ac in (False, True):
            errors = []
            for k in sites:
                a, b = candidate[k, f], ref[k, f]
                if ac:
                    a, b = a-a.mean(), b-b.mean()
                errors.append(np.linalg.norm(a-b)/np.linalg.norm(b))
            j = np.argmax(errors)
            key = f+("_ac" if ac else "")
            result[key+"_worst"] = errors[j]
            result[key+"_id"] = sites[j]
    return result


def run(directory):
    ref, det, residual = continuous(64, 2.e-12)
    coarse, _, _ = continuous(64, 2.e-10)
    results = [score("tolerance", coarse, ref)]
    for label in ("fixed1", "fixed3", "fixed9", "fixed27", "fixed81"):
        rows = read(directory/(label+".csv"))
        if len(rows) != samples or any(abs(float(r["t"])-j/samples) > 1.e-12 for j, r in enumerate(rows)):
            raise ValueError("expected a 1 ms half-open cycle")
        data = {(k, f): np.array([float(r[f"{k}_{unit}"]) for r in rows])
                for k in sites for f, unit, _ in fields}
        results.append(score(label, data, ref))
    for key in ("p_worst", "p_ac_worst", "q_worst", "q_ac_worst"):
        if (results[0][key] > 1.e-8 or results[-1][key] > 2.e-4 or
                any(x[key]/y[key] < 7 for x, y in zip(results[2:], results[3:]))):
            raise ValueError("spatial convergence failed")
    write(directory/"continuous.csv", results)
    print("max determinant error", det, "relative network residual", residual, results[-1])


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("directory", type=Path, help="directory produced by validate_adan56.py --out")
    run(parser.parse_args().directory)
