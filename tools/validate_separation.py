"""Separate co-located B5 data after a joint Fourier fit on the experimental clock."""
import argparse
import math
from pathlib import Path
import subprocess
import sys
import tempfile

try:
    import numpy as np
except ImportError:
    if __name__ == "__main__" and "--check" in sys.argv:
        print("The B5 observation test needs NumPy")
        sys.exit(77)
    raise

import silicone37
from validate_boileau37 import bins, drive, examples, geometry, measured, mu, period, pout, read, rho, samples, write

inputs = examples/"boileau2015"
levels = (10, bins, 40)


def execute(*args):
    run = subprocess.run(args, capture_output=True, text=True)
    if run.returncode:
        raise RuntimeError(f"{args}\n{run.stderr}")


def keyed(path):
    rows = read(path)
    series = {r["id"]: r for r in rows}
    if len(series) != len(rows):
        raise ValueError("duplicate keys in "+str(path))
    return series


def harmonic(r, k):
    return complex(float(r[k+"_re"]), float(r[k+"_im"]))


def operating(periodic, wave, dest):
    """Get area and speed without fitting the observations. Verify the solver round trip."""
    folder, middle, _ = silicone37.mesh(dest, 27, geometry(), rho, split_all=True)
    drive(inputs, dest)
    ids = keyed(inputs/"sites.csv")
    centers = {v: k for k, v in middle.items() if v in ids}
    write(dest/"sites.csv", [dict(id=s) for s in centers.values()])
    out, check = dest/"periodic", dest/"replay"
    args = ["--rho", str(rho), "--profile", "9", "--bins", str(bins)]
    execute(periodic, folder/"graph.csv", folder/"r.csv", dest/"inflow.csv", out, "--mu", str(mu),
            "--resistance", "pure", "--pout", str(pout), "--walls", folder/"walls.csv",
            "--mean-wall", "0", "--sites", dest/"sites.csv", *args)
    eq, ref, walls = (keyed(p) for p in (out/"operating.csv", folder/"graph.csv", folder/"walls.csv"))
    sites = {"root": "1_1", **{"m"+s: s for s in centers.values()}}
    write(dest/"sitewalls.csv", [dict(id=k, wall_time_s=walls[s]["wall_time_s"]) for k,s in sites.items()])
    execute(wave, out/"tree.csv", out/"full.csv", check, "--separate-ac", str(mu),
            "--site-walls", dest/"sitewalls.csv", *args)
    original = read(out/"propagation.csv")
    replay = {(m["id"], int(m["h"])): m for m in read(check/"ac_modes.csv")}
    errors = []
    for m in original:
        key = ("m"+m["id"], round(float(m["hz"])*period))
        for k in ("pf", "pb"):
            errors.append(abs(harmonic(replay[key], k)-harmonic(m, k+"_mid")))
    if (len(errors) != 2*len(ids)*bins or len(replay) != (len(ids)+1)*bins or
            not max(errors) < 1.e-8):
        raise ValueError("missing or inconsistent propagation fields")
    print("B5 model, eight sites and two directions, maximum difference in Pa", max(errors))
    return {k: (eq[v], ref[v], float(walls[v]["wall_time_s"])) for k,v in centers.items()}


def projection(t, y, count):
    """Unweighted joint LS in Pa and m³/s, exp(+i wt) convention, no repeated endpoint."""
    h = np.arange(1, count+1)
    w = np.exp((2j*math.pi/period)*np.outer(t, h))
    d = np.column_stack([np.ones(len(t)), w.real, w.imag])
    fit, _, rank, singular = np.linalg.lstsq(d, y, rcond=None)
    if rank != d.shape[1] or not np.isfinite(fit).all():
        raise ValueError("invalid Fourier design")
    modes = .5*(fit[1:count+1]-1j*fit[count+1:])
    residual = np.linalg.norm(d@fit-y, axis=0)/np.linalg.norm(y-y.mean(axis=0), axis=0)
    # Uniform grid is a representation of the fit only. Error is measured at actual timestamps.
    grid = np.arange(samples)/samples
    data = fit[0]+2*(np.exp(2j*np.pi*np.outer(grid, h))@modes).real
    return modes, data, residual, singular[0]/singular[-1]


def reference_z(area, speed, tau, profile, viscosity, n, scipy):
    s = 2j*np.pi*np.arange(1, n+1)/period
    z0 = rho*speed/area
    if profile == "womersley":
        if not scipy:
            return None
        from scipy.special import jve
        z = 1j*math.sqrt(area/np.pi)*np.sqrt(s*rho/viscosity)
        return z0*np.sqrt((1+s*tau)/(1-2*jve(1, z)/(z*jve(0, z))))
    drag = 2*np.pi*(float(profile)+2)*viscosity/area**2
    return np.sqrt((s*rho/area+drag)*(1+s*tau)*rho*speed**2/(s*area))


def check_modes(folder, modes, data, z, width):
    """Verify normalization in both domains. Check common skew against a dense grid."""
    rows, sites = read(folder/"ac_modes.csv"), read(folder/"ac_sites.csv")
    site, n = sites[0], len(modes)
    if len(rows) != n or len(sites) != 1 or [int(r["h"]) for r in rows] != list(range(1, n+1)):
        raise ValueError("missing observation modes")
    values = {k: np.array([harmonic(r, k) for r in rows]) for k in ("pf", "pb", "qf", "qb", "zc")}
    p, q = modes.T
    if z is None:
        z = values["zc"]
    else:
        np.testing.assert_allclose(values["zc"], z, rtol=1.e-12)
    zq = z*q
    for sign, k in ((1, "f"), (-1, "b")):
        a = .5*(p+sign*zq)
        np.testing.assert_allclose(values["p"+k], a, rtol=1.e-10, atol=1.e-9)
        np.testing.assert_allclose(values["q"+k], sign*a/z, rtol=1.e-10, atol=1.e-15)
        np.testing.assert_allclose(float(site["p"+k+"_rms_pa"]), math.sqrt(2)*np.linalg.norm(a), rtol=1.e-11)
    work = (data[:,0]-data[:,0].mean())@(data[:,1]-data[:,1].mean())/len(data)
    split = sum(float(site[k+"_w"]) for k in ("forward", "backward", "interaction"))
    np.testing.assert_allclose([float(site["net_w"]), split], work, rtol=1.e-11, atol=1.e-14)
    if (not 0 <= float(site["clock_gap_fraction"]) < 1.1e-12 or
            abs(float(site["parseval_error_w"])) > 1.e-14 or
            float(site["p_residual_rms_pa"]) > 1.e-8 or float(site["q_residual_rms_m3_s"]) > 1.e-14):
        raise ValueError("clock or reconstruction did not converge")
    h = np.arange(1,n+1)
    w = np.exp((2j*np.pi/period)*np.outer(np.linspace(-width, width, 513), h))
    # Linear interpolation error for the independent grid bounds how far the
    # true extrema could be beyond the samples. This test also detects an
    # envelope assembled by combining independent per-mode extrema.
    interpolation = np.sum(abs(p*zq)*h*h)*(2*np.pi/period*2*width/512)**2/8
    for direction, sign in (("pf",1), ("pb",-1)):
        ms = .5*np.sum(abs(p+sign*w*zq)**2, axis=1)
        pad = 3.e-11*np.max(ms)
        distances = [min(ms)-float(site["min_"+direction+"_rms_pa"])**2,
                     float(site["max_"+direction+"_rms_pa"])**2-max(ms)]
        if not all(-pad <= x <= interpolation+pad for x in distances):
            raise ValueError("inconsistent clock bounds")
    return site, sum(float(r["reflection_abs"] or 0) > 1 for r in rows)

def observed(measurements, i, name):
    t, p, _ = measurements[i, name, "p"]
    tq, q, _ = measurements[i, name, "q"]
    if t != tq:
        raise ValueError("different pressure and flow times")
    return np.asarray(t), np.column_stack([np.asarray(p)*1000, np.asarray(q)*1.e-6])


def censor(t, y, z, count, missing=30):
    """Remove each possible contiguous block from one complete experimental beat."""
    steps = round(period*1000)
    if len(t) < steps or len(np.unique(np.rint(t[:steps]*1000).astype(int)%steps)) != steps:
        raise ValueError("not a complete millisecond record")
    y = y[:steps]
    grid = np.arange(steps)
    h = np.arange(1, count+1)
    w = np.exp((2j*np.pi/period)*np.outer(t[:steps], h))
    design = np.column_stack([np.ones(steps), w.real, w.imag])
    # The right anterior tibial data have several 1 µs deviations. Refit
    # each mask at the actual phases, even for this artificial gap test.
    raw, *_ = projection(t[:steps], y, count)
    full = np.linalg.norm(raw[:,0]-z*raw[:,1])/math.sqrt(2)
    masked, error = np.empty(steps), np.empty((steps,2))
    for index in grid:
        keep = (grid-index)%steps >= missing
        fit, _, rank, _ = np.linalg.lstsq(design[keep], y[keep], rcond=None)
        if rank != design.shape[1]:
            raise ValueError("rank-deficient gap fit")
        a = .5*(fit[1:count+1]-1j*fit[count+1:])
        masked[index] = np.linalg.norm(a[:,0]-z*a[:,1])/math.sqrt(2)
        error[index] = np.sqrt(np.mean((design[~keep]@fit-y[~keep])**2, axis=0))/y.std(axis=0)
    diff = 100*abs(masked/full-1)
    return dict(missing_ms=missing, placements=steps, full_pb_rms_pa=full,
                median_change_pct=np.median(diff), p95_change_pct=np.percentile(diff,95),
                max_change_pct=max(diff), p95_gap_p_pct=100*np.percentile(error[:,0],95),
                p95_gap_q_pct=100*np.percentile(error[:,1],95))


def regression(rows, key):
    expected = read(examples.parent/"validation"/("separation-"+key+".csv"))
    if len(rows) != len(expected) or rows[0].keys() != expected[0].keys():
        raise ValueError("missing "+key+" results")
    for record, ref in zip(rows,expected):
        for k,v in record.items():
            ok = str(v)==ref[k] if isinstance(v,(int,str)) else math.isclose(
                float(v),float(ref[k]),rel_tol=1.e-8,abs_tol=5.e-12)
            if not ok:
                raise ValueError(f"{key} {record['site']} {k} {v} vs {ref[k]}")


def validate(periodic, wave, dest, check, scipy):
    dest.mkdir(parents=True)
    parameters = operating(periodic, wave, dest)
    measurements = measured(inputs)
    scores, fits, gaps = [], [], []
    for row in read(inputs/"sites.csv"):
        i, name = row["id"], row["site"]
        eq, ref, wall = parameters[i]
        t, y = observed(measurements, i, name)
        if not np.isfinite(y).all() or samples <= 2*max(levels):
            raise ValueError("invalid input or uniform projection grid")
        for count in levels:
            modes, data, residual, condition = projection(t, y, count)
            folder = dest/f"{i}-{count}"
            folder.mkdir()
            key = dict(id=i, site=name, harmonics=count)
            fits.append(dict(**key, samples=len(t), phases_ms=len(np.unique(np.rint(1000*t).astype(int)%827)),
                             condition=condition, pressure_residual_pct=100*residual[0],
                             flow_residual_pct=100*residual[1]))
            write(folder/"fitted.csv", [dict(t=j*period/samples, probe_mid_p=p, probe_mid_q=q)
                                        for j,(p,q) in enumerate(data)])
            # Hold the operating area and wave speed fixed across friction
            # models. The last row isolates the choice of reference state.
            models = [("constant", "9", 0., 0., eq),
                      ("elastic9", "9", mu, 0., eq),
                      ("voigt9", "9", mu, wall, eq),
                      ("voigtW", "womersley", mu, wall, eq),
                      ("unloaded9", "9", mu, wall, ref)]
            for label, profile, viscosity, tau, geometry_row in models:
                area, speed = (float(geometry_row[k]) for k in ("area_m2","c_m_s"))
                tree = folder/(label+".csv")
                write(tree, [dict(id="probe", parent="", length_m=0, area_m2=area,
                                  c_m_s=speed, c_source=label, load_pa_s_m3="")])
                z = reference_z(area, speed, tau, profile, viscosity, count, scipy)
                if label=="voigt9" and len(t) >= 827:
                    gaps.append(dict(**key, **censor(t, y, z, count)))
                for ms in ((1,5) if count==bins else (5,)):
                    out = folder/(label+"-"+str(ms))
                    execute(wave, tree, folder/"fitted.csv", out, "--separate-ac", str(viscosity),
                            "--profile", profile, "--rho", str(rho), "--bins", str(count),
                            "--wall-time", str(tau), "--timing-bound", str(ms*.001))
                    site, high = check_modes(out, modes, data, z, ms*.001)
                    scores.append(dict(**key, model=label, bound_ms=ms, area_m2=area, c_m_s=speed,
                                       wall_time_s=tau, **{k: float(site[k]) for k in (
                                           "pf_rms_pa", "pb_rms_pa", "min_pf_rms_pa", "max_pf_rms_pa",
                                           "min_pb_rms_pa", "max_pb_rms_pa", "forward_w", "backward_w",
                                           "interaction_w", "net_w")}, ratios_above_one=high))
        print(name, "H20 condition", round(fits[-2]["condition"],3),
              "H20 Pb RMS (Pa)", {s["model"]:round(s["pb_rms_pa"],2) for s in scores
                                   if s["id"]==i and s["harmonics"]==bins and s["bound_ms"]==5})
    for name, rows in (("scores",scores), ("fits",fits), ("gaps",gaps)):
        write(dest/("separation-"+name+".csv"), rows)
        if check:
            regression(rows,name)


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("periodic", type=Path)
    parser.add_argument("wave", type=Path)
    parser.add_argument("output", type=Path, nargs="?")
    parser.add_argument("--check", action="store_true")
    parser.add_argument("--scipy", action="store_true", help="independent complex Bessel function check")
    args = parser.parse_args()
    if args.output:
        validate(args.periodic.resolve(),args.wave.resolve(),args.output,args.check,args.scipy)
    else:
        with tempfile.TemporaryDirectory() as folder:
            validate(args.periodic.resolve(),args.wave.resolve(),Path(folder)/"observed",args.check,args.scipy)


if __name__ == "__main__":
    main()
