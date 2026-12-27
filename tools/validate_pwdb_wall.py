"""Validate flow units, local speeds and the pressure-area wall law on PWDB v0.2.0."""
import argparse
import csv
import io
from pathlib import Path
import subprocess

import numpy as np

from audit_pwdb import files, output
from pwdb_cohort import SITES, read_table, reference
from pwdb_pua import ELASTIC_LIMIT_M, FS, SENSORS, SUBJECTS, load_dataset, local, signals, verify, write_pua

PRIMARY = 20
BANDS = (3, PRIMARY, 100)
BOUND = .001
SPEEDS = ("pu", "sos", "lndu", "qa", "pu_lndu_mean", "d2p", "d2p_cycle", "wall", "operating")
FLOW = {"Qmin": "qmin_m3_s", "Qmax": "qmax_m3_s", "Qmean": "qmean_m3_s", "Qtotal": "volume_m3"}


def analyze(exe, data, site, bins):
    run = subprocess.run([exe, "--pua", "--bins", str(bins), "--timing-bound", str(BOUND)],
                         input=data, stdout=subprocess.PIPE, check=True)
    reader = csv.DictReader(io.StringIO(run.stdout.decode("ascii")))
    rows = list(reader)
    if (len(rows) != SUBJECTS or any(r["site"] != site or int(r["subject"]) != i
            or int(r["harmonics"]) != bins or float(r["timing_bound_s"]) != BOUND
            or r["wall_status"] not in ("resolved", "negative_loss")
            for i, r in enumerate(rows, 1))):
        raise ValueError("unexpected batch output for "+site)
    return rows


def column(rows, key):
    return np.array([float(r[key]) if r[key] else np.nan for r in rows])


def verify_units(d, refs, site, rows):
    """Check all four independent published Q columns at their output precision."""
    result = dict(site=site, cycles=len(rows))
    for k, name in FLOW.items():
        ref = np.array([reference(refs[i], site, k) for i in range(1, SUBJECTS+1)])
        q = column(rows, name)
        error = abs(q-ref)
        unit = 10.**(np.floor(np.log10(np.maximum(abs(q), 1.e-30)))-4)
        if not np.all(error <= .500001*unit):
            raise ValueError("flow units or ordering disagree with "+site+" "+k)
        result["max_abs_"+k+"_SI"] = np.max(error)
    result["flow_checks"] = len(rows)*len(FLOW)
    result["max_abs_sv_ml"] = ""
    if site == "AorticRoot":
        sv = np.array([h.SV for h in d.haemods])
        err = abs(sv-1.e6*column(rows, "volume_m3"))
        if not np.all(err < 1.e-9):
            raise ValueError("stroke volume mismatch")
        result["max_abs_sv_ml"] = np.max(err)
    return result


def independent(p, a, bins):
    """Real time-domain least squares on NumPy-reconstructed, band-limited cycles."""
    n = len(p)
    w = 2*np.pi*FS*np.arange(n//2+1)/n
    mat = np.fft.rfft(np.stack((133.33*p, np.sqrt(a), a)))
    mat[:, 0] = 0
    mat[:, bins+1:] = 0
    y, x, _ = np.fft.irfft(mat, n=n)
    dx, da = np.fft.irfft(mat[1:]*(1j*w), n=n)
    m = np.column_stack((x, dx))
    (k, rate), _, rank, _ = np.linalg.lstsq(m, y, rcond=None)
    if rank != 2:
        raise ValueError("rank deficient wall regression")
    residual = np.linalg.norm(y-m@[k, rate])/np.linalg.norm(y)
    return k, rate/k, residual, y@da/FS, np.linalg.norm(dx)/np.linalg.norm(y)


def verify_fit(p, a, rows):
    val = np.array([independent(x, y, PRIMARY) for x, y in zip(p, a)])
    err = {}
    for j, (key, tol) in enumerate((("stiffness_pa_m", 1.e-10), ("wall_time_s", 1.e-12),
                                    ("relative_residual", 1.e-11), ("loop_work_n", 1.e-11))):
        delta = abs(val[:, j]-column(rows, key))
        if not j:
            delta /= abs(val[:, j])
        if not np.all(delta < tol):
            raise ValueError(f"NumPy time-domain check failed for {key}: {np.max(delta)}")
        err[key] = np.max(delta)
    return err, val[:, 4]


def materials(site, params, rows, derivative):
    """Change only the rate coefficient. DC and the elastic slope stay fitted.

    Periodic least squares makes the residual orthogonal to dx/dt. Thus the
    residual with D fixed is the hypotenuse of two independent components.
    """
    fitted = column(rows, "rate_pa_s_m")
    residual = column(rows, "relative_residual")
    def fixed(gamma):
        d = 2*gamma/params["area"]
        return np.hypot(residual, (d-fitted)*derivative)
    pure = fixed(0.)
    law = fixed(params["law_gamma"])
    script = fixed(params["gamma"])
    length = params["length"]
    short = length <= ELASTIC_LIMIT_M
    if not np.array_equal(script, np.where(short, pure, law)):
        raise ValueError("short-domain switch inconsistent with fixed-rate fit")
    return dict(site=site, domain=SENSORS[site][0], position=SENSORS[site][1], n=len(rows),
                min_length_mm=1000*np.min(length), max_length_mm=1000*np.max(length),
                limit_mm=1000*ELASTIC_LIMIT_M, elastic_by_script=int(short.sum()),
                prefer_pure=int(np.sum(pure < law)), prefer_law=int(np.sum(law < pure)),
                median_free_pct=100*np.median(residual), median_pure_pct=100*np.median(pure),
                median_law_pct=100*np.median(law), median_script_pct=100*np.median(script),
                p95_script_pct=100*np.percentile(script, 95))


def pressure_origin(site, params, rows, p, a, dbp):
    """Compare conditional reference pressure to the model input, not the signal minimum."""
    fit = column(rows, "pressure_at_reference_pa")
    low = column(rows, "min_reference_pressure_pa")
    high = column(rows, "max_reference_pressure_pa")
    if not np.all(np.isfinite(fit) & (low <= fit) & (high >= fit)):
        raise ValueError("invalid reference pressure bounds")
    a0 = params["area"]
    amin = np.array([np.min(x) for x in a])
    amax = np.array([np.max(x) for x in a])
    position = np.where(a0 < amin, "below", np.where(a0 > amax, "above", "inside"))
    inside = position == "inside"
    if (not np.array_equal(position, [r["reference_position"] for r in rows]) or
            not np.array_equal(amin, column(rows, "min_area_m2")) or
            not np.array_equal(amax, column(rows, "max_area_m2"))):
        raise ValueError("reference extrapolation flag mismatch")
    mid = np.array([np.mean(np.sqrt(x)) for x in a])
    mean = np.array([np.mean(x) for x in p])*133.33
    observed = np.array([np.min(x) for x in p])*133.33
    direct = mean + (np.sqrt(a0)-mid)*column(rows, "stiffness_pa_m")
    if (not np.allclose(direct, fit, atol=1.e-8, rtol=0) or
            not np.allclose(mid**2, column(rows, "operating_area_m2"), atol=0, rtol=1.e-12)):
        raise ValueError("inconsistent mean pressure/diameter")
    err = fit-dbp
    return dict(site=site, n=len(rows), reference_area_inside=int(inside.sum()),
                median_error_pa=np.median(err), mae_pa=np.mean(abs(err)),
                p95_abs_pa=np.percentile(abs(err), 95), max_abs_pa=np.max(abs(err)),
                median_clock_width_pa=np.median(high-low),
                measured_min_mae_pa=np.mean(abs(observed-dbp)))


def wall(site, params, rows, bins):
    def v(key):
        x = column(rows, key)
        if not np.all(np.isfinite(x)):
            raise ValueError("invalid wall field "+key)
        return x
    for key in ("stiffness_pa_m", "gamma_kg_s", "c_wall_m_s", "wall_time_s"):
        if np.any((v("min_"+key) > v(key)) | (v("max_"+key) < v(key))):
            raise ValueError("timing interval excludes nominal "+key)
    tau = v("wall_time_s")
    ratio = tau/params["law_tau"]
    lo, hi = v("min_wall_time_s"), v("max_wall_time_s")
    beta = v("beta_n_m")/params["beta"]
    gamma = v("gamma_kg_s")/params["law_gamma"]
    signs = np.array([r["loss_under_timing"] for r in rows])
    samples = np.vstack([v(k) for k in ("gamma_kg_s", "gamma_lag_kg_s", "gamma_lead_kg_s")])
    if (not np.isin(signs, ["positive", "negative", "sign_change", "uncertain"]).all()
            or not np.all(v("probe_shift_s") == BOUND)
            or np.any(samples < v("min_gamma_kg_s")) or np.any(samples > v("max_gamma_kg_s"))
            or np.any((signs == "sign_change") & ((samples.min(0) >= 0) | (samples.max(0) <= 0)))):
        raise ValueError("invalid clock witness at "+site)
    return dict(site=site, harmonics=bins, n=len(rows),
                median_beta_ratio=np.median(beta), median_gamma_to_law=np.median(gamma),
                median_loop_gamma_to_law=np.median(v("loop_gamma_kg_s")/params["law_gamma"]),
                median_law_ms=1000*np.median(params["law_tau"]),
                median_script_ms=1000*np.median(params["tau"]), median_fit_ms=1000*np.median(tau),
                median_abs_script_error_ms=1000*np.median(abs(tau-params["tau"])),
                p05_to_law=np.percentile(ratio, 5), median_to_law=np.median(ratio),
                p95_to_law=np.percentile(ratio, 95), negative=int(np.sum(tau < 0)),
                abs_below_005_law=int(np.sum(abs(ratio) < .05)),
                median_residual_pct=100*np.median(v("relative_residual")),
                p95_residual_pct=100*np.percentile(v("relative_residual"), 95),
                median_work_n=np.median(v("loop_work_n")), bound_ms=1.e3*BOUND,
                loss_positive=int(np.sum(signs == "positive")), loss_negative=int(np.sum(signs == "negative")),
                sign_change=int(np.sum(signs == "sign_change")), uncertain=int(np.sum(signs == "uncertain")),
                law_inside=int(np.sum((lo <= params["law_tau"]) & (hi >= params["law_tau"]))),
                script_inside=int(np.sum((lo <= params["tau"]) & (hi >= params["tau"]))),
                median_interval_ms=1000*np.median(hi-lo))

def speed_data(site, params, rows, t, n):
    for key, expected in (("n", n), ("onset_s", t), ("reference_area_m2", params["area"]),
                          ("density_kg_m3", params["rho"]), ("c_ref_m_s", params["speed"])):
        if not np.array_equal(column(rows, key), expected):
            raise ValueError("batch changed "+site+" "+key)
    data = {name: column(rows, "c_"+name+"_m_s") for name in SPEEDS}
    data["ref"] = params["speed"]
    data["wi"] = column(rows, "early_wi_ratio")
    data["pu_r2"] = column(rows, "pu_r2")
    data["subject"] = np.arange(1, len(rows)+1)
    data["site"] = np.full(len(rows), site)
    return data


def score(site, data):
    rows = []
    common = np.logical_and.reduce([np.isfinite(data[name]) for name in SPEEDS])
    for method in SPEEDS:
        v = data[method]
        ok = np.isfinite(v)
        if not np.any(ok) or not np.all(v[ok] > 0):
            raise ValueError(f"unexpected {site} speed values for {method}")
        error = v-data["ref"]
        absolute = abs(error)
        pct = 100*error/data["ref"]
        worst = np.nanargmax(absolute)
        rows.append(dict(site=site, method=method, total=len(v), available=int(ok.sum()),
                         mean_error_m_s=np.mean(error[ok]), mae_m_s=np.mean(absolute[ok]),
                         p95_abs_m_s=np.percentile(absolute[ok], 95),
                         max_abs_m_s=absolute[worst], worst_site=data["site"][worst],
                         worst_subject=data["subject"][worst], median_pct=np.median(pct[ok]),
                         median_abs_pct=np.median(abs(pct[ok])), common=int(common.sum()),
                         common_mae_m_s=np.mean(absolute[common]) if common.any() else ""))
    return rows


def reflections(d):
    # Exploratory, fixed strata. The wave intensity ratio uses the declared
    # speed and is therefore not an independent quality flag for PU.
    good = np.isfinite(d["pu"]) & np.isfinite(d["lndu"]) & np.isfinite(d["wi"])
    bins = (0, .001, .01, .1, np.inf)
    rows = []
    for lo, hi in zip(bins, bins[1:]):
        mask = good & (d["wi"] >= lo) & (d["wi"] < hi)
        if not mask.any():
            continue
        row = dict(site="all", min_wi=lo, max_wi_exclusive=hi if np.isfinite(hi) else "",
                   n=int(mask.sum()), pu_r2_ge_0999=int(np.sum(mask & (d["pu_r2"] >= .999))))
        for method in ("pu", "lndu", "pu_lndu_mean"):
            error = 100*(d[method][mask]/d["ref"][mask]-1)
            row[method+"_median_pct"] = np.median(error)
            row[method+"_median_abs_pct"] = np.median(abs(error))
        rows.append(row)
    return rows


def run(exe, source, dest, check):
    d = load_dataset(source/"pwdb_data.mat")
    name = "pwdb_pw_indices.csv"
    verify(source/name, files[name])
    refs = read_table(source/name)
    if set(refs) != set(range(1, SUBJECTS+1)):
        raise ValueError("unexpected index IDs")
    dest.mkdir(parents=True)
    units, estimates, speeds, cohort, coefficients, pressures = [], [], [], [], [], []
    with (dest/"measurements.csv").open("w", newline="") as stream:
        for site in SITES:
            params = local(d, site)
            buf = io.StringIO()
            write_pua(d, [site], buf)
            data = buf.getvalue().encode("ascii")
            buf.close()
            p, _, a, t, n = signals(d, site)
            for bins in BANDS:
                rows = analyze(exe, data, site, bins)
                estimates.append(wall(site, params, rows, bins))
                if bins != PRIMARY:
                    continue
                units.append(verify_units(d, refs, site, rows))
                err, derivative = verify_fit(p, a, rows)
                coefficients.append(materials(site, params, rows, derivative))
                pressures.append(pressure_origin(site, params, rows, p, a, d.config.dbp))
                print(site, "independent max errors (K relative, tau s, residual, integral N)",
                      *(f"{val:.3g}" for val in err.values()), flush=True)
                if site == SITES[0]:
                    writer = csv.DictWriter(stream, fieldnames=rows[0], lineterminator="\n")
                    writer.writeheader()
                writer.writerows(rows)
                cohort.append(speed_data(site, params, rows, t, n))
                speeds.extend(score(site, cohort[-1]))
    all_data = {k: np.concatenate([x[k] for x in cohort]) for k in cohort[0]}
    speeds.extend(score("all", all_data))
    for label, records in (("units", units), ("wall", estimates), ("local", speeds),
                           ("reflection", reflections(all_data)), ("material", coefficients),
                           ("reference", pressures)):
        output(dest/f"pwdb-{label}.csv", records, check)


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("executable", type=Path)
    parser.add_argument("source", type=Path, help="pwdb_data.mat and pwdb_pw_indices.csv")
    parser.add_argument("output", type=Path, help="new directory")
    parser.add_argument("--check", action="store_true")
    args = parser.parse_args()
    run(args.executable.resolve(), args.source, args.output, args.check)
