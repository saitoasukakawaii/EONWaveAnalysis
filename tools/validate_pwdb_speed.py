"""Compare PWDB v0.2.0 path speeds, timing conventions and prescribed taper."""
import argparse
import csv
import itertools
from pathlib import Path

import numpy as np

from audit_pwdb import output
from pwdb_cohort import SITES
from pwdb_paths import PAIRS, ROUTES, route_segments
from pwdb_pua import FS, SUBJECTS, constants, load_dataset, local, radius
from validate_pwdb_wall import BOUND, column


def routes(d, order):
    """Root-to-sensor distance and integral of 1/c_d along linear radius tapers."""
    g = d.config.network
    rho, k1, k2, k3, _, _ = constants(d)
    x, weights = np.polynomial.legendre.leggauss(order)
    segments = {}
    result = {}
    for site in ROUTES:
        length = np.zeros(len(rho))
        time = np.zeros_like(length)
        for idx, f in route_segments(g, site):
            if (idx, f) not in segments:
                length_m = g.length[:, idx-1]*f
                inverse = np.zeros_like(rho)
                for t, w in zip(x, weights):
                    r = radius(d, idx, f*(t+1)/2)
                    inverse += .5*w*np.sqrt(1.5*rho/(k1*np.exp(k2*r)+k3))
                segments[idx, f] = length_m, length_m*inverse
            meters, seconds = segments[idx, f]
            length += meters
            time += seconds
        result[site] = length, time
    return result


def wrap(t, period):
    return t-period*np.rint(t/period)


def observations(d, source):
    """Recover physical origins without equating the lengths of cropped cycles."""
    result = {}
    with source.open() as stream:
        groups = itertools.groupby(csv.DictReader(stream), key=lambda r: r["site"])
        for site, group in groups:
            if site in result or site not in SITES:
                raise ValueError("repeated or unknown site "+site)
            rows = list(group)
            n = np.array(list(map(len, getattr(d.waves, "P_"+site))))
            t = getattr(d.waves.onset_times, "P_"+site)
            if (not np.array_equal(column(rows, "subject"), np.arange(1, SUBJECTS+1)) or
                    not np.array_equal(column(rows, "n"), n) or
                    not np.array_equal(column(rows, "onset_s"), t) or
                    not np.array_equal(column(rows, "c_ref_m_s"), local(d, site)["speed"])):
                raise ValueError("unexpected measurements at "+site)
            f = column(rows, "foot_s")
            if not np.all(np.isfinite(f) & (f >= 0) & (f < n/FS)):
                raise ValueError("missing or invalid foot at "+site)
            result[site] = dict(n=n, onset=t, raw=f, foot=wrap(f, n/FS))
    if set(result) != set(SITES):
        raise ValueError("incomplete PWDB measurement set")
    return result


def velocity(length, lag, period, bound=0.):
    """Same nominal sample and signed-lag convention as eon::wave::transit."""
    eps = 32*np.finfo(float).eps*period
    good = ((length > 0) & (lag >= (1-1.e-10)/FS) & (lag > bound+eps)
            & (lag < period/2-eps))
    return np.divide(length, lag, out=np.full_like(lag, np.nan), where=good)

# Independent single-beat tangent contrast based on the 30 ms linear fit
# and three-point diastolic baseline in the cited pressure TT algorithm.
GRID = np.arange(-7, 8)
SLOPE = GRID/(GRID@GRID)


def tangent(y, *, half=False):
    n = len(y)
    if n < 30 or np.ptp(y) <= 0:
        raise ValueError("insufficient pressure cycle")
    gradients = np.correlate(np.r_[y[-7:], y, y[:7]], SLOPE, mode="valid")
    j = np.argmax(gradients)
    center = np.mean(y[(GRID+j) % n])
    end, width = (np.argmax(y), n//2) if half else (j, n//4)
    ix = (np.arange(width+1)+end-width) % n
    k = ix[np.argmin(y[ix])]
    baseline = np.mean([y[k-1], y[k], y[(k+1) % n]])
    if gradients[j] <= 0:
        raise ValueError("unresolved rising limb")
    return (j+(baseline-center)/gradients[j])/FS


def contrast(a, b, delta, extra, *, variant="base"):
    """Pairwise roll, truncate, remove endpoint ramp, then find both feet."""
    n = min(len(a), len(b))
    samples = int(np.rint(FS*delta))
    if abs(FS*delta-samples) > 1.e-8 or abs(len(a)-len(b)) > 2:
        raise ValueError("unexpected PWDB timing grid")
    y = np.roll(b, samples+extra)[:n]
    x = a[:n]
    if variant == "recut":
        x, y = np.roll(x, n//2), np.roll(y, n//2)
    ramp = np.arange(n)/(n-1) if variant != "no_ramp" else 0.
    f1 = tangent(x-(x[-1]-x[0])*ramp, half=variant == "half")
    f2 = tangent(y-(y[-1]-y[0])*ramp, half=variant == "half")
    return wrap(f2-f1, n/FS)


def diagnostics(key, length, travel, period, foot, ref):
    valid = np.isfinite(velocity(length, travel, period, BOUND))
    if not valid.all():
        raise ValueError(f"unresolved main transit for {key}")
    short = velocity(length, travel-BOUND, period)
    long = velocity(length, travel+BOUND, period)
    stable = np.isfinite(short) & np.isfinite(long)
    relative = short/foot-1
    return dict(site=key, n=len(length), min_distance_m=np.min(length),
                median_distance_m=np.median(length), max_distance_m=np.max(length),
                min_foot_ms=1000*np.min(travel), median_foot_ms=1000*np.median(travel),
                median_theory_m_s=np.median(ref), median_foot_m_s=np.median(foot),
                timing_ms=1000*BOUND, stable=int(stable.sum()),
                median_max_change_pct=100*np.median(relative[stable]),
                max_change_pct=100*np.max(relative[stable]),
                over_10pct=int(np.sum(relative[stable] > .1)),
                inside=int(np.sum(stable & (long <= ref) & (ref <= short))))


def scores(key, length, period, theory, times):
    rows = []
    published = times["published"]
    for name, t in times.items():
        c = velocity(length, t, period)
        mask = np.isfinite(c)
        if not mask.any():
            raise ValueError(f"no valid {key} {name}")
        e = c[mask]-theory[mask]
        # Time errors also count finite negative and sub-sample differences.
        dt = 1000*(t-published)
        rows.append(dict(site=key, method=name, total=len(t), speeds=int(mask.sum()),
                         mae_m_s=np.mean(abs(e)), mean_error_m_s=np.mean(e),
                         p95_abs_m_s=np.percentile(abs(e), 95),
                         theory_median_abs_pct=100*np.median(abs(e/theory[mask])),
                         median_vs_published_ms=np.median(dt), mae_vs_published_ms=np.mean(abs(dt)),
                         p95_vs_published_ms=np.percentile(abs(dt), 95),
                         within_1us=int(np.sum(abs(dt) <= .001)), over_10ms=int(np.sum(abs(dt) > 10)),
                         worst_subject=np.argmax(abs(dt))+1, worst_ms=dt[np.argmax(abs(dt))]))
    return rows


def closure(delays):
    """All ten triangles on the five extra-aortic stations, in signed path order."""
    result = []
    for i, j, k in itertools.combinations("cbrfa", 3):
        for name in ("theory", "prescribed", "published", "foot", "tangent", "pair", "inclusive"):
            t = 1000*(delays[i+j][name]+delays[j+k][name]-delays[i+k][name])
            if name in ("theory", "prescribed", "foot", "tangent") and np.max(abs(t)) > 1.e-8:
                raise ValueError("inconsistent site-specific clocks")
            result.append(dict(site=i+j+k, method=name, total=len(t),
                               median_ms=np.median(t), mae_ms=np.mean(abs(t)),
                               p95_abs_ms=np.percentile(abs(t), 95),
                               over_1ms=int(np.sum(abs(t) > 1)), over_10ms=int(np.sum(abs(t) > 10)),
                               worst_abs_ms=np.max(abs(t))))
    return result


def outliers(key, up, down, distal, times):
    """Descriptive controls selected after inspection. Keep all denominators."""
    diff = 1000*(times["inclusive"]-times["published"])
    large = abs(diff) > 10
    early = wrap(np.array(list(map(np.argmin, distal))), down["n"]) < -15
    equal = up["n"] == down["n"]
    row = dict(site=key, n=len(diff), equal_n=int(equal.sum()), early_trough=int(early.sum()),
               over_10ms=int(large.sum()), earlier_by_10ms=int(np.sum(diff < -10)),
               equal_over_10ms=int(np.sum(equal & large)),
               early_trough_over_10ms=int(np.sum(early & large)))
    for name in ("half", "no_ramp", "recut"):
        other = 1000*(times[name]-times["published"])
        row[name+"_over_10ms"] = int(np.sum(abs(other) > 10))
        row[name+"_still_over_10ms"] = int(np.sum(large & (abs(other) > 10)))
        row[name+"_within_1ms"] = int(np.sum(large & (abs(other) <= 1)))
        row[name+"_new_over_10ms"] = int(np.sum(~large & (abs(other) > 10)))
        row[name+"_shift_p95_ms"] = np.percentile(abs(diff-other), 95)
    return row


def run(source, measurements, dest, check):
    d = load_dataset(source/"pwdb_data.mat")
    w = observations(d, measurements)
    r, refined = routes(d, 16), routes(d, 32)
    max_error = max(np.max(abs(r[k][1]-refined[k][1])) for k in r)
    if max_error > 1.e-12:
        raise ValueError("insufficient taper quadrature")
    print(f"Max 16/32-point timing difference {max_error:.3g} s")
    waves = {k: getattr(d.waves, "P_"+k) for k in ROUTES}
    period = w["AorticRoot"]["n"]/FS
    f = {k: wrap(np.array(list(map(tangent, y))), w[k]["n"]/FS) for k, y in waves.items()}
    results, conditioning, controls, delays = [], [], [], {}
    dest.mkdir(parents=True)
    with (dest/"path-times.csv").open("w", newline="") as stream:
        writer = csv.writer(stream, lineterminator="\n")
        for key, (src, dst) in PAIRS.items():
            length = r[dst][0]-r[src][0]
            prescribed = r[dst][1]-r[src][1]
            ref = np.array([getattr(h, "PWVt_"+key) for h in d.haemods])
            published = np.array([getattr(h, "PWV_"+key) for h in d.haemods])
            if not np.all((ref > 0) & (published > 0) & (prescribed > 0) & (length > 0)):
                raise ValueError("invalid timing reference")
            a, b = w[src], w[dst]
            delta = b["onset"].astype(float)-a["onset"]
            def pair(extra, variant="base"):
                return np.array([contrast(x, y, t, extra, variant=variant)
                                 for x, y, t in zip(waves[src], waves[dst], delta)])
            times = dict(theory=length/ref, prescribed=prescribed, published=length/published,
                         foot=wrap(delta+b["foot"]-a["foot"], period),
                         onset=wrap(delta, period), no_origin=wrap(b["foot"]-a["foot"], period),
                         raw_cycle=wrap(delta+b["raw"]-a["raw"], period),
                         tangent=wrap(delta+f[dst]-f[src], period), pair=pair(0), inclusive=pair(1),
                         half=pair(1, "half"), no_ramp=pair(1, "no_ramp"), recut=pair(1, "recut"))
            controls.append(outliers(key, a, b, waves[dst], times))
            if not delays:
                writer.writerow(["path", "subject", "distance_m", "root_period_s", "n_up", "n_down"]
                                + [s+"_s" for s in times])
            for i in range(SUBJECTS):
                writer.writerow([key, i+1, length[i], period[i], a["n"][i], b["n"][i]]
                                + [v[i] for v in times.values()])
            delays[key] = times
            results.extend(scores(key, length, period, ref, times))
            foot = velocity(length, times["foot"], period)
            record = diagnostics(key, length, times["foot"], period, foot, ref)
            record["different_lengths"] = int(np.sum(a["n"] != b["n"]))
            record["different_cycle_branch"] = int(np.sum(abs(times["foot"]-times["raw_cycle"]) > 1.e-10))
            record["median_added_ms"] = 1000*np.median(times["inclusive"]-times["pair"])
            conditioning.append(record)
            print(key, f"{record['median_foot_ms']:.2f} ms, "
                  f"median clock sensitivity {record['median_max_change_pct']:.2f}%", flush=True)
    output(dest/"pwdb-paths.csv", conditioning, check)
    output(dest/"pwdb-speed.csv", results, check)
    output(dest/"pwdb-closure.csv", closure(delays), check)
    output(dest/"pwdb-path-outliers.csv", controls, check)


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("source", type=Path, help="directory containing pwdb_data.mat")
    parser.add_argument("measurements", type=Path, help="measurements.csv from validate_pwdb_wall.py")
    parser.add_argument("output", type=Path, help="new directory")
    parser.add_argument("--check", action="store_true")
    args = parser.parse_args()
    run(args.source, args.measurements, args.output, args.check)
