"""Audit two independent native 55-vessel runs, including every cyclic interval."""
import csv
import itertools
import math
from pathlib import Path
import sys


def read(path):
    with path.open() as stream:
        return list(csv.DictReader(stream))


def require(ok, message):
    if not ok:
        raise ValueError(message)


def samples(path):
    with path.open() as f:
        for site, group in itertools.groupby(csv.DictReader(f), lambda r: r["id"]):
            yield site, list(group)


def load(case):
    beats = read(case/"beats.csv")
    require(len(beats) >= 2 and float(beats[-1]["root_change_pa"]) < .1, "unsettled root")
    require(max(float(r["max_volume_residual_m3"]) for r in beats) < 1e-14, "step volume residual")
    print(case, "last beat", beats[-1])
    raw = read(case/"full.csv")
    require(len(raw) == 1000, "expected a 1 s cycle at 1 kHz")
    geometry = {r["id"]: r for r in read(case/"tree.csv")}
    result = {r["id"]: r for r in read(case/"analysis"/"nonlinear_sites.csv")}
    require(len(result) == 56, "incomplete site summary")
    errors = dict(wall_pa=0., pressure_pa=0., velocity_m_s=0., flow_m3_s=0., wi_w_m2=0.,
                  characteristic_m_s=0.)
    for site, rows in samples(case/"analysis"/"nonlinear.csv"):
        require(len(rows) == len(raw), "short cycle")
        meta = result.pop(site)
        ref = geometry[site]
        c0, a0 = float(ref["c_m_s"]), float(ref["area_m2"])
        p, q, a = ([float(r[site+"_mid_"+key]) for r in raw] for key in ("p", "q", "area"))
        u = [x/y for x, y in zip(q, a)]
        # Obtain speed independently from pressure and the known pressure datum.
        c = [math.sqrt(c0*c0+(x-10000)/(2*1050)) for x in p]
        fwd, bwd = [], []
        for i, row in enumerate(rows):
            require(float(row["phase_s"]) == float(raw[i]["t"]), "different time grids")
            def v(key):
                value = float(row[key])
                require(math.isfinite(value), "nonfinite "+key)
                return value
            def audit(key, value):
                errors[key] = max(errors[key], abs(value))
            require(abs(v("c_m_s")-c[i]) < 1e-10, "inconsistent speed")
            require(v("lambda_f_m_s") > 0 > v("lambda_b_m_s"), "characteristic directions")
            audit("wall_pa", p[i]-10000-2*1050*c0**2*(math.sqrt(a[i]/a0)-1))
            dp, du = p[i]-p[i-1], u[i]-u[i-1]
            audit("pressure_pa", v("pf_pa")+v("pb_pa")-(p[i]-p[0]))
            audit("velocity_m_s", v("uf_m_s")+v("ub_m_s")-(u[i]-u[0]))
            audit("flow_m3_s", v("qf_m3_s")+v("qb_m3_s")-(q[i]-q[0]))
            audit("wi_w_m2", v("dif_W_m2")+v("dib_W_m2")-dp*du)
            for sign, key in [(1, "duf_m_s"), (-1, "dub_m_s")]:
                audit("characteristic_m_s", 2*v(key)-(du+sign*4*(c[i]-c[i-1])))
            fwd.append(v("dif_W_m2"))
            bwd.append(v("dib_W_m2"))
        ratio = -math.fsum(bwd)/math.fsum(fwd)
        require(abs(ratio-float(meta["variable_wi_ratio"])) < 1e-10, "WI ratio")
        yield site, meta, (p, q, c, fwd, bwd)
    require(not result, "missing site data")
    print(case, "maximum absolute residuals", errors)
    for key, maximum in errors.items():
        require(maximum < (1e-14 if key == "flow_m3_s" else 1e-8), "failed closure "+key)


def rel(x, y):
    return math.sqrt(math.fsum((a-b)**2 for a, b in zip(x, y))/math.fsum(b*b for b in y))


def compare(coarse, fine):
    grids = [read(case/"beats.csv") for case in (coarse, fine)]
    require(len(grids[0]) == len(grids[1]) and int(grids[0][-1]["cells"]) < int(grids[1][-1]["cells"])
            and float(grids[0][-1]["dt_s"]) == 2*float(grids[1][-1]["dt_s"]), "expected refined grid")
    for x, y in itertools.zip_longest(load(coarse), load(fine)):
        require(x and y and x[0] == y[0], "site mismatch")
        names = ["p", "q", "c", "wi_f", "wi_b"]
        errors = {k+"_relative_l2": rel(a, b) for k, a, b in zip(names, x[2], y[2])}
        for k, a, b in zip(names[3:], x[2][3:], y[2][3:]):
            # The time grids and derivative normalizations are identical.
            errors[k+"_peak_relative_change"] = max(map(abs, a))/max(map(abs, b))-1
            errors[k+"_integral_relative_change"] = math.fsum(a)/math.fsum(b)-1
            squared = [(v-w)**2 for v, w in zip(a, b)]
            peak = squared.index(max(squared))
            errors[k+"_max_difference_ms"] = peak
            errors[k+"_11ms_error_fraction"] = (
                sum(squared[(peak+j) % len(a)] for j in range(-5, 6))/sum(squared)
                if any(squared) else "")
        yield {**y[1], "coarse_variable_wi_ratio": x[1]["variable_wi_ratio"], **errors}


if __name__ == "__main__":
    coarse, fine, output = map(Path, sys.argv[1:])
    comparison = list(compare(coarse, fine))
    for key in ("p_relative_l2", "q_relative_l2", "c_relative_l2", "wi_f_relative_l2", "wi_b_relative_l2"):
        worst = max(comparison, key=lambda row: row[key])
        print(key, worst["id"], worst[key])
    with output.open("w", newline="") as f:
        writer = csv.DictWriter(f, fieldnames=comparison[0].keys(), lineterminator="\n")
        writer.writeheader()
        writer.writerows(comparison)
