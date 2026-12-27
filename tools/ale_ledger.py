"""Audit and classify the signed step volumes of a two-port moving control volume."""
import argparse
import csv
import math
import sys
from pathlib import Path

# Each prefix identifies a different set of raw observations. Some controls
# deliberately repeat the same physical condition to check reproducibility.
prefixes = ("", "extra-", "time-", "order-", "local-")


def read(path):
    with path.open() as f:
        return list(csv.DictReader(f))


def write(path, rows):
    with path.open("x", newline="") as f:
        table = csv.DictWriter(f, fieldnames=rows[0], lineterminator="\n")
        table.writeheader()
        table.writerows(rows)


def groups(rows):
    result = {}
    for r in rows:
        key = r["family"], r["case"], r["opening"]
        result.setdefault(key, []).append(r)
    return result


def summarize(rows, period=.8, absolute=1.e-15, relative=0.):
    if not (period > 0 and absolute >= 0 and 0 <= relative <= 1 and math.isfinite(period+absolute+relative)):
        raise ValueError("invalid period or transport tolerances")
    if not rows:
        raise ValueError("no accepted steps")
    def nodes(row):
        return int(row["cells"]),int(row["entry_interior"]),int(row["exit_interior"])
    mesh = nodes(rows[0])
    if mesh[0]<=0 or min(mesh)<0 or any(nodes(r)!=mesh for r in rows):
        raise ValueError("inconsistent control-volume mesh")
    previous, time, step = None, 0., int(rows[0]["step"])-1
    scales = []
    for r in rows:
        step += 1
        d = {k: float(v) for k, v in r.items() if k.endswith(("_s", "_m3"))}
        if not all(map(math.isfinite, d.values())):
            raise ValueError("non-finite volume or timestamp")
        old_phase = time
        time += d["dt_s"]
        if not (d["dt_s"] > 0 and int(r["step"]) == step >= 0 and
                d["phase_s"] > old_phase and abs(time-d["phase_s"]) <= 1.e-10*period):
            raise ValueError("accepted steps are not consecutive")
        v0, v1 = d["volume_before_m3"], d["volume_after_m3"]
        tolerance = 5.e-11*max(v0, v1, abs(d["entry_m3"]), abs(d["exit_m3"]))
        if min(v0, v1) <= 0 or previous is not None and abs(previous-v0) > 5.e-11*max(v0,previous):
            raise ValueError("volume history is not continuous")
        previous = v1
        checks = [v1-v0-d["dv_m3"], d["dv_m3"]-d["entry_m3"]+d["exit_m3"]+d["wall_m3"]-d["residual_m3"],
                  d["residual_m3"]-d["geometry_m3"]-d["div_m3"]-d["divergence_error_m3"],
                  d["geometry_m3"]-d["dv_m3"]-d["entry_mesh_end_m3"]+d["exit_mesh_end_m3"]+d["wall_mesh_end_m3"],
                  d["dv_m3"]+d["entry_swept_m3"]-d["exit_swept_m3"]-d["wall_swept_m3"]-d["gcl_error_m3"],
                  d["gcl_error_m3"], d["divergence_error_m3"], d["section_error_m3"]]
        for key in ("entry", "exit", "wall"):
            checks.append(d[key+"_spatial_m3"]-d[key+"_mesh_end_m3"]-d[key+"_m3"])
            if d[key+"_max_relative_m_s"] < 0:
                raise ValueError("negative maximum velocity")
        scales.append(max(v0,v1,*(abs(v) for k,v in d.items() if k.endswith(
            ("_spatial_m3","_mesh_end_m3","_swept_m3")))))
        if not all(map(math.isfinite,checks)) or max(map(abs, checks)) > tolerance:
            raise ValueError("inconsistent moving volume or section integrals")
    if abs(time-period) > 1.e-10*period:
        raise ValueError("expected one complete cycle")

    def integral(key, transform=float):
        return math.fsum(transform(float(r[key+"_m3"])) for r in rows)

    def positive(value):
        return max(value, 0.)

    a, b = integral("entry"), integral("exit")
    gross = max(integral("entry", abs), integral("exit", abs))
    defect = integral("residual", abs)
    # Stress the two raw nets separately by the entire stepwise L1 imbalance.
    # This is a sensitivity convention, not a bound on physical model error.
    guard = 64*sys.float_info.epsilon*math.fsum(scales)
    fixed = absolute+defect+guard
    limit = fixed+relative*gross
    if not math.isfinite(limit):
        raise ValueError("overflow computing net tolerance")
    remaining = max(min(a,b), -max(a,b))-fixed
    cutoff = max(0.,remaining)/gross if gross and min(mesh[1:]) else None
    margin = remaining-relative*gross
    if remaining>0 and relative==cutoff:
        margin = 0.
    direction = ("forward" if a>0 else "reverse") if margin>0 else "unresolved"
    # For these no-slip P1 cuts a rim-only mesh has no independent
    # velocity sample. Arithmetic round-off cannot establish a sign.
    if min(mesh[1:])==0:
        direction = "unresolved"
    # For a second, narrower test, split only the minimum closure correction:
    # entry += w*r and exit -= (1-w)*r, arbitrary w in [0,1] on each step.
    pos = integral("residual", positive)
    neg = integral("residual", lambda v: min(v, 0.))
    return dict(steps=len(rows), entry_net_m3=a, exit_net_m3=b, entry_forward_m3=integral("entry", positive),
                entry_reverse_m3=integral("entry", lambda v: positive(-v)),
                exit_forward_m3=integral("exit", positive),
                exit_reverse_m3=integral("exit", lambda v: positive(-v)),
                change_m3=integral("dv"), wall_m3=integral("wall"), signed_defect_m3=integral("residual"),
                abs_defect_m3=defect, gross_m3=gross, defect_fraction=defect/gross if gross else "",
                abs_div_m3=integral("div", abs), abs_geometry_m3=integral("geometry", abs),
                max_gcl_m3=max(abs(float(r["gcl_error_m3"])) for r in rows),
                max_div_check_m3=max(abs(float(r["divergence_error_m3"])) for r in rows),
                max_section_check_m3=max(abs(float(r["section_error_m3"])) for r in rows),
                split_entry_low_m3=a+neg, split_entry_high_m3=a+pos,
                split_exit_low_m3=b-pos, split_exit_high_m3=b-neg, roundoff_m3=guard, threshold_m3=limit,
                margin_m3=margin,critical_rtol=cutoff if cutoff is not None else "",direction=direction,
                entry_interior=int(rows[0]["entry_interior"]), exit_interior=int(rows[0]["exit_interior"]),
                max_relative_m_s=max(float(r[key+"_max_relative_m_s"]) for r in rows for key in ("entry", "exit")),
                max_wall_relative_m_s=max(float(r["wall_max_relative_m_s"]) for r in rows))


def calculate(records, period=.8, absolute=1.e-15, relative=0.):
    return [dict(family=f, case=name, opening=hole, **summarize(rr, period, absolute, relative))
            for (f, name, hole), rr in groups(records).items()]


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("steps", type=Path)
    parser.add_argument("output", type=Path)
    parser.add_argument("--period", default=.8, type=float)
    parser.add_argument("--net-atol", default=1.e-15, type=float)
    parser.add_argument("--net-rtol", default=0., type=float)
    args = parser.parse_args()
    results = calculate(read(args.steps), args.period, args.net_atol, args.net_rtol)
    if not results:
        raise ValueError("missing opening cycles")
    write(args.output, results)
    print(len(results), "cycles,", sum(v["direction"] == "unresolved" for v in results), "unresolved")
