"""Check nonlinear propagation and Voigt wall memory against the B5 measurements."""
import argparse
from collections import defaultdict
import math
from pathlib import Path
from statistics import mean
import subprocess
from tempfile import TemporaryDirectory

import validate_boileau37 as b
from validate_graph9 import dump, project, rows

orders = ("linear", "second", "third")


def signals(directory, model, high, n, middle, loads, children, q0):
    prefix = {"linear": "", "balance": "balance_"}.get(model, model+"_order_")
    table = rows(directory/(prefix+"harmonics.csv"))
    spectra, ends = defaultdict(list), defaultdict(dict)
    for row in table:
        site = row["id"]
        h = round(float(row["hz"])*b.period)
        if not (0 <= h <= high and math.isclose(float(row["hz"])*b.period, h, abs_tol=1e-10)):
            raise ValueError("misaligned frequency")
        if site in ends[h]:
            raise ValueError("duplicate harmonic")
        ends[h][site] = row
        if site in middle:
            for key, scale in (("p", .001), ("q", 1e6)):
                a = spectra[middle[site], key]
                if len(a) != h:
                    raise ValueError("non-contiguous spectrum")
                a.append(scale*phasor(row, key+"_mid"))
    if len(spectra) != 74 or any(len(a) != high+1 for a in spectra.values()):
        raise ValueError("missing site")
    eq = abs(sum(phasor(ends[0][s], "q_end") for s in loads)-q0)
    flow, total, terminal = 0., 0., 0.
    for h in range(high+1):
        data = ends[h]
        for site, r in loads.items():
            row = data[site]
            terminal = max(terminal, abs(phasor(row, "p_end")-r*phasor(row, "q_end")-(0 if h else b.pout)))
        if model == "linear":
            continue
        for parent, kids in children.items():
            a = data[f"{parent}_{n}"] if parent != "0" else data["root"]
            q = phasor(a, "q_end")
            for child in kids:
                r = data[child+"_1"]
                q -= phasor(r, "q_start")
                total = max(total, abs(phasor(a, "total_end")-phasor(r, "total_start")))
            flow = max(flow, abs(q))
    if not (eq < 1e-15 and flow < 1e-15 and max(total, terminal) < 1e-8):
        raise ValueError(f"inconsistent B5 boundaries {eq} {flow} {total} {terminal}")
    return spectra, dict(dc_imbalance_m3_s=eq, terminal_error_pa=terminal,
                          flow_error_m3_s=flow if prefix else "", total_error_pa=total if prefix else "")


def phasor(r, key):
    return complex(float(r[key+"_re"]), float(r[key+"_im"]))


def mesh(dest, n, vessels):
    folder, middle, loads = b.silicone37.mesh(dest, n, vessels, b.rho, split_all=True)
    sites = [dict(id=s) for s in middle]
    sites += [dict(id=v["id"]+"_"+str(k)) for v in vessels for k in (1, n)]
    dump(folder/"sites.csv", sites)
    return folder, middle, loads


def solve(exe, folder, wall, profile, high, extra=()):
    out = folder/f"{wall}-{profile}-{high}"
    options = ["--walls", folder/"walls.csv"] if wall == "voigt" else []
    subprocess.run([exe, folder/"graph.csv", folder/"r.csv", folder.parent/"inflow.csv", out,
                    "--sites", folder/"sites.csv", "--area", "--mu", str(b.mu), "--rho", str(b.rho),
                    "--profile", profile, "--mean-wall", "0", "--pout", str(b.pout),
                    "--resistance", "pure", "--third-order", "--drive-bins", str(b.bins),
                    "--bins", str(high), *options, *extra], check=True, stdout=subprocess.DEVNULL)
    return out


def validate(exe, dest, quick):
    dest.mkdir(parents=True, exist_ok=True)
    inputs = b.examples/"boileau2015"
    data = b.measured(inputs)
    q0 = b.drive(inputs, dest)
    vessels = b.geometry()
    children = defaultdict(list)
    for v in vessels:
        children[v["parent"]].append(v["id"])
    scores, details, constraints = [], [], []
    for n in ([9] if quick else [9, 27, 81]):
        folder, middle, loads = mesh(dest, n, vessels)
        trials = [("voigt", "9", 60)]
        if not quick and n == 27:
            trials += [("elastic", "9", 60), ("voigt", "2", 60), ("voigt", "9", 20), ("voigt", "9", 40)]
        for wall, profile, high in trials:
            out = solve(exe, folder, wall, profile, high)
            for model in orders:
                values, residual = signals(out, model, high, n, middle, loads, children, q0)
                case = dict(slices=n, wall=wall, profile=profile, harmonics=high, model=model)
                constraints.append(dict(**case, **residual))
                shifts = [-5, -1, 0, 1, 5] if (n, wall, profile, high) == (27, "voigt", "9", 60) else [0]
                for shift in shifts:
                    result = []
                    for (i, name, field), (phase, ref, _) in data.items():
                        pred = b.synthesize(values[i, field], [t+.001*shift for t in phase])
                        result.append(dict(**case, shift_ms=shift, id=i, site=name, field=field,
                                           samples=len(ref), **b.metrics(field, pred, ref)))
                    details.extend(result)
                    summary = dict(**case, shift_ms=shift)
                    for f in ("p", "q"):
                        y = [r for r in result if r["field"] == f]
                        worst = max(y, key=lambda r: r["rms_pct"])
                        summary.update({f+"_rms_pct": mean(r["rms_pct"] for r in y),
                                        f+"_ac_pct": mean(r["ac_l2_pct"] for r in y),
                                        f+"_worst": worst["site"], f+"_worst_pct": worst["rms_pct"]})
                    scores.append(summary)
                    if not shift:
                        print(n, wall, profile, high, model, summary["p_rms_pct"], summary["q_rms_pct"], flush=True)
    if quick:
        reference = [r for r in rows(project/"validation"/"voigt37-sites.csv") if r["slices"] == "9"]
        if len(reference) != len(details) or len(details) != 48:
            raise ValueError("missing control")
        for a, r in zip(details, reference):
            if (any(str(a[k]) != r[k] for k in ("model", "id", "field", "samples"))
                    or any(not math.isclose(a[k], float(r[k]), rel_tol=2e-8, abs_tol=1e-9)
                           for k in ("rms_pct", "ac_l2_pct", "predicted_max", "predicted_min"))):
                raise ValueError("changed B5 Voigt score at "+a["site"])
    else:
        dump(dest/"voigt37.csv", scores)
        dump(dest/"voigt37-sites.csv", details)
        dump(dest/"voigt37-balance.csv", constraints)


if __name__ == "__main__":
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("solver", type=Path)
    p.add_argument("output", nargs="?", type=Path)
    p.add_argument("--check", action="store_true")
    args = p.parse_args()
    if not args.output and not args.check:
        p.error("specify an output directory or --check")
    with TemporaryDirectory() as tmp:
        validate(args.solver.resolve(), args.output or Path(tmp), args.check)
