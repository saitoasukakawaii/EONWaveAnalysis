"""Compare harmonic balance and truncated expansions at the original B5 observation times."""
import argparse
from collections import defaultdict
import math
from pathlib import Path
from statistics import mean
import sys
from tempfile import TemporaryDirectory

try:
    import numpy as np
except ImportError:
    if __name__ == "__main__" and "--check" in sys.argv:
        sys.exit(77)
    raise

import observation_b5
from balance_clock37 import sensitivity
from balance_checks import check_balance, check_ports
import validate_boileau37 as b
import validate_voigt37 as v
from validate_graph9 import dump, project, rows

MODELS = (*v.orders, "balance")


def close(x, y, atol=1.e-8):
    if not math.isclose(float(x), float(y), rel_tol=1.e-8, abs_tol=atol):
        raise ValueError(f"inconsistent B5 result {x} vs {y}")


def power(out, count, loads, high):
    state = check_balance(out, count*37, 1.e-10)
    # Net flux at the external ports from exported harmonics, using absolute
    # pressures. Local pressure gauges cancel because mean flow is conserved.
    ports = defaultdict(list)
    for r in rows(out/"balance_harmonics.csv"):
        if r["id"] == "root" or r["id"] in loads:
            ports[r["id"]].append(r)
    if len(ports) != 1+len(loads) or any(len(p) != high+1 for p in ports.values()):
        raise ValueError("external port count")
    def flux(port):
        return math.fsum((1 if not j else 2)*(v.phasor(row, "total_end").conjugate()*
                         v.phasor(row, "q_end")).real for j, row in enumerate(ports[port]))
    incoming, outgoing = flux("root"), math.fsum(flux(k) for k in loads)
    close(incoming-outgoing, state["port_drop_w"], 1.e-10)
    state.update(check_ports(out, len(loads), "resistor", state["port_drop_w"]))
    back = b.pout*v.phasor(ports["root"][0], "q_end").real
    close(incoming-back, state["inlet_static_w"]+state["inlet_kinetic_w"], 1.e-10)
    close(outgoing-back, state["series_w"]+state["outlet_kinetic_w"], 1.e-10)
    if (abs(state["residual_w"]) > 1.e-8 or state["max_abs_residual_w"] > 1.e-9
            or state["max_mass_rms_m3_s"] > 1.e-13 or state["max_momentum_rms_pa"] > 1.e-5):
        raise ValueError("power or integrated equation mismatch")
    return dict(**state, inlet_w=incoming, outlet_w=outgoing)


def changes(out, middle, probes, measured, case):
    """Check every pair by adding and removing one harmonic at a time."""
    table = defaultdict(list)
    for r in rows(out/"observation_changes.csv"):
        k = middle[r["id"]], r["field"], r["model"], r["reference"]
        if int(r["h"]) != len(table[k]):
            raise ValueError("out-of-order contribution")
        table[k].append(r)

    def allocate(a, b, delta, weight):
        # Average the changes in the squared errors at the two ends of
        # the comparison. This checks the symmetric treatment of cross terms.
        def mse(v):
            return np.mean((weight*v.T)**2, axis=-1)
        norm = np.sqrt(mse(a))+np.sqrt(mse(b))
        if not norm:
            return np.zeros(delta.shape[1])
        add = mse(b[:, None]+delta)-mse(b)
        remove = mse(a)-mse(a[:, None]-delta)
        return .5*(add+remove)/norm

    for (segment, site, field), (_, y, _) in measured.items():
        for i, model in enumerate(MODELS):
            for ref in MODELS[:i]:
                a, b0 = (probes[segment, field, m] for m in (model, ref))
                records = table.pop((segment, field, model, ref))
                if len(records) != case["harmonics"]+1:
                    raise ValueError("incomplete harmonic comparison")
                delta = a.operator.real-b0.operator.real
                left, right = a.predicted-y, b0.predicted-y
                unit = .001 if field == "p" else 1.e6
                raw = [float(r["rmse_contribution"])*unit for r in records]
                pp = np.array([float(r["rms_contribution_pp"]) for r in records])
                np.testing.assert_allclose(raw, allocate(left, right, delta, 1.), atol=1.e-10, rtol=1.e-8)
                np.testing.assert_allclose(pp, allocate(left, right, delta, a.factor), atol=1.e-10, rtol=1.e-8)
                change = b.metrics(field, a.predicted, y)["rms_pct"]-b.metrics(field, b0.predicted, y)["rms_pct"]
                close(math.fsum(pp), change, 1.e-10)
                if model == "balance" and ref == "linear":
                    yield dict(**case, id=segment, site=site, field=field, rms_change_pp=change,
                               dc_pp=pp[0], h1_pp=pp[1], h2_4_pp=math.fsum(pp[2:5]),
                               h5_20_pp=math.fsum(pp[5:21]), h21_up_pp=math.fsum(pp[21:]))
    if table:
        raise ValueError("unexpected harmonic comparison")


def analyze(exe, work, count, wall, high, measured, children, results):
    q0 = b.drive(b.examples/"boileau2015", work)
    folder, middle, loads = v.mesh(work, count, b.geometry())
    options = (*observation_b5.options(folder, count), "--harmonic-balance", "--balance-tol", "1e-10",
               "--observation-changes")
    out = v.solve(exe, folder, wall, "9", high, options)
    case = dict(slices=count, wall=wall, harmonics=high)
    scores = {(middle[r["id"]], r["field"], r["model"]): r for r in rows(out/"observation_scores.csv")}
    bands = {(middle[r["id"]], r["field"], r["model"]): r for r in rows(out/"observation_bands.csv")
             if (r["lo"], r["hi"]) == ("5", "20")}
    if len(scores) != 64 or scores.keys() != bands.keys():
        raise ValueError("expected 8 sites by 2 fields by 4 models")
    probes = {}
    for model in MODELS:
        spectra, boundaries = v.signals(out, model, high, count, middle, loads, children, q0)
        if model == "balance":
            results["power"].append(dict(**case, **boundaries, **power(out, count, loads, high)))
        sites = []
        for (segment, name, field), (phase, ref, _) in measured.items():
            key = segment, field, model
            r = scores[key]
            direct = observation_b5.Direct(phase, ref, spectra[segment, field], field)
            probes[key] = direct
            values = b.metrics(field, direct.predicted, ref)
            close(r["rms_pct"], values["rms_pct"])
            close(r["ac_l2_pct"], values["ac_l2_pct"])
            sites.append(dict(**case, model=model, id=segment, site=name, field=field, samples=len(ref),
                              rms_pct=values["rms_pct"], ac_l2_pct=values["ac_l2_pct"],
                              amplitude_5_20_pct=float(bands[key]["amplitude_mae_pct"]),
                              complex_5_20_pct=float(bands[key]["complex_rms_pct"])))
        results["sites"].extend(sites)
        summary = dict(**case, model=model)
        for field in ("p", "q"):
            for metric in ("rms_pct", "ac_l2_pct", "amplitude_5_20_pct", "complex_5_20_pct"):
                summary[field+"_"+metric] = mean(r[metric] for r in sites if r["field"] == field)
        results["scores"].append(summary)
        print(count, wall, high, model, round(summary["p_rms_pct"], 6),
              round(summary["q_rms_pct"], 6), flush=True)
    contributions = list(changes(out, middle, probes, measured, case))
    results["changes"].extend(contributions)
    stress = list(sensitivity(probes, contributions, observation_b5.width))
    results["sensitivity"].extend(dict(**case, **row) for row in stress)
    for r in rows(out/"observation_clock.csv"):
        if r["scope"] != "mean" or r["model"] != "balance":
            continue
        field, ref = r["field"], r["reference"]
        # Independent values of the same group at common shifts, never
        # independent rephasing of individual sites or candidate models.
        group = [(weight/8, probe) for (_, f, model), probe in probes.items() if field == f
                 for name, weight in (("balance", 1), (ref, -1)) if name == model]
        low, high_value, _ = observation_b5.extrema(group)
        if field == "q" and ref == "linear":
            bounds = stress[0]
            if not (bounds["total_pp_min"] <= low and bounds["total_pp_max"] >= high_value):
                raise ValueError("common clock range missed a direct witness")
        for name, expected in (("minimum", low), ("maximum", high_value)):
            close(r[name], expected, 2.e-6)
        results["clock"].append(dict(**case, field=field, reference=ref, bound_s=r["bound_s"],
                                     **{k: float(r[k]) for k in ("nominal", "minimum", "maximum",
                                                                 "min_gap", "max_gap")}))


def validate(exe, dest, check):
    children = defaultdict(list)
    for row in b.geometry():
        children[row["parent"]].append(row["id"])
    measured = b.measured(b.examples/"boileau2015")
    results = defaultdict(list)
    for n, high in ([(9, 20)] if check else [(9, 20), (9, 60), (27, 20), (27, 40), (27, 60)]):
        for wall in ("elastic", "voigt"):
            with TemporaryDirectory() as tmp:
                analyze(exe, Path(tmp), n, wall, high, measured, children, results)
    if len(results["clock"]) != 8*len(results["power"]):
        raise ValueError("clock comparison count")
    if check:
        for name in ("sites", "clock", "power", "changes", "sensitivity"):
            ref = [x for x in rows(project/"validation"/f"balance37-{name}.csv")
                   if x["slices"] == "9" and x["harmonics"] == "20"]
            if len(ref) != len(results[name]):
                raise ValueError("missing B5 table "+name)
            for x, y in zip(results[name], ref):
                for k, v in x.items():
                    if k in ("iterations", "residual"):
                        continue
                    if isinstance(v, float):
                        close(v, y[k], 2.e-7 if name != "power" else 1.e-9)
                    elif str(v) != y[k]:
                        raise ValueError((k, v, y[k]))
    else:
        dest.mkdir(parents=True)
        for name, records in results.items():
            dump(dest/f"balance37-{name}.csv", records)


if __name__ == "__main__":
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("solver", type=Path)
    p.add_argument("output", type=Path, nargs="?")
    p.add_argument("--check", action="store_true", help="two-run offline regression")
    options = p.parse_args()
    if bool(options.output) == options.check:
        p.error("provide a new directory or --check")
    validate(options.solver.resolve(), options.output, options.check)
