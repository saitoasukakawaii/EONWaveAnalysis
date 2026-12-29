"""Convergence against 68-beat native solutions at frozen and transferred RCR loads."""
import argparse
import math
from pathlib import Path
import subprocess
from tempfile import TemporaryDirectory

from balance_checks import check_balance, check_ports
from validate_jcj9 import archive, assess, decode, dump, fields, mesh, reference, rho, rows, samples

LEVELS = ("half", "quarter")
TRANSFER = ("fixed", "balanced")
MODELS = {"linear": "full", "second": "second_order", "third": "third_order", "balance": "balance"}
CONTROLS = ((9, 32, 32),)
BASE = (129, 96, 96)
SLICES = (1, 9, 33, 129, 257)
STUDY = (*CONTROLS, (1, 96, 96), (9, 96, 96), (33, 96, 96),
         (129, 16, 16), (129, 32, 32), (129, 32, 96), (129, 64, 64), BASE, (257, 96, 96))


def subset(table, name):
    return [r for r in table if r["case"] == name]


def collect(refined, transfer, dest):
    """Keep exactly the inputs needed to check the reference without a native build."""
    for folder, files in ((refined, ("jcj9-loads.csv", "jcj9-drive.csv")),
                          (transfer, ("jcj9-tuning.csv", "jcj9-tuned-loads.csv"))):
        for file in files:
            if rows(folder/file) != rows(archive/file):
                raise ValueError(f"{folder/file} differs from the load and drive archive")
    metrics = []
    for level in LEVELS:
        record, = rows(refined/level/"metrics.csv")
        if record["case"] != level or not 0 <= float(record["max_beat_drift"]) < 1.e-6:
            raise ValueError("native periodicity")
        metrics.append(record)
    dump(dest/"balance9-levels.csv", metrics)
    for name in TRANSFER:
        if rows(transfer/name/"jcj9-drive.csv") != rows(archive/"jcj9-drive.csv"):
            raise ValueError("transferred inlet differs")
        expected = [{k: v for k, v in r.items() if k != "case"}
                    for r in subset(rows(archive/"jcj9-tuned-loads.csv"), name)]
        if rows(transfer/name/"jcj9-loads.csv") != expected:
            raise ValueError("transferred loads differ")
    for label in ("native", "tail"):
        data = []
        for name in LEVELS+TRANSFER:
            folder = (refined if name in LEVELS else transfer)/name
            data.extend(dict(case=name, **r) for r in rows(folder/f"jcj9-{label}.csv"))
        dump(dest/f"balance9-{label}.csv", data)


def datasets(source):
    inlet = rows(archive/"jcj9-drive.csv")
    tuned = rows(archive/"jcj9-tuned-loads.csv")
    times = {r["case"]: float(r["tau_s"]) for r in rows(archive/"jcj9-tuning.csv")}
    tables = [rows(source/f"balance9-{name}.csv") for name in ("native", "tail")]
    metrics = rows(source/"balance9-levels.csv")
    if ([r["case"] for r in metrics] != list(LEVELS)
            or any(not 0 <= float(r["max_beat_drift"]) < 1.e-6 for r in metrics)
            or [float(r["target_dx_m"]) for r in metrics] != [.000375, .0001875]
            or [int(r["cells"]) for r in metrics] != [1623, 3235]):
        raise ValueError("unexpected native refinement")
    original, drive, base = reference(archive)
    for table in tables:
        if {r["case"] for r in table} != set(LEVELS+TRANSFER):
            raise ValueError("missing reference")
    refs = {"original": base}
    loads = {"original": original}
    for name in LEVELS+TRANSFER:
        frozen = name in LEVELS
        data = rows(archive/"jcj9-loads.csv") if frozen else subset(tuned, name)
        bc, q, ref = decode(data, inlet, *(subset(t, name) for t in tables),
                            4.16879205842971 if frozen else times[name])
        if q != drive or (frozen and bc != original):
            raise ValueError("inconsistent native drive or load")
        refs[name] = ref
        if not frozen:
            loads[name] = bc
    return drive, refs, loads


def solve(exe, d, drive, loads, n, k, h):
    middle = mesh(d, n, loads)
    dump(d/"sites.csv", [dict(id=s) for s in middle])
    dump(d/"inflow.csv", [dict(t=j/samples, q_m3_s=v) for j, v in enumerate(drive)])
    subprocess.run([exe, d/"segments.csv", d/"loads.csv", d/"inflow.csv", d/"out",
                    "--sites", d/"sites.csv", "--area", "--resistance", "explicit",
                    "--rho", str(rho), "--mu", ".004", "--profile", "9", "--mean-wall", "7332.71",
                    "--bins", str(h), "--drive-bins", str(k), "--third-order",
                    "--harmonic-balance", "--balance-tol", "1e-11"], check=True, stdout=subprocess.DEVNULL)
    return d/"out", middle


def split(out, middle, ref, score, label):
    """Break the total error into orthogonal DC, pulsatile and omitted-reference terms."""
    data = rows(out/"balance.csv")
    for field in fields:
        total = dc = ac = outside = 0.
        for key, name in middle.items():
            y, tail = ref[name, field]
            column = "m"+key+"_mid_"+("area" if field == "a" else field)
            if len(data) != samples or len(y) != samples:
                raise ValueError("incomplete JCJ9 cycle")
            diff = [float(v[column])-w for v, w in zip(data, y)]
            mean = math.fsum(diff)/samples
            dc += mean*mean
            ac += math.fsum((v-mean)**2 for v in diff)/samples
            outside += tail*tail
            total += math.fsum(v*v for v in y)/samples+tail*tail
        if not math.isclose(score[field]**2, (dc+ac+outside)/total, rel_tol=1.e-10):
            raise ValueError("incomplete energy split")
        yield dict(**label, field=field, total_pct=100*score[field], dc_pct=100*math.sqrt(dc/total),
                   ac_to_96_pct=100*math.sqrt(ac/total), tail_over_96_pct=100*math.sqrt(outside/total))


def midpoint(out, middle):
    values = rows(out/"balance.csv")
    return {(name, f): [float(r[f"m{key}_mid_{col}"]) for r in values]
            for key, name in middle.items() for f, col in (("p", "p"), ("q", "q"), ("a", "area"))}


def refinement(refs, solutions):
    """Same-band changes only. RMS above 96 gives no phase for native-to-native subtraction."""
    native = {name: {key: value[0] for key, value in refs[name].items()}
              for name in ("original", *LEVELS)}
    for family, waves, target in (("native", native, solutions[SLICES[-1]]),
                                  ("balance", solutions, native["quarter"])):
        for coarser, finer in zip(list(waves), list(waves)[1:]):
            for field in fields:
                def vector(data):
                    return [u for key in target if key[1] == field for u in data[key]]
                a, b, c = map(vector, (waves[coarser], waves[finer], target))
                if not len(a) == len(b) == len(c) == 9*samples:
                    raise ValueError("incomplete midpoint data")
                delta = [x-y for x, y in zip(a, b)]
                gap = [y-z for y, z in zip(b, c)]
                def norm(v):
                    return math.sqrt(math.fsum(x*x for x in v))
                step, after, scale = norm(delta), norm(gap), norm(c)
                cosine = math.fsum(x*y for x, y in zip(delta, gap))/(step*after)
                before = norm(x-z for x, z in zip(a, c))
                if not math.isclose(before**2, step**2+after**2+2*step*after*cosine,
                                    rel_tol=1.e-10):
                    raise ValueError("inconsistent grid comparison")
                yield dict(family=family, coarser=coarser, finer=finer, field=field,
                           before_pct=100*before/scale, step_pct=100*step/scale,
                           after_pct=100*after/scale, cosine=cosine)


def replay(exe, source, check):
    drive, refs, loads = datasets(source)
    scores, sites, parts, power = [], [], [], []
    solutions = {}
    for name, bc in loads.items():
        cases = STUDY if name == "original" else (*CONTROLS, BASE)
        for n, k, h in (CONTROLS if check else cases):
            case = dict(load=name, slices=n, drive_bins=k, harmonics=h)
            with TemporaryDirectory() as tmp:
                out, mid = solve(exe, Path(tmp)/"test", drive, bc, n, k, h)
                state = check_balance(out, 9*n, 1.e-11)
                state.update(check_ports(out, 5, "rcr", state["port_drop_w"]))
                if not (state["wall_w"] == 0 and state["drag_w"] > 0 and abs(state["residual_w"]) < 1.e-9
                        and state["max_momentum_rms_pa"] < 1.e-6 and state["max_mass_rms_m3_s"] < 1.e-14):
                    raise ValueError("integral residuals")
                power.append(dict(**case, **state))
                if name == "original" and k == h == 96:
                    solutions[n] = midpoint(out, mid)
                for target in ((name, *LEVELS) if name == "original" else (name,)):
                    for model, file in MODELS.items():
                        label = dict(**case, reference=target, model=model)
                        result, local = assess(out/(file+".csv"), mid, refs[target], drive, label)
                        scores.append(result)
                        if (n, k, h) == BASE:
                            sites.extend(local)
                        if model == "balance":
                            parts.extend(split(out, mid, refs[target], result, label))
                            print(name, n, k, h, target, *(100*result[f] for f in fields), flush=True)
    return {"scores": scores, "sites": sites, "power": power, "split": parts,
            "grid": [] if check else list(refinement(refs, solutions))}


def verify(records):
    for name in ("scores", "split"):
        expected = [r for r in rows(archive/f"balance9-{name}.csv")
                    if (int(r["slices"]), int(r["drive_bins"]), int(r["harmonics"])) in CONTROLS]
        if len(records[name]) != len(expected):
            raise ValueError(f"unexpected jcj9 {name} length")
        for x, y in zip(records[name], expected):
            if x.keys() != y.keys():
                raise ValueError("unexpected jcj9 table")
            for k, v in x.items():
                if isinstance(v, float):
                    if not math.isclose(v, float(y[k]), abs_tol=1.e-9, rel_tol=2.e-8):
                        raise ValueError((x, y))
                elif str(v) != y[k]:
                    raise ValueError((k, v, y[k]))


if __name__ == "__main__":
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("solver", type=Path)
    p.add_argument("output", type=Path, nargs="?")
    p.add_argument("--refined", type=Path, help="output of reference_balance9.py")
    p.add_argument("--transfer", type=Path, help="output of reference_jcj9_tuning.py")
    p.add_argument("--check", action="store_true", help="replay one small case per set of RCRs")
    args = p.parse_args()
    if bool(args.output) == args.check or bool(args.refined) != bool(args.transfer) or (args.check and args.refined):
        p.error("provide a new directory (optionally with both native data folders) or --check")
    if args.output:
        args.output.mkdir(parents=True)
    if args.refined:
        collect(args.refined, args.transfer, args.output)
    records = replay(args.solver.resolve(), args.output if args.refined else archive, args.check)
    if args.check:
        verify(records)
    else:
        for name, data in records.items():
            dump(args.output/f"balance9-{name}.csv", data)
