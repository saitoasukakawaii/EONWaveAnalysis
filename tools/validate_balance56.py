"""ADAN56 waveform, mesh and bandwidth tests for the nonlinear periodic solver."""
import argparse
import gzip
from hashlib import sha256
import json
import math
from pathlib import Path
import sys
from tempfile import TemporaryDirectory

from adan56 import fixture, methods, read, reference, solve, write
from balance_checks import check_balance, check_ports
from validate_adan56 import evaluate, summary
from validate_graph9 import project

# The shift changes only the residual update. All final checks are unshifted.
SHIFT = .09
CONTROLS = ((1, 16, 16, 0.), (1, 16, 16, SHIFT))
MESHES = (1, 3, 9, 27)


def cases():
    yield from CONTROLS
    for n in MESHES:
        yield n, 64, 64, SHIFT
    for high in (16, 32, 48, 80, 96):
        yield 9, high, high, SHIFT
    for driven, high in ((32, 64), (32, 96), (64, 96)):
        yield 9, driven, high, SHIFT


def diagnostic(folder, count):
    state = check_balance(folder, 77*count, 1.e-9)
    if not (state["drag_w"] > 0 and state["wall_w"] == 0 and abs(state["residual_w"]) < 1.e-7
            and state["max_abs_residual_w"] < 1.e-8 and state["max_mass_rms_m3_s"] < 1.e-12
            and state["max_momentum_rms_pa"] < 1.e-4):
        raise ValueError("unexpected integrated equations")
    state.update(check_ports(folder, 31, "rcr", state["port_drop_w"]))
    return state


def checkpoint_folder(exe, root):
    """Keep runs from different binaries, Python versions, inputs or solvers apart."""
    digest = sha256(sys.version.encode())
    scripts = ("adan56", "import_adan56", "validate_balance56", "balance_checks")
    sources = [project/"tools"/(name+".py") for name in scripts]
    for path in [exe, *sources, *sorted(fixture.glob("*.csv"))]:
        digest.update(sha256(path.read_bytes()).digest())
    folder = root/digest.hexdigest()
    folder.mkdir(parents=True, exist_ok=True)
    return folder


def simulate(exe, key, checkpoints):
    n, driven, high, shift = key
    path = checkpoints/("-".join(map(str, key))+".json.gz") if checkpoints else None
    if path and path.exists():
        with gzip.open(path, "rt", encoding="utf-8") as f:
            label, saved, info = json.load(f)
        if label != list(key) or list(saved) != ["mean", "second", "third", "balance"]:
            raise ValueError(f"inconsistent checkpoint {path}")
        models = {k: {(i, field): y for i, field, y in data} for k, data in saved.items()}
        print("Resuming", key, flush=True)
        return models, info
    with TemporaryDirectory() as tmp:
        directory = Path(tmp)/"case"
        models = solve(exe, directory, n, high, True, third=True, drive_bins=driven, balance_shift=shift)
        info = diagnostic(directory/"out", n)
    if path:
        saved = {k: [(i, f, y) for (i, f), y in data.items()] for k, data in models.items()}
        # Publish a checkpoint only after all checks and the gzip footer have completed.
        with TemporaryDirectory(dir=checkpoints) as tmp:
            partial = Path(tmp)/path.name
            with gzip.open(partial, "wt", encoding="utf-8", compresslevel=2) as f:
                json.dump([key, saved, info], f, allow_nan=False)
            partial.replace(path)
    return models, info


def run(exe, dest, check, checkpoints=None):
    refs = {method: reference(method) for method in methods}
    if checkpoints:
        checkpoints = checkpoint_folder(exe, checkpoints)
    reports, sites, power, solutions = [], [], [], {}
    for key in (CONTROLS if check else cases()):
        n, driven, high, shift = key
        case = dict(slices=n, drive_bins=driven, harmonics=high, shift=shift)
        models, info = simulate(exe, key, checkpoints)
        for data in models.values():
            ref = refs[methods[0]]
            if data.keys() != ref.keys() or any(len(y) != len(ref[k]) or not all(map(math.isfinite, y))
                                                for k, y in data.items()):
                raise ValueError("invalid ADAN56 waveforms")
        power.append(dict(**case, **info))
        solutions[key] = models["balance"]
        for name, data in models.items():
            for method, ref in refs.items():
                details = list(evaluate(name, data, method, ref))
                if n == 27:
                    sites.extend(dict(**case, **r) for r in details)
                result = list(summary(details))
                reports.extend(dict(**case, **r) for r in result)
                if name == "balance" and method == "FVM":
                    print(key, info["iterations"], [r["mean_rms_pct"] for r in result], flush=True)
    # Preconditioning must not change the physical solution at a fixed band.
    a, b = (solutions[k] for k in CONTROLS)
    for field in a:
        if math.dist(a[field], b[field]) > 1.e-7*math.hypot(*a[field]):
            raise ValueError("shift changed the solution")
    if check:
        expected = [r for r in read(project/"validation"/"balance56-scores.csv")
                    if r["slices"] == "1" and r["harmonics"] == "16"]
        if len(expected) != len(reports):
            raise ValueError("expected the two controls")
        for actual, target in zip(reports, expected):
            for k, value in actual.items():
                if isinstance(value, float):
                    if not math.isclose(value, float(target[k]), abs_tol=1.e-6, rel_tol=1.e-7):
                        raise ValueError((actual, target))
                elif str(value) != target[k]:
                    raise ValueError((k, value, target[k]))
        return

    grid = []
    for (n, k, high, shift), data in solutions.items():
        if shift != SHIFT or n == 1 and high == 16:
            continue
        targets = []
        if k == high == 64 and n != 27:
            targets.append(("space", 27, k, high))
        if n == 9 and high != 96:
            if k == high:
                targets.append(("both", n, 96, 96))
            if k in (32, 64):
                targets.append(("response", n, k, 96))
        if n == 9 and k != high:
            targets.append(("drive", n, high, high))
        for axis, m, inlet, band in targets:
            ref = solutions[m, inlet, band, SHIFT]
            for r in summary(list(evaluate("balance", data, "balance", ref))):
                grid.append(dict(axis=axis, slices=n, drive_bins=k, harmonics=high,
                                 to_slices=m, to_drive_bins=inlet, to_harmonics=band,
                                 field=r["field"], mean_rms_pct=r["mean_rms_pct"],
                                 worst_rms_pct=r["worst_rms_pct"], worst_id=r["worst_id"]))
    dest.mkdir(parents=True)
    for name, data in (("scores", reports), ("sites", sites), ("power", power), ("grid", grid)):
        write(dest/("balance56-"+name+".csv"), data)


if __name__ == "__main__":
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("solver", type=Path)
    p.add_argument("output", type=Path, nargs="?")
    p.add_argument("--checkpoints", type=Path, help="save and resume verified cases in a local directory")
    p.add_argument("--check", action="store_true", help="only replay the two low-order controls")
    args = p.parse_args()
    if bool(args.output) == args.check:
        p.error("provide a new directory or --check")
    if args.check and args.checkpoints:
        p.error("--check always recomputes the controls")
    if args.output and (args.output.exists() or (args.checkpoints and
            args.output.resolve() in (args.checkpoints.resolve(), *args.checkpoints.resolve().parents))):
        p.error("use a new output directory separate from the checkpoints")
    run(args.solver.resolve(), args.output, args.check, args.checkpoints)
