"""B2–B4 against 1D and 3D author files, with independent mesh and bandwidth checks."""
import argparse
import math
from pathlib import Path
from tempfile import TemporaryDirectory

from balance_checks import check_balance
import validate_elastic as e
from validate_graph9 import dump, project, rows


def run(exe, quick):
    scores, grids, controls = [], [], []
    for b in (2, 3, 4):
        ref, raw = e.measurements(b), e.measurements(b, raw=True)
        _, k = e.input_wave(b)
        waveforms = {}
        for n, factor in ([(9, 2)] if quick else [(9, 2), (27, 1), (27, 2), (27, 3)]):
            case = dict(drive_bins=k, harmonics=factor*k)
            with TemporaryDirectory() as temp:
                folder = Path(temp)/"tree"
                results = list(e.solve(exe, folder, b, n, "balance", factor))
                checks = check_balance(folder/"out", n*len(e.geometry[b]), 1.e-11)
            if not (checks["max_mass_rms_m3_s"] < 1.e-13 and checks["max_momentum_rms_pa"] < 1.e-5
                    and checks["wall_w"] == 0 and abs(checks["residual_w"]) < 1.e-8):
                raise ValueError("integrated equations")
            for name, data, jump in results:
                if name == "balance":
                    waveforms[n, factor] = data
                    controls.append(dict(benchmark=b, slices=n, **case, **checks,
                                         max_flow_error_m3_s=jump.get("max_flow_error_m3_s", ""),
                                         max_pressure_error_pa=jump.get("max_pressure_error_pa", ""),
                                         peak_static_jump_pa=jump.get("peak_static_jump_pa", "")))
                if factor != 2:
                    continue
                for (site, field), values in data.items():
                    for method in ("FVM", "3D", "3D_raw") if b != 4 else ("FVM", "3D"):
                        baseline = raw["3D", site, field] if method == "3D_raw" else ref[method, site, field]
                        score = e.evaluate(b, values, baseline, site, field, name, method, n)
                        if not all(math.isfinite(x) for x in score.values() if isinstance(x, float)):
                            raise ValueError("nonfinite elastic score")
                        scores.append(dict(**case, **score))
        if not quick:
            for a, c in (((9, 2), (27, 2)), ((27, 1), (27, 2)), ((27, 2), (27, 3))):
                for (site, field), values in waveforms[a].items():
                    target = waveforms[c][site, field]
                    change = e.evaluate(b, values, target, site, field, "balance", "balance", a[0])
                    grids.append(dict(benchmark=b, site=site, field=field, drive_bins=k, slices=a[0],
                                      harmonics=k*a[1], to_slices=c[0], to_harmonics=k*c[1],
                                      rms_pct=change["rms_pct"], ac_l2_pct=change["ac_l2_pct"]))
    if quick:
        expected = [r for r in rows(project/"validation"/"balance-elastic.csv") if r["slices"] == "9"]
        if len(expected) != len(scores) or len(expected) != 168:
            raise ValueError("missing 1D or 3D comparison")
        for x, y in zip(scores, expected):
            for key, value in x.items():
                if isinstance(value, float):
                    if not math.isclose(value, float(y[key]), abs_tol=1.e-7, rel_tol=1.e-8):
                        raise ValueError((x, y))
                elif str(value) != y[key]:
                    raise ValueError((key, value, y[key]))
    return scores, grids, controls


if __name__ == "__main__":
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("solver", type=Path)
    p.add_argument("output", type=Path, nargs="?")
    p.add_argument("--check", action="store_true")
    args = p.parse_args()
    if bool(args.output) == args.check:
        p.error("provide a new directory or --check")
    records, changes, budgets = run(args.solver.resolve(), args.check)
    if args.output:
        args.output.mkdir(parents=True)
        dump(args.output/"balance-elastic.csv", records)
        dump(args.output/"balance-elastic-grid.csv", changes)
        dump(args.output/"balance-elastic-power.csv", budgets)
