"""Local speed on 55 linear tubes and 28 outlets. Requires only Python 3."""
import csv
import math
from pathlib import Path
import subprocess
import sys
import tempfile

source = Path(__file__).resolve().parents[1]/"examples"/"alastruey2009"
methods = ["pu", "sos", "lndu", "qa", "pu_lndu_mean", "d2p", "d2p_cycle"]


def read(path):
    with path.open() as f:
        return list(csv.DictReader(f))


def match_junctions(path):
    # Keep c and daughter admittance ratios. Rescale areas top down so that
    # sum(A_child/c_child) = A_parent/c_parent at every junction.
    tubes = read(source/"arteries.csv")
    for parent in tubes:
        kids = [r for r in tubes if r["from"] == parent["to"]]
        if not kids:
            continue
        target = float(parent["area_m2"])/float(parent["c_m_s"])
        scale = target/sum(float(r["area_m2"])/float(r["c_m_s"]) for r in kids)
        for r in kids:
            r["area_m2"] = float(r["area_m2"])*scale
    with path.open("w", newline="") as f:
        writer = csv.DictWriter(f, fieldnames=tubes[0].keys())
        writer.writeheader()
        writer.writerows(tubes)


def summarize(name, rows):
    if len(rows) != 56 or len({r["id"] for r in rows}) != 56:
        raise ValueError("expected root and 55 midpoints")
    keys = {m: "c_"+m+"_m_s" for m in methods}
    common = [r for r in rows if all(r[key] for key in keys.values())]
    if not common:
        raise ValueError("no jointly resolved sites")
    for method, key in keys.items():
        valid = [r for r in rows if r[key]]
        def errors(group):
            return [float(r[key])-float(r["c_declared_m_s"]) for r in group]
        def rmse(group):
            return math.sqrt(math.fsum(e*e for e in errors(group))/len(group))
        worst = max(map(abs, errors(valid)))
        if not all(math.isfinite(e) for e in errors(valid)):
            raise ValueError("nonfinite speed")
        if method == "d2p_cycle" and name != "voigt" and (len(valid) != 56 or worst > .05):
            raise ValueError("elastic P-A consistency")
        if name == "absorbing" and method == "qa" and (len(valid) != 56 or worst > 1e-8):
            raise ValueError("expected dQ/dA = c in the reflection-free control")
        yield [name, method, len(valid), rmse(valid), worst, len(common), rmse(common)]


def validate(solver, wave, dest, *, temporary=False):
    dest.mkdir(parents=True)
    drive = dest/"inflow.csv"
    with drive.open("wb") as f:
        subprocess.run([sys.executable, source/"inflow.py"], stdout=f, check=True)
    match_junctions(dest/"junctions.csv")
    results = []
    selected = []
    for name, mu, tau in [("elastic", .004, 0), ("voigt", .004, .003),
                          ("junctions", .004, 0), ("absorbing", 0, 0)]:
        graph = dest/"junctions.csv" if name in ("junctions", "absorbing") else source/"arteries.csv"
        case = dest/name
        subprocess.run([solver, graph, source/"loads.csv", drive, case, "--resistance", "total",
                        "--area", "--rho", "1050", "--bins", "120", "--mu", str(mu),
                        "--wall-time", str(tau)], check=True)
        runs = [(name, "matched.csv" if name == "absorbing" else "full.csv", "analysis")]
        if name == "elastic":
            runs.append(("terminal_zc", "matched.csv", "control"))
        for label, signals, folder in runs:
            def analyze(out):
                subprocess.run([wave, case/"tree.csv", case/signals, out,
                                "--beat", "--rho", "1050", "--bins", "4"], check=True)
                return read(out/"local_speed.csv")
            if temporary:
                # CTest only needs the speed table. Release each large set
                # of waveform files before producing the next one.
                with tempfile.TemporaryDirectory(dir=case) as scratch:
                    speeds = analyze(Path(scratch)/folder)
            else:
                speeds = analyze(case/folder)
            results.extend(summarize(label, speeds))
            selected.extend({"case": label, **r} for r in speeds if r["id"] in ("m10", "m27"))
    with (dest/"speed-sites.csv").open("w", newline="") as f:
        writer = csv.DictWriter(f, fieldnames=selected[0].keys(), lineterminator="\n")
        writer.writeheader()
        writer.writerows(selected)
    with (dest/"speed55.csv").open("w", newline="") as f:
        writer = csv.writer(f, lineterminator="\n")
        writer.writerow(["case", "method", "resolved", "rmse_m_s", "max_abs_m_s",
                         "common_sites", "common_rmse_m_s"])
        writer.writerows(results)


if __name__ == "__main__":
    solver, wave = map(Path, sys.argv[1:3])
    if len(sys.argv) > 3:
        validate(solver, wave, Path(sys.argv[3]))
    else:
        with tempfile.TemporaryDirectory() as tmp:
            validate(solver, wave, Path(tmp)/"speed", temporary=True)
