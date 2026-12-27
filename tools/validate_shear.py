"""Replay signed mid-tube shear or regenerate the inputs with EONCardio1D."""
import argparse
import csv
import hashlib
import math
from pathlib import Path
import shutil
import subprocess
import tempfile

project = Path(__file__).resolve().parents[1]
fixture = project/"examples"/"womersley"
period, count = .32, 1024


def read(path):
    with path.open() as stream:
        return list(csv.DictReader(stream))


def simulate(solver, inputs, directory, cells):
    import numpy as np
    from scipy.interpolate import CubicSpline
    import yaml

    original = yaml.safe_load((inputs/"tube.yaml").read_text())
    segment, = original["network"]
    if (original["solver"]["Period"] != period or original["blood"]["rho"] != 1060
            or original["blood"]["mu"] != .004 or segment["R0"] != .004
            or original["solver"]["wall_friction"] != "womersley"):
        raise ValueError("expected the EONCardio1D Womersley tube case")
    segment["M"] = cells
    original["write_results"] = ["P", "U", "A", "Q", "WSS"]
    (directory/"tube.yaml").write_text(yaml.safe_dump(original, sort_keys=False))
    shutil.copyfile(inputs/"velocity.txt", directory/"velocity.txt")
    with (directory/"solver.log").open("w") as log:
        subprocess.run([solver, "-i", "tube.yaml"], cwd=directory, stdout=log,
                       stderr=subprocess.STDOUT, check=True)
    times = np.arange(count)*period/count

    def interpolate(field):
        t, x, y = np.loadtxt(directory/"results"/f"tube_{field}.dat").T
        if (not np.allclose(x, .08, rtol=0, atol=1e-9) or abs(t[-1]-t[0]-period) > 1e-9
                or abs(y[-1]-y[0]) > 1e-5*np.max(abs(y))):
            raise ValueError(f"non-periodic or displaced {field} data")
        t -= t[0]
        t[-1] = period
        y[0] = y[-1] = (y[0]+y[-1])/2
        return CubicSpline(t, y, bc_type="periodic")(times)

    p, u, a, q, reference = map(interpolate, ("P", "U", "A", "Q", "WSS"))
    # U carries more significant figures than Q in the native text writer.
    if np.max(abs(a*u-q)) > 2e-10:
        raise ValueError("inconsistent native area, velocity and flow")
    path = directory/"tube.csv"
    with path.open("w", newline="") as stream:
        writer = csv.writer(stream, lineterminator="\n")
        writer.writerow(["t", "tube_mid_p", "tube_mid_q", "tube_mid_area", "native_wss_pa"])
        writer.writerows(zip(times, p, a*u, a, reference))
    return path


def compare(exe, path, directory, cells, bins):
    out = directory/f"bins{bins}"
    subprocess.run([exe, fixture/"tree.csv", path, out, "--rho", "1060", "--wss", ".004",
                    "--bins", str(bins)], check=True, stdout=subprocess.DEVNULL)
    inputs, shear = read(path), read(out/"shear.csv")
    site, = read(out/"shear_sites.csv")
    if len(inputs) != count or len(shear) != count or int(site["harmonics"]) != bins:
        raise ValueError("incomplete reconstruction")
    for expected, row in zip(inputs, shear):
        if abs(float(expected["t"])-float(row["phase_s"])) > 1e-12:
            raise ValueError("time grid changed")
    native = [float(r["native_wss_pa"]) for r in inputs]
    velocity = [float(r["tube_mid_q"])/float(r["tube_mid_area"]) for r in inputs]
    wss = [float(r["womersley_pa"]) for r in shear]
    steady = [float(r["poiseuille_pa"]) for r in shear]
    energy = math.fsum(x*x for x in native)

    def error(values):
        return math.sqrt(math.fsum((a-b)**2 for a, b in zip(values, native))/energy)

    def opposite(a, b):
        return sum(x*y < 0 for x, y in zip(a, b))/count

    result = dict(cells=cells, bins=bins, u_l2=float(site["u_relative_l2_error"]),
                  wss_l2=error(wss), poiseuille_l2=error(steady),
                  native_tawss_pa=math.fsum(map(abs, native))/count,
                  tawss_pa=float(site["tawss_pa"]), poiseuille_tawss_pa=float(site["poiseuille_tawss_pa"]),
                  native_opposite_fraction=opposite(velocity, native),
                  opposite_fraction=opposite(velocity, wss), sign_error=opposite(native, wss))
    if not all(map(math.isfinite, result.values())):
        raise ValueError("nonfinite validation result")
    if bins == 256 and not (result["wss_l2"] < .002 and result["native_opposite_fraction"] > 0
                            and result["sign_error"] < .005):
        raise ValueError(f"unexpected native shear response {result}")
    return result


def validate(exe, dest, solver, inputs):
    dest.mkdir(parents=True)
    results = []
    if solver:
        solver = solver.resolve()
        with (dest/"sources.sha256").open("w") as stream:
            for path in (solver, inputs/"tube.yaml", inputs/"velocity.txt"):
                print(hashlib.sha256(path.read_bytes()).hexdigest(), path.name, file=stream)
    for cells in ((21, 41, 81) if solver else (41,)):
        folder = dest/str(cells)
        folder.mkdir()
        path = simulate(solver, inputs, folder, cells) if solver else fixture/"tube41.csv"
        for bins in (2, 16, 64, 256):
            results.append(compare(exe, path, folder, cells, bins))
        print(cells, "cells, 256 bins, relative WSS error", results[-1]["wss_l2"])
    with (dest/"summary.csv").open("w", newline="") as stream:
        writer = csv.DictWriter(stream, fieldnames=results[0], lineterminator="\n")
        writer.writeheader()
        writer.writerows(results)


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("wave", type=Path)
    parser.add_argument("dest", type=Path, nargs="?")
    parser.add_argument("--solver", type=Path, help="HREATS-TFBLAB with Womersley wall support")
    parser.add_argument("--inputs", type=Path, default=project.parent/"EONCardio1D"/"input"/"womersley")
    args = parser.parse_args()
    if args.dest:
        validate(args.wave, args.dest, args.solver, args.inputs)
    else:
        with tempfile.TemporaryDirectory() as tmp:
            validate(args.wave, Path(tmp)/"check", args.solver, args.inputs)
