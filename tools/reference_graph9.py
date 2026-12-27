"""Run the nonlinear jcjWK9 geometry with prescribed loads and controlled flow."""
import argparse
import csv
import hashlib
import math
import os
from pathlib import Path
import subprocess

import numpy as np
from scipy.interpolate import CubicSpline
import yaml

project = Path(__file__).resolve().parents[1]
fixture = project/"tests"/"graph9"
period, nfft = .8, 1024


def table(name):
    with (fixture/name).open() as stream:
        return {r["id"]: r for r in csv.DictReader(stream)}


def check_inputs(path):
    model = yaml.safe_load(path.read_text())
    arteries, radii, loads = map(table, ("arteries.csv", "radii.csv", "loads.csv"))
    if (model["blood"] != {"rho": 1060, "mu": .004} or len(arteries) != 9 or len(loads) != 5
            or [v["label"] for v in model["network"]] != list(arteries)):
        raise ValueError("unexpected nine-vessel input")
    for v in model["network"]:
        name = v["label"]
        a, r = arteries[name], radii[name]
        if (v["sn"] != int(a["from"]) or v["tn"] != int(a["to"]) or v["L"] != float(a["length_m"])
                or v["Rp"] != float(r["r_in_m"]) or v["Rd"] != float(r["r_out_m"])
                or v["gamma_profile"] != 9 or "E" in v or ("outletType" in v) != (name in loads)):
            raise ValueError("unexpected geometry or wall in "+name)
        if name in loads and (v["outletType"] != "wk3" or v["Cc"] != float(loads[name]["c_m3_pa"])
                              or v["R_TOT"] != float(loads[name]["r_pa_s_m3"])):
            raise ValueError("unexpected terminal in "+name)
    return model["network"]


def sample(directory, vessel, cycles):
    name = vessel["label"]
    phase = ((cycles-2)+np.arange(2*nfft)/nfft)*period
    times = None

    def field(key):
        nonlocal times
        t, x, y = np.loadtxt(directory/"results"/f"{name}_{key}.dat").T
        if (not np.allclose(x, vessel["L"]/2, rtol=0, atol=1e-9) or
                abs(t[-1]-cycles*period) > 1e-9 or abs(t[0]-phase[0]) > 1e-9 or
                (times is not None and not np.array_equal(t, times))):
            raise ValueError("misaligned native output "+name)
        times = t
        return y

    pressure, velocity, area, flow = map(field, ("P", "U", "A", "Q"))
    if np.any(area <= 0) or np.max(np.abs(area*velocity-flow)) > 1e-10:
        raise ValueError("inconsistent native Q and UA")
    result = dict(id=name, cells=vessel["M"])
    for key, y in (("p", pressure), ("q", area*velocity)):
        first, last = CubicSpline(times, y)(phase).reshape(2, -1)
        drift = np.linalg.norm(first-last)/np.linalg.norm(last)
        if not drift < 1e-4:
            raise ValueError(f"{name} {key} beat drift {drift}")
        result[key+"_drift"] = drift
        spectrum = np.fft.rfft(last)/nfft
        result[key+"0"] = spectrum[0].real
        for h in (1, 3, 7):
            result[f"{key}{h}_re"], result[f"{key}{h}_im"] = spectrum[h].real, spectrum[h].imag
        # Save all remaining harmonics' energy to compare full waveforms,
        # including nonlinear distortion outside the imposed input band.
        spectrum[[0, 1, 3, 7]] = 0
        result[key+"_rest_rms"] = np.linalg.norm(np.fft.irfft(spectrum))*math.sqrt(nfft)
    return result


def simulate(solver, vessels, root, model, factor, dx):
    directory = root/f"{model}-{factor}-{dx}"
    directory.mkdir()
    network = []
    for original in vessels:
        v = {k: original[k] for k in ("label", "L", "Rp", "Rd", "sn", "tn", "gamma_profile")}
        # Omitting E selects the native exponential radius and Olufsen stiffness.
        v.update(M=math.ceil(v["L"]/dx) | 1, Pd=0., Pext=0., wellBalancedArtery=True,
                 ff1=1.99925e6, ff2=-2252.67, ff3=86525.1, reconstruction="mc", outputIndex=[.5])
        if "inlet" in original:
            v.update({"inlet": "Q", "inlet file": "drive.txt"})
        if "outletType" in original:
            v.update(outletType="wk3", R_TOT=original["R_TOT"], Cc=original["Cc"],
                     Pout=0., wk3_integration="exponential_mean")
        network.append(v)
    cycles = 32 if model == "womersley" else 20
    settings = dict(Ccfl=.5, cycles=cycles, Period=period, outputCycles=cycles-2, OUTPUTNSTEP=1)
    if model == "womersley":
        settings.update(momentum_profile="womersley", wall_friction="womersley")
    config = dict(project_name="taper9", write_results=["A", "P", "Q", "U"],
                  blood=dict(rho=1060., mu=.004, sigma=.5), solver=settings, network=network)
    (directory/"network.yaml").write_text(yaml.safe_dump(config, sort_keys=False))
    with (directory/"drive.txt").open("w") as f:
        for j in range(4097):
            x = 2*math.pi*j/4096
            q = factor*1.e-6*(12-8*math.cos(x)-3*math.cos(3*x)-math.cos(7*x))
            print(period*j/4096, q, file=f)
    with (directory/"solver.log").open("w") as log:
        subprocess.run([solver, "-i", "network.yaml"], cwd=directory, stdout=log, stderr=subprocess.STDOUT,
                       env={**os.environ, "OMP_NUM_THREADS": "1"}, check=True)
    rows = [dict(profile=model, factor=factor, dx_m=dx, cycles=cycles, **sample(directory, v, cycles))
            for v in network]
    print(directory.name, "max drift", max(max(r["p_drift"], r["q_drift"]) for r in rows), flush=True)
    return rows


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("solver", type=Path)
    parser.add_argument("output", type=Path)
    parser.add_argument("--input", type=Path,
                        default=project.parent/"EONCardio1D"/"input"/"jcjWK9"/"jcjWK9.yaml")
    args = parser.parse_args()
    vessels = check_inputs(args.input)
    args.output.mkdir(parents=True)
    with (args.output/"sources.sha256").open("w") as stream:
        for path in (args.solver, args.input):
            print(hashlib.sha256(path.read_bytes()).hexdigest(), path.name, file=stream)
    writer = None
    with (args.output/"native9.csv").open("w", newline="") as stream:
        for dx in (.003, .0015, .00075):
            for model in ("9", "womersley"):
                for factor in (.1, 1., 4.):
                    rows = simulate(args.solver.resolve(), vessels, args.output, model, factor, dx)
                    if writer is None:
                        writer = csv.DictWriter(stream, fieldnames=rows[0], lineterminator="\n")
                        writer.writeheader()
                    writer.writerows(rows)
                    stream.flush()


if __name__ == "__main__":
    main()
