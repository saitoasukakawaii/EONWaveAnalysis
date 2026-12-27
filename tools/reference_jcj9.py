"""Reproduce the archived jcjWK9 load case and its native grid and beat checks."""
import argparse
import copy
import hashlib
import math
import os
from pathlib import Path
import shutil
import subprocess

import numpy as np
from scipy.interpolate import CubicSpline
import yaml

from reference_graph9 import check_inputs
from validate_graph9 import dump, project, rho, speed

cycles, samples, bins = 68, 1024, 96
config, drive, tuned, log = "jcjWK9.yaml", "jcjWK_inlet.dat", "jcjWK9_new.yaml", "tuneWK.log"
fields = "pqa"


def inputs(source, dest, exe):
    raw = check_inputs(source/config)
    model = yaml.safe_load((source/tuned).read_text())
    if (model["blood"] != {"rho": rho, "mu": .004} or model["solver"]["cycles"] != 10
            or float(model["solver"]["dt"]) != 5e-5 or "tuneWindKessel" in model):
        raise ValueError("unexpected archived case")
    loads = []
    for a, b in zip(raw, model["network"], strict=True):
        if (any(a[k] != b[k] for k in ("sn", "tn", "label", "L", "Rp", "Rd", "gamma_profile"))
                or b["Pext"] != 7332.71 or b["dx"] != .001 or b.get("Pd", 0) or b.get("Pout", 0)
                or a.get("outletType") != b.get("outletType") or "E" in b):
            raise ValueError("geometry, wall or boundary mismatch")
        if "outletType" in b:
            loads.append(dict(id=b["label"], rp_pa_s_m3=b["R1"], rd_pa_s_m3=b["R2"],
                              c_m3_pa=b["Cc"], target_fraction=a["flowPercent"]))
    # Check the archived load file against the *archived* trace, without retuning.
    last = np.loadtxt(source/log, skiprows=1)[-1]
    if (len(loads) != 5 or last[0] != 238 or max(last[-2:]) >= 1e-4
            or not math.isclose(math.fsum(r["target_fraction"] for r in loads), 1)
            or any(not math.isclose((r["rp_pa_s_m3"]+r["rd_pa_s_m3"])*r["target_fraction"],
                                    last[1], rel_tol=1e-12) for r in loads)
            or np.ptp([r["rd_pa_s_m3"]*r["c_m3_pa"] for r in loads]) > 1e-12):
        raise ValueError("inconsistent archived Windkessels")
    dump(dest/"jcj9-loads.csv", loads)
    t, q = np.loadtxt(source/drive).T
    if (not np.array_equal(t, np.arange(16385)/16384) or not np.isfinite(q).all()
            or abs(q[-1]-q[0]) > 1e-18 or model["network"][0]["inlet file"] != drive):
        raise ValueError("unexpected inlet sampling")
    spectrum = np.fft.rfft(q[:-1])/(len(t)-1)
    dump(dest/"jcj9-drive.csv", [dict(h=h, q_re=z.real, q_im=z.imag)
                               for h, z in enumerate(spectrum[:bins+1])])
    with (dest/"jcj9-sources.sha256").open("w") as f:
        for path in [exe, *(source/s for s in (config, tuned, drive, log))]:
            print(hashlib.sha256(path.read_bytes()).hexdigest(), path.name, file=f)
    return model


def solve(exe, source, folder, original, dx=None):
    data = copy.deepcopy(original)
    data["write_results"] = ["P", "Q", "A", "U"]
    control = data["solver"]
    control.update(cycles=cycles, output_precision="roundtrip")
    if dx is None:
        # Keep the original dt, spatial discretisation and time integration.
        control.update(outputCycles=0, OUTPUTNSTEP=20)
        for v in data["network"]:
            v["outputIndex"] = [.4999999, .5]  # adjacent centres on even meshes
    else:
        control.pop("dt")
        control.update(Ccfl=.5, outputCycles=cycles-2, OUTPUTNSTEP=1)
        for v in data["network"]:
            v.pop("dx")
            v.update(M=math.ceil(v["L"]/dx) | 1, reconstruction="mc", wellBalancedArtery=True,
                     outputIndex=[.5])
            if "R1" in v:
                v.update(wk3_integration="exponential_mean")
    folder.mkdir()
    shutil.copyfile(source/drive, folder/drive)
    (folder/"network.yaml").write_text(yaml.safe_dump(data, sort_keys=False))
    with (folder/"run.log").open("w") as out:
        subprocess.run([exe, "-i", "network.yaml"], cwd=folder, stdout=out,
                       stderr=subprocess.STDOUT, env={**os.environ, "OMP_NUM_THREADS": "1"},
                       check=True)
    return data["network"]


def read(folder, v):
    """Check P(A) and Q=AU at the actual cell centres before midpoint interpolation."""
    values = []
    n = v.get("M") or math.ceil(v["L"]/v["dx"]-1e-12)
    expected = (np.unique([(n-1)//2, n//2])+.5)*(v["L"]/n)
    for key in "PQAU":
        t, x, y = np.loadtxt(folder/"results"/(v["label"]+"_"+key+".dat")).T
        tt, xx, yy = (a.reshape(-1, len(expected)) for a in (t, x, y))
        if (not np.isfinite(yy).all() or not np.allclose(xx, expected, atol=1e-14, rtol=0)
                or not np.all(tt == tt[:, :1]) or np.any(np.diff(tt[:, 0]) <= 0)
                or (values and not np.array_equal(tt[:, 0], time))):
            raise ValueError("misaligned native sample in "+v["label"])
        time = tt[:, 0]
        values.append(yy)
    p, q, a, u = values
    r = v["Rp"]*(v["Rd"]/v["Rp"])**(expected/v["L"])
    modulus = 2*rho*np.square([speed(x) for x in r])
    if (np.any(a <= 0) or np.max(abs(a*u-q)) > 1e-17
            or np.max(abs(v["Pext"]+modulus*(np.sqrt(a/(np.pi*r*r))-1)-p)) > 1e-7):
        raise ValueError("inconsistent native fields in "+v["label"])
    return time, np.mean(values[:3], axis=2)

def errors(y, ref):
    result = {}
    for ac in (False, True):
        def centered(x):
            return x-x.mean(axis=-1, keepdims=True) if ac else x
        a, b = centered(y), centered(ref)
        norm = lambda x: np.linalg.norm(x, axis=(0, 2))
        result.update(zip((key+("_ac" if ac else "") for key in fields), norm(a-b)/norm(b)))
    return result


def inspect(folder, network, dest, historical):
    values, beats = [], []
    phase = cycles-2+np.arange(2*samples)/samples
    for v in network:
        t, y = read(folder, v)
        if historical:
            if not np.allclose(t, np.arange(1, cycles*1000+1)/1000, atol=1e-10, rtol=0):
                raise ValueError("expected 1 ms sampling")
            beats.append(y.reshape(3, cycles, 1000))
        elif (abs(t[0]-phase[0]) > 1e-10 or abs(t[-1]-cycles) > 1e-10
              or np.diff(t).max() > .0004):
            raise ValueError("incomplete native record")
        values.append(CubicSpline(t, y, axis=1, extrapolate=False)(phase))
    if historical:
        stack = np.stack(beats).transpose(2, 0, 1, 3)
        records = []
        for i, beat in enumerate(stack):
            p = beat[0, 0]
            row = dict(beat=i+1, ascending_mean_pa=p.mean(), ascending_min_pa=p.min(),
                       ascending_max_pa=p.max())
            for tag, ref in (("previous", stack[i-1]), ("last", stack[-1])):
                row.update({tag+"_"+k: val if i or tag == "last" else ""
                            for k, val in errors(beat, ref).items()})
            records.append(row)
        dump(dest/"jcj9-beats.csv", records)
    first, last = np.split(np.stack(values), 2, axis=-1)
    drift = np.linalg.norm(last-first, axis=2)/np.linalg.norm(last, axis=2)
    if not np.max(drift) < 1e-6:
        raise ValueError("excessive native beat drift")
    stats = dict(case=folder.name, cells=sum(v.get("M") or math.ceil(v["L"]/v["dx"]-1e-12)
                                             for v in network),
                 max_beat_drift=drift.max())
    print(stats, flush=True)
    return stats, last


def spectra(dest, network, result):
    records, tail = [], []
    for v, values in zip(network, result, strict=True):
        z = np.fft.rfft(values)/samples
        for h in range(bins+1):
            row = dict(id=v["label"], h=h)
            for key, x in zip(fields, z[:, h]):
                row[key+"_re"], row[key+"_im"] = x.real, x.imag
            records.append(row)
        z[:, :bins+1] = 0
        rms = np.linalg.norm(np.fft.irfft(z), axis=1)*math.sqrt(samples)
        tail.append(dict(id=v["label"], p_rms_pa=rms[0], q_rms_m3_s=rms[1], a_rms_m2=rms[2]))
    dump(dest/"jcj9-native.csv", records)
    dump(dest/"jcj9-tail.csv", tail)


def main():
    ap = argparse.ArgumentParser(description=__doc__)
    ap.add_argument("solver", type=Path)
    ap.add_argument("output", type=Path)
    ap.add_argument("--input", type=Path, default=project.parent/"EONCardio1D"/"input"/"jcjWK9")
    args = ap.parse_args()
    dest = args.output
    dest.mkdir(parents=True)
    exe = args.solver.resolve()
    model = inputs(args.input, dest, exe)
    runs = []
    for tag, dx in (("archive", None), ("3mm", .003), ("1.5mm", .0015), ("0.75mm", .00075)):
        folder = dest/tag
        network = solve(exe, args.input, folder, model, dx)
        runs.append(inspect(folder, network, dest, dx is None))
    ref = runs[-1][1]
    spectra(dest, network, ref)
    dump(dest/"jcj9-grid.csv", [dict(**info, **errors(y, ref)) for info, y in runs])


if __name__ == "__main__":
    main()
