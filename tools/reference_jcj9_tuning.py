"""Cold-start and transfer checks for the two-parameter, five-outlet jcjWK9 calibration."""
import argparse
import csv
import math
import os
from pathlib import Path
import shutil
import subprocess

import yaml

from reference_jcj9 import config, drive, dump, inputs, inspect, project, rho, solve, spectra, speed, tuned
from validate_jcj9 import assess, mesh, reference, rows, samples


def calibrate(solver, source, folder, balanced):
    folder.mkdir()
    data = yaml.safe_load((source/config).read_text())
    target = data["tuneWindKessel"]
    target.update(update="broyden", maxCycles=140, maxIter=50, coldMinCycles=64, reportLoads=True,
                  warmStart="inlet_shift", periodicTol=1e-6)
    data["solver"]["dt"] = .00025
    if balanced:
        data["solver"].update(Ccfl=.5, dt=.000125)
        for v in data["network"]:
            v.pop("dx")
            v.update(M=math.ceil(v["L"]/.003) | 1, reconstruction="mc", wellBalancedArtery=True)
            if "outletType" in v:
                v["wk3_integration"] = "exponential_mean"
    (folder/config).write_text(yaml.safe_dump(data, sort_keys=False))
    shutil.copyfile(source/drive, folder/drive)
    with (folder/"run.log").open("w") as log:
        subprocess.run([solver, "-i", config], cwd=folder, stdout=log, stderr=subprocess.STDOUT,
                       env={**os.environ, "OMP_NUM_THREADS": "1"}, check=True)
    result = yaml.safe_load((folder/tuned).read_text())
    with (folder/"tuneWK.log").open() as f:
        next(f)
        attempts = list(csv.DictReader(f, delimiter="\t"))
    with (folder/"tuneWK_validation.log").open() as f:
        cold = list(csv.DictReader(f, delimiter="\t"))[-1]
    audit = [r for r in rows(folder/"tuneWK_loads.csv") if r["stage"] == "cold" and r["cycle"] == cold["cycle"]]
    pd, ps = float(cold["Pd"]), float(cold["Ps"])
    ep = abs(pd/target["Pd"]-1)
    ew = abs((ps-pd)/(target["Ps"]-target["Pd"])-1)
    if (len(audit) != 5 or not max(ep, ew) < target["tolerance"]
            or int(cold["cycle"]) != result["solver"]["cycles"]
            or not float(cold["drift"]) < target["periodicTol"]):
        raise ValueError("failed native cold-start check")
    last = attempts[-1]
    rt, cp = float(last["RT"]), float(last["Cp"])
    loads = []
    for v, fitted in zip(data["network"], result["network"], strict=True):
        if v["label"] != fitted["label"]:
            raise ValueError("reordered fitted network")
        if "outletType" not in v:
            continue
        # Characteristic impedance at the prescribed diastolic pressure,
        # using the area and celerity at the same state (Xiao et al., sec. 2.5).
        r = v["Rd"]
        c = speed(r)
        dilation = 1+(target["Pd"]-v["Pext"])/(2*rho*c*c)
        rp = rho*c/(math.pi*r*r*dilation**1.5)
        rd = rt/v["flowPercent"]-rp
        for k, value in (("R1", rp), ("R2", rd), ("Cc", cp*rt/rd)):
            if not math.isclose(fitted[k], value, rel_tol=1e-12):
                raise ValueError(f"{v['label']} {k} does not reproduce fitted parameters")
        loads.append(dict(id=v["label"], rp_pa_s_m3=fitted["R1"], rd_pa_s_m3=fitted["R2"],
                          c_m3_pa=fitted["Cc"], target_fraction=v["flowPercent"]))
    info = dict(case=folder.name, dt_s=data["solver"]["dt"], evaluations=len(attempts),
                cold_beats=int(cold["cycle"]), inlet_min_pa=pd, inlet_max_pa=ps, pd_relative=ep,
                pulse_relative=ew, drift=float(cold["drift"]), rt=rt, cp=cp, tau_s=rt*cp,
                load_residual=max(abs(float(r["residual"])) for r in audit))
    if not info["load_residual"] < 1e-7:
        raise ValueError("unsettled terminal load")
    print(info, flush=True)
    return info, loads


def transfer(exe, source, folder):
    """Freeze R1, R2 and C before changing the mesh, time step and solver."""
    model = yaml.safe_load((source/tuned).read_text())
    loads = {r["id"]: r for r in rows(folder/"jcj9-loads.csv")}
    for v in model["network"]:
        if "outletType" in v:
            r = loads[v["label"]]
            v.update(R1=float(r["rp_pa_s_m3"]), R2=float(r["rd_pa_s_m3"]), Cc=float(r["c_m3_pa"]))
    fine = folder/"fine"
    network = solve(exe, source, fine, model, .00075)
    stats, values = inspect(fine, network, folder, False)
    spectra(folder, network, values)
    return stats


def compare(periodic, folder, tau):
    loads, q, ref = reference(folder, tau)
    n, h = 129, 96
    d = folder/"periodic"
    middle = mesh(d, n, loads)
    dump(d/"inflow.csv", [dict(t=j/samples, q_m3_s=x) for j, x in enumerate(q)])
    dump(d/"sites.csv", [dict(id=s) for s in middle])
    out = d/"out"
    subprocess.run([periodic, d/"segments.csv", d/"loads.csv", d/"inflow.csv", out, "--sites",
                    d/"sites.csv", "--area", "--resistance", "explicit", "--rho", str(rho),
                    "--mu", ".004", "--profile", "9", "--bins", str(h), "--mean-wall", "7332.71",
                    "--third-order"], check=True, stdout=subprocess.DEVNULL)
    for mode, file in (("mean", "full.csv"), ("quadratic", "second_order.csv"), ("cubic", "third_order.csv")):
        metrics, _ = assess(out/file, middle, ref, q, dict(case=folder.name, model=mode))
        yield metrics


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("solver", type=Path)
    parser.add_argument("periodic", type=Path)
    parser.add_argument("output", type=Path)
    parser.add_argument("--input", type=Path, default=project.parent/"EONCardio1D"/"input"/"jcjWK9")
    args = parser.parse_args()
    d, source, solver = args.output, args.input, args.solver.resolve()
    d.mkdir(parents=True)
    inputs(source, d, solver)
    (d/"jcj9-sources.sha256").rename(d/"jcj9-tuning.sha256")
    cases, loads, errors = [], [], []
    for name in ("fixed", "balanced"):
        folder = d/name
        info, fitted = calibrate(solver, source, folder, name == "balanced")
        dump(folder/"jcj9-loads.csv", fitted)
        shutil.copyfile(d/"jcj9-drive.csv", folder/"jcj9-drive.csv")
        loads.extend(dict(case=name, **r) for r in fitted)
        fine = transfer(solver, source, folder)
        cases.append(dict(**info, transfer_drift=fine["max_beat_drift"]))
        errors.extend(compare(args.periodic.resolve(), folder, info["tau_s"]))
    dump(d/"jcj9-tuning.csv", cases)
    dump(d/"jcj9-tuned-loads.csv", loads)
    dump(d/"jcj9-transfer.csv", errors)


if __name__ == "__main__":
    main()
