"""Additional paired node tests, kept separate from the original design cases."""
import argparse
import hashlib
import os
from pathlib import Path
import subprocess

import yaml

import paired_case as c
from reference_openings import nodal
from profile_paired import extra
from sample_paired import sample, write

# Position in mm, factors of distal resistance and flap compliance, use
# quadratic orifices, Cd if present, factor of downstream resistance.
# No sensor lies at the entry or exit. The last two cases test an
# unmodelled load change with two different opening laws.
challenges = (
    (144, .75, 1.50, False, None, 1.),
    (156, 1.50, .75, True, .76, 1.),
    (168, 1.25, .50, False, None, 1.),
    (174, .75, 1.50, True, .68, 1.),
    (186, 1., 1.50, False, None, 1.),
    (192, 1.50, 1.25, True, .76, 1.),
    (198, .75, .75, False, None, 1.),
    (204, 1.75, 1.50, True, .84, 1.),
    (216, 1.25, .75, True, .76, 1.),
    (228, .75, 1.25, False, None, 1.),
    (174, 1., 1., False, None, 1.08),
    (198, 1., 1., True, .76, .92),
)
refinement = 4


def run(exe, dest):
    dest.mkdir(parents=True)
    with (dest/"sources.sha256").open("w") as stream:
        for path in [exe, *(Path(__file__).with_name(name+".py") for name in
                           ("paired_case", "reference_paired", "reference_openings",
                            "reference_challenge", "sample_paired"))]:
            print(hashlib.sha256(path.read_bytes()).hexdigest(), path.name, file=stream)
    fields, truth, audit = [], [], []
    for i, (x, rf, cf, nonlinear, cd, load) in enumerate(challenges):
        name = f"trial{i+1:02d}"
        folder = dest/name
        folder.mkdir()
        case = nodal(refinement, "orifice" if nonlinear else "site16")
        section = case["dissection"]
        pair = section["pairs"][0]
        pair["flapCompliance"] *= cf
        face = x*.001*refinement*c.cells/c.length
        if abs(face-round(face)) > 1.e-10:
            raise ValueError("location must be a native node")
        pair["taps"][1]["face"] = round(face)
        section["nodeTears"][1]["R"] *= rf
        if nonlinear:
            for opening in section["nodeTears"]:
                opening["Cd"] = cd
        case["network"][0]["outlet"]["R2"] *= load
        (folder/"case.yaml").write_text(yaml.safe_dump(case, sort_keys=False))
        with (folder/"drive.txt").open("w") as stream:
            for j in range(1025):
                t = c.period*j/1024
                print(t, c.flow(t), file=stream)
        with (folder/"solver.log").open("w") as stream:
            subprocess.run([exe, "-i", "case.yaml"], cwd=folder, stdout=stream, stderr=subprocess.STDOUT,
                           env={**os.environ, "OMP_NUM_THREADS": "1"}, check=True)
        samples, info = sample(folder/"results", refinement, name, extra, x*.001)
        fields.extend(samples)
        audit.append(info)
        truth.append(dict(case=name, position_mm=x, resistance_factor=rf, compliance_factor=cf,
                          orifice=nonlinear, cd=cd, rd_factor=load))
    write(dest/"observations.csv", fields)
    write(dest/"truth.csv", truth)
    write(dest/"native-volumes.csv", audit)


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("solver", type=Path)
    parser.add_argument("output", type=Path)
    args = parser.parse_args()
    run(args.solver.resolve(), args.output)
