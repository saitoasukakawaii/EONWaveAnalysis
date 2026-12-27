"""Resolve each opening at a paired branch node instead of a cell source."""
import argparse
import hashlib
import os
from pathlib import Path
import subprocess

import yaml

import paired_case as c
from reference_paired import cases, config


def nodal(refinement, case):
    if refinement < 2 or refinement % 2:
        raise ValueError("an even refinement is required for cell centers to become faces")
    data = config(1, *cases[case])
    data["solver"]["OUTPUTNSTEP"] = 5*refinement
    for vessel in data["network"]:
        vessel["M"] = c.cells*refinement
    dissection = data["dissection"]
    pair = dissection["pairs"][0]
    pair["taps"] = []
    dissection["nodeTears"] = []
    for j, tear in enumerate(pair.pop("tears")):
        endpoints = dict(trueNode=100+j, falseNode=200+j)
        index = tear.pop("cell")
        pair["taps"].append(dict(face=refinement*index+refinement//2, **endpoints))
        dissection["nodeTears"].append({**endpoints, **tear})
    return data


def simulate(exe, directory, refinement, case, factor):
    directory.mkdir()
    data = nodal(refinement, case) if refinement % 2 == 0 else config(refinement, *cases[case])
    (directory/"case.yaml").write_text(yaml.safe_dump(data, sort_keys=False))
    with (directory/"drive.txt").open("w") as stream:
        for j in range(1025):
            t = c.period*j/1024
            print(t, factor*c.flow(t), file=stream)
    with (directory/"solver.log").open("w") as stream:
        subprocess.run([exe, "-i", "case.yaml"], cwd=directory, stdout=stream, stderr=subprocess.STDOUT,
                       env={**os.environ, "OMP_NUM_THREADS": "1"}, check=True)
    print(directory.name, (directory/"solver.log").read_text().splitlines()[-1], flush=True)


def run(exe, dest):
    dest.mkdir(parents=True)
    with (dest/"sources.sha256").open("w") as f:
        for path in (exe, Path(c.__file__), Path(__file__).with_name("reference_paired.py"), Path(__file__)):
            print(hashlib.sha256(path.read_bytes()).hexdigest(), path.name, file=f)
    # Compare static pressure and total-head coupling at low amplitude.
    # Repeat one full-amplitude cell run with the node-capable executable.
    for n in (2, 3, 4, 5):
        simulate(exe, dest/f"small-{n}", n, "site16", .01)
    simulate(exe, dest/"repeat-3", 3, "site16", 1.)
    for n in (2, 4):
        for case in cases:
            simulate(exe, dest/f"{case}-{n}", n, case, 1.)


if __name__ == "__main__":
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("solver", type=Path)
    p.add_argument("output", type=Path)
    args = p.parse_args()
    run(args.solver.resolve(), args.output)
