"""Build independent paired-lumen observations with the nonlinear 1D solver."""
import argparse
import hashlib
import os
from pathlib import Path
import subprocess

import yaml

import paired_case as c

# Distal cell (None means absent), resistance factor, compliance factor,
# and whether to add the nonlinear orifice term to both openings.
cases = {"site12": (12, .5, 2., False), "site14": (14, 2., .5, False),
         "site16": (16, 1., 1., False), "site18": (18, 1., 2., False),
         "closed": (None, 1., 1., False), "between": (15, 1.5, .75, False),
         "orifice": (16, 1., 1., True)}
cycles = 14


def config(refinement, site, rf, cf, nonlinear):
    tears = [dict(id="entry", cell=c.cell(c.entry, refinement), R=c.entry_r)]
    if site is not None:
        tears.append(dict(id="distal", cell=c.cell(site, refinement), R=c.distal_r*rf))
    if nonlinear:
        for tear, area in zip(tears, [2.5e-5, 1.8e-5]):
            tear.update(area=area, Cd=.76)
    pair = dict(trueLumen="TL", falseLumen="FL", wall="sqrt", flapCompliance=cf*c.flap, tears=tears)
    graph = []
    for index, side in enumerate(["T", "F"]):
        v = dict(label=side+"L", sn=index*2+1, tn=index*2+2, L=c.length, M=c.cells*refinement,
                 A0=c.area[side], beta=c.beta[side], Pd=c.datum, gamma_profile=c.profile)
        if side == "T":
            v.update({"inlet": "Q", "inlet file": "drive.txt",
                      "outlet": dict(type="wk3", R1=c.rp, R2=c.rd, Cc=c.cap, Pout=c.datum)})
        else:
            v.update(inlet="wall", outlet="wall")
        graph.append(v)
    return dict(project_name="paired", outputDir="results", blood=dict(rho=c.rho, mu=c.viscosity, sigma=.5),
                solver=dict(scheme="dissection", Period=c.period, cycles=cycles, Ccfl=.42, order=2,
                            OUTPUTNSTEP=10*refinement, outputCycles=cycles-3),
                dissection=dict(pairs=[pair]), network=graph)


def simulate(exe, directory, refinement, case):
    directory.mkdir()
    data = config(refinement, *cases[case])
    (directory/"case.yaml").write_text(yaml.safe_dump(data, sort_keys=False))
    with (directory/"drive.txt").open("w") as f:
        for j in range(1025):
            t = c.period*j/1024
            print(t, c.flow(t), file=f)
    with (directory/"solver.log").open("w") as log:
        subprocess.run([exe, "-i", "case.yaml"], cwd=directory, stdout=log, stderr=subprocess.STDOUT,
                       env={**os.environ, "OMP_NUM_THREADS": "1"}, check=True)
    print(directory.name, (directory/"solver.log").read_text().splitlines()[-1], flush=True)


def run(exe, dest, refinements):
    dest.mkdir(parents=True)
    with (dest/"sources.sha256").open("w") as f:
        for path in (exe, Path(c.__file__), Path(__file__)):
            print(hashlib.sha256(path.read_bytes()).hexdigest(), path.name, file=f)
    for refinement in refinements:
        for case in cases:
            simulate(exe, dest/f"{case}-{refinement}", refinement, case)


if __name__ == "__main__":
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("solver", type=Path)
    p.add_argument("output", type=Path)
    p.add_argument("--refinements", nargs="+", type=int, default=[3, 5])
    args = p.parse_args()
    run(args.solver.resolve(), args.output, args.refinements)
