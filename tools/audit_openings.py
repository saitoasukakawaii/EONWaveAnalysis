"""Compare infinitesimal-amplitude throughflow with a point shunt and a cell source."""
import argparse
import math
import os
from pathlib import Path
import subprocess

import numpy as np
import yaml

import paired_case as c
from reference_paired import cases, config
from sample_paired import sample, write


def theory():
    area = np.array(list(c.area.values()))
    beta = np.array([c.beta[k] for k in c.area])
    d = np.array([1., -1.])
    # Z D Z = L, with positive-definite characteristic impedance Z.
    D = np.diag(2*area/beta)+c.flap*np.outer(d, d)
    L = np.diag(c.rho/area)
    root = np.sqrt(L)
    values, basis = np.linalg.eigh(root@D@root)
    Z = root@(basis/np.sqrt(values))@basis.T@root
    if not np.allclose(Z@D@Z, L, atol=1.e-8, rtol=1.e-13):
        raise ValueError("incorrect impedance matrix")
    # At a first-order source cell the two outgoing characteristics are
    # both sampled in the cell. Each point adds d^T Z d / 2 in series.
    added = d@Z@d
    distance = c.position(16)-c.position(c.entry)
    rt, rf = 2*math.pi*(c.profile+2)*c.viscosity*distance/area**2
    total = rt+rf+c.entry_r+c.distal_r
    numerator = c.drive[0]*c.period*rt
    return numerator, total, added


def simulate(exe, dest):
    dest.mkdir(parents=True)
    for n in (1, 3, 5):
        data = config(n, *cases["site16"])
        data["solver"]["order"] = 1
        directory = dest/f"cell-order1-{n}"
        directory.mkdir()
        (directory/"case.yaml").write_text(yaml.safe_dump(data, sort_keys=False))
        with (directory/"drive.txt").open("w") as stream:
            for j in range(1025):
                t = c.period*j/1024
                print(t, .01*c.flow(t), file=stream)
        with (directory/"solver.log").open("w") as stream:
            subprocess.run([exe, "-i", "case.yaml"], cwd=directory, stdout=stream, stderr=subprocess.STDOUT,
                           env={**os.environ, "OMP_NUM_THREADS": "1"}, check=True)


def audit(cell, node, first, dest):
    numerator, total, added = theory()
    records = []
    probes = [(first/f"cell-order1-{n}", n, 1, .01) for n in (1, 3, 5)]
    probes += [(node/f"small-{n}", n, 2, .01) for n in (2, 4, 3, 5)]
    probes += [((node if not n % 2 else cell)/f"site16-{n}", n, 2, 1.) for n in (2, 4, 3, 5)]
    for path, n, order, factor in probes:
        data = yaml.safe_load((path/"case.yaml").read_text())
        drive = np.loadtxt(path/"drive.txt")
        if (data["solver"]["order"] != order or data["network"][0]["M"] != c.cells*n or
                not np.allclose(drive[:, 1], [factor*c.flow(t) for t in drive[:, 0]], atol=1.e-18, rtol=1.e-13)):
            raise ValueError("unexpected drive or mesh at "+str(path))
        _, record = sample(path/"results", n, "site16")
        volume = record["entry_net_m3"]/factor
        if order == 1 and abs(volume/(numerator/(total+added))-1) > .003:
            raise ValueError("unexpected first-order jump")
        if n % 2 == 0 and factor == .01 and abs(volume/(numerator/total)-1) > .002:
            raise ValueError("low amplitude node solve disagrees with throughflow")
        records.append(dict(coupling="cell" if n % 2 else "node", order=order, cells=n*c.cells,
                            amplitude=factor, scaled_volume_m3=volume, point_limit_m3=numerator/total,
                            first_order_limit_m3=numerator/(total+added), first_order_extra_pa_s_m3=added,
                            apparent_extra_pa_s_m3=numerator/volume-total,
                            fl_residual_m3=record["fl_residual_m3"]))
    write(dest, records)


if __name__ == "__main__":
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("cell", type=Path, help="reference_paired.py output")
    p.add_argument("node", type=Path, help="reference_openings.py output")
    p.add_argument("first_order", type=Path)
    p.add_argument("output", type=Path)
    p.add_argument("--solver", type=Path, help="generate new first-order native runs")
    args = p.parse_args()
    if args.solver:
        simulate(args.solver.resolve(), args.first_order)
    audit(args.cell, args.node, args.first_order, args.output)
