"""Export PWDB v0.2.0 effective distances and reference periods for eon-pwdb --paths."""
import argparse
import csv
from pathlib import Path
import sys

import numpy as np

from pwdb_pua import FS, SENSORS, SUBJECTS, load_dataset

# Sequences of complete one-based domains preceding each sensor.
TRUNK = (1, 2, 14, 18, 27, 28, 35, 37, 39)
LEG = TRUNK + (41, 42, 44)
ARM = (1, 2, 14, 19)
ROUTES = {"AorticRoot": (), "IliacBif": TRUNK, "Carotid": (1, 2), "Femoral": LEG,
          "AntTibial": LEG+(46,), "Brachial": ARM, "Radial": ARM+(21,)}
LETTERS = dict(c="Carotid", f="Femoral", a="AntTibial", b="Brachial", r="Radial")
PAIRS = {"a": ("AorticRoot", "IliacBif"),
         **{k: tuple(LETTERS[v] for v in k) for k in "cf cr ca cb bf br ba rf ra fa".split()}}

HEADER = ("path", "subject", "upstream", "downstream", "distance_m", "reference_period_s")


def route_segments(network, site):
    """One-based vessel IDs and fractions from the aortic root to the site."""
    trunk = ROUTES[site]
    vessel, frac = SENSORS[site]
    for i, j in zip(trunk, trunk[1:]+(vessel,)):
        if not np.array_equal(network.outlet_node[:, i-1], network.inlet_node[:, j-1]):
            raise ValueError(f"disconnected route at {i} to {j}")
    return [(i, 1.) for i in trunk]+[(vessel, frac)]


def write_paths(d, out, paths=None, ids=None):
    """No published velocity, transit time, or foot enters this table."""
    paths = list(PAIRS if paths is None else paths)
    ids = list(range(1, SUBJECTS+1) if ids is None else ids)
    if (not ids or len(set(ids)) != len(ids) or min(ids) < 1 or max(ids) > SUBJECTS
            or not paths or len(set(paths)) != len(paths) or not set(paths) <= PAIRS.keys()):
        raise ValueError("expected unique routes and one-based subjects")
    network = d.config.network
    root = d.waves.P_AorticRoot
    length = {}
    for site in {s for name in paths for s in PAIRS[name]}:
        distance = np.zeros(SUBJECTS)
        for i, fraction in route_segments(network, site):
            distance += fraction*network.length[:, i-1]
        length[site] = distance
    writer = csv.writer(out, lineterminator="\n")
    writer.writerow(HEADER)
    for name in paths:
        u, v = PAIRS[name]
        for j in ids:
            meters = length[v][j-1]-length[u][j-1]
            n = len(root[j-1])
            if not (np.isfinite(meters) and meters > 0 and n >= 16):
                raise ValueError(f"invalid length or period for {name} subject {j}")
            writer.writerow((name, j, u, v, float(meters), n/FS))


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("mat", type=Path)
    parser.add_argument("--paths", choices=PAIRS, nargs="+", help="route codes (default all)")
    parser.add_argument("--subjects", nargs="+", type=int, help="one-based IDs (default all)")
    args = parser.parse_args()
    write_paths(load_dataset(args.mat), sys.stdout, args.paths, args.subjects)
