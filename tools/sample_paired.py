"""Reduce native two-lumen runs to paired beats and audit their volume balances."""
import argparse
import csv
from pathlib import Path

import numpy as np
from scipy.interpolate import CubicSpline

import paired_case as c
from design_paired import proposed
from reference_paired import cases, cycles


def sample(directory, refinement, case, extra=(), distal_position_m=None):
    first, begin, end = [(cycles-i)*c.period for i in (2, 1, 0)]
    # Accepted states, never a sum of both Runge-Kutta stages.
    time, side, cell, x, area, q, p = np.loadtxt(
        directory/"fields.csv", skiprows=1, delimiter=",", usecols=(1, 2, 4, 5, 6, 7, 8),
        converters={2: lambda key: {"TL": 0., "FL": 1.}[key]}, encoding="ascii").T
    if not (np.all(area > 0.) and np.isfinite(q).all() and np.isfinite(p).all()):
        raise ValueError("nonphysical native fields")
    samples = [dict(case=case, refinement=refinement, phase_s=c.period*i/c.samples) for i in range(c.samples)]
    max_drift = 0.
    for key in (*c.channels, *extra):
        kind, site = key.split("_")
        center = float(site[2:]) if "@" in site else int(site[1:])+.5
        middle = center*refinement-.5
        # Measurements on a face use the symmetric average of its two
        # neighboring cells. No sensor is on a hydraulic opening.
        select = (abs(cell-middle) <= .5) & (side == (site[0] == "F")) & (time > first-c.period/2)
        t = time[select]
        raw = (p[select]-c.datum) if kind == "p" else q[select]
        if not middle.is_integer():
            if not np.array_equal(t[::2], t[1::2]):
                raise ValueError("unpaired neighboring cells")
            t = t[::2]
            raw = raw.reshape(-1, 2).mean(axis=1)
        if np.max(abs(x[select].reshape(len(t), -1).mean(axis=1)-c.length*center/c.cells)) > 1.e-12:
            raise ValueError("wrong physical measurement position")
        if not (t[0] < first and t[-1] == end and np.min(np.diff(t)) > 0 and np.max(np.diff(t)) < .01):
            raise ValueError("invalid temporal grid")
        previous, last = CubicSpline(t, raw)(first+c.period*np.arange(2*c.samples)/c.samples).reshape(2, -1)
        drift = np.sqrt(np.mean((last-previous)**2))/c.budget[kind]
        max_drift = max(max_drift, drift)
        for r, v in zip(samples, last):
            r[key] = v
    if max_drift > .01:
        raise ValueError(f"last two beats not sufficiently close {max_drift}")
    # The false lumen has two closed ends. Total exchange equals its
    # change in stored volume between the two accepted cycle boundaries.
    def fl_volume(t):
        v = area[(side == 1.) & (time == t)]
        if len(v) != c.cells*refinement:
            raise ValueError("missing cycle boundary snapshot")
        return np.sum(v)*c.length/len(v)

    info = dict(case=case, refinement=refinement, max_drift_budgets=max_drift,
                fl_change_m3=fl_volume(end)-fl_volume(begin))
    convert = {4: lambda key: {"entry": 0., "distal": 1.}[key]}
    if refinement % 2:
        t, code, position, step, forward, reverse = np.loadtxt(
            directory/"tears.csv", skiprows=1, delimiter=",", usecols=(1, 4, 6, 9, 10, 11),
            converters=convert, encoding="ascii").T
    else:
        beat, code, step, forward, reverse = np.loadtxt(
            directory/"node_tears.csv", skiprows=1, delimiter=",", usecols=(3, 4, 10, 11, 12),
            converters=convert, encoding="ascii").T
        # Confirm that the split faces did not move on refinement.
        node, x_node = np.loadtxt(directory/"ports.csv", skiprows=1, delimiter=",", usecols=(3, 9)).T
    pumped = 0.
    if distal_position_m is None:
        distal = cases[case][0]
        distal_position_m = c.position(distal) if distal is not None else None
    for j, (name, location) in enumerate((("entry", c.position(c.entry)), ("distal", distal_position_m))):
        selection = code == j
        if location is None:
            if selection.any():
                raise ValueError("unexpected distal connection")
            fwd = rev = net = 0.
        else:
            if refinement % 2:
                if np.max(abs(position[selection]-location)) > 1.e-12:
                    raise ValueError("misplaced native opening")
                a, b = np.flatnonzero(selection & ((t == begin) | (t == end)))
                steps = step[(t > begin) & (t <= end) & selection]
            else:
                for num in (100+j, 200+j):
                    if np.max(abs(x_node[node == num]-location)) > 1.e-12:
                        raise ValueError("misplaced node opening")
                a = np.flatnonzero(selection & (beat == cycles-1))[-1]
                b = np.flatnonzero(selection & (beat == cycles))[-1]
                steps = step[selection & (beat == cycles)]
                if abs(np.maximum(steps, 0.).sum()-(forward[b]-forward[a])) > 1e-15:
                    raise ValueError("check Runge-Kutta volume weights")
            fwd, rev = forward[b]-forward[a], reverse[b]-reverse[a]
            net = np.sum(steps)
            if fwd < 0 or rev < 0 or abs(fwd-rev-net) > 1.e-15:
                raise ValueError("inconsistent directional native volumes")
        info.update({name+"_forward_m3": fwd, name+"_reverse_m3": rev, name+"_net_m3": net})
        pumped += net
    info["fl_residual_m3"] = info["fl_change_m3"]-pumped
    defect = np.loadtxt(directory/"balance.csv", skiprows=1, delimiter=",", usecols=(8,))
    info["max_system_defect_m3"] = np.max(abs(defect))
    if not (abs(info["fl_residual_m3"]) < 1.e-15 and info["max_system_defect_m3"] < 1.e-15):
        raise ValueError("failure to conserve volume")
    print(case, refinement, "max beat drift / budget", max_drift, "FL residual", info["fl_residual_m3"], flush=True)
    return samples, info


def write(path, data):
    with path.open("x", newline="") as file:
        writer = csv.DictWriter(file, fieldnames=data[0], lineterminator="\n")
        writer.writeheader()
        writer.writerows(data)


def extract(source, dest, refinements, extra=()):
    waves, checks = [], []
    for refinement in refinements:
        for case in cases:
            samples, info = sample(source/f"{case}-{refinement}"/"results", refinement, case, extra)
            waves.extend(samples)
            checks.append(info)
    dest.mkdir(parents=True)
    write(dest/"observations.csv", waves)
    write(dest/"native-volumes.csv", checks)


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("native", type=Path)
    parser.add_argument("output", type=Path)
    parser.add_argument("--refinements", nargs="+", type=int, default=[3, 5])
    parser.add_argument("--extra", choices=proposed(), nargs="+", default=[])
    args = parser.parse_args()
    extract(args.native, args.output, args.refinements, args.extra)
