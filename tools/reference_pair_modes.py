"""Independent constant-coefficient 4x4 solution for two coupled lumina."""
import argparse
import csv
from pathlib import Path

import numpy as np
from scipy.linalg import expm

import paired_case as c


def modes(h, qin, site=16, rf=1., cf=1.):
    # State (p_T,p_F,Zs*q_T,Zs*q_F). The arbitrary pressure scale Zs
    # keeps solve/expm well conditioned. No axial slicing or graph solver.
    s, zs = 2j*np.pi*h/c.period, 1.e8
    area = np.array([c.area[k] for k in ("T", "F")])
    beta = np.array([c.beta[k] for k in ("T", "F")])
    d = np.outer([1., -1.], [1., -1.])
    compliance = np.diag(2*area/beta)+cf*c.flap*d
    series = np.diag(s*c.rho/area+2*np.pi*(c.profile+2)*c.viscosity/area**2)
    system = np.zeros((4, 4), dtype=complex)
    system[:2, 2:] = -series/zs
    system[2:, :2] = -s*zs*compliance
    at = {"entry": (c.entry, c.entry_r)}
    if site is not None:
        at["distal"] = (site, rf*c.distal_r)
    points = {c.position(i) for i, _ in at.values()} | {c.length}
    points.update(c.position(int(k[3:])) for k in c.channels)
    matrix, x0 = np.eye(4), 0.
    states = {}
    for x in sorted(points):
        matrix = expm((x-x0)*system)@matrix
        states[x] = matrix
        for i, r in at.values():
            if x == c.position(i):
                jump = np.eye(4)
                jump[2:, :2] = -zs*d/r
                matrix = jump@matrix
        x0 = x
    # Blind false end, true RCR, prescribed inlet q_T and closed q_F.
    z = c.rp+c.rd/(1+s*c.rd*c.cap)
    equations = np.vstack((matrix[0]-z*matrix[2]/zs, matrix[3]))
    pin = np.linalg.solve(equations[:, :2], -equations[:, 2]*zs*qin)
    inlet = np.r_[pin, zs*qin, 0.]
    terminal = states[c.length]@inlet
    if abs(terminal[3]/zs) > 1.e-15 or abs(terminal[0]-z*terminal[2]/zs) > 1.e-8:
        raise ValueError("failed coupled terminal solve")
    data = {}
    for key in c.channels:
        field, name = key.split("_")
        v = states[c.position(int(name[1:]))]@inlet
        j = int(name[0] == "F")
        data[key] = v[j] if field == "p" else v[j+2]/zs
    for label, (i, r) in at.items():
        v = states[c.position(i)]@inlet
        data[label] = (v[0]-v[1])/r
    if h == 0 and site is not None:
        r = {k: 2*np.pi*(c.profile+2)*c.viscosity*(c.position(site)-c.position(c.entry))/a**2
             for k, a in c.area.items()}
        exact = qin*r["T"]/(sum(r.values())+c.entry_r+rf*c.distal_r)
        if abs(data["entry"]-exact)+abs(data["distal"]+exact) > 1e-17:
            raise ValueError("the two-resistance loop disagrees with the transfer solution")
    return data


def generate(dest):
    with dest.open("x", newline="") as f:
        writer = csv.writer(f, lineterminator="\n")
        writer.writerow(("h", "channel", "real", "imag"))
        for h, v in c.drive.items():
            for key, value in modes(h, v).items():
                writer.writerow((h, key, value.real, value.imag))


if __name__ == "__main__":
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("output", type=Path)
    args = p.parse_args()
    generate(args.output)
