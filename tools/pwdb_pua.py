"""Export synchronous, full-precision PWDB v0.2.0 P/U/A cycles for eon-pwdb --pua."""
import argparse
import csv
import hashlib
from pathlib import Path
import sys

import numpy as np

from pwdb_cohort import SITES

SHA256 = "b884b30c0f3386b36a3af9da6ca274dfbd81b7b059dddb76d350fd5e35440e9e"
SUBJECTS = 4374
FS = 500
# Public input generator, 'some' setting. The MAT export does not
# retain this switch. Keep both the radius law and this reconstruction.
ELASTIC_LIMIT_M = .011

# Author's pwdb_pwa.m, one-based vessel ID and axial fraction.
SENSORS = {
    "AorticRoot": (1, 0.), "ThorAorta": (18, 1.), "AbdAorta": (39, 0.),
    "IliacBif": (41, 1.), "Carotid": (15, .5), "SupTemporal": (87, 1.),
    "SupMidCerebral": (72, 1.), "Brachial": (21, .75), "Radial": (22, 1.),
    "Digital": (112, 1.), "CommonIliac": (44, .5), "Femoral": (46, .5),
    "AntTibial": (49, 1.)
}


def verify(path, expected):
    with path.open("rb") as f:
        h = hashlib.sha256()
        for chunk in iter(lambda: f.read(1 << 20), b""):
            h.update(chunk)
        if h.hexdigest() != expected:
            raise ValueError(f"unexpected Zenodo 3275625 file {path.name}")


def load_dataset(path):
    from scipy.io import loadmat

    verify(path, SHA256)
    d = loadmat(path, variable_names=["data"], squeeze_me=True, struct_as_record=False)["data"]
    w = d.waves
    # The original MAT literal for A is 'm3'. See the independent
    # Q and stroke-volume checks in validate_pwdb_wall.py before reuse.
    if (w.fs != FS or (w.units.P, w.units.U, w.units.A) != ("mmHg", "m/s", "m3")
            or d.haemods.shape != (SUBJECTS,) or d.config.constants.k.shape != (SUBJECTS, 3)
            or not np.array_equal(d.config.age, [x.age for x in d.haemods])):
        raise ValueError("unexpected PWDB cohort, channels or units")
    g = d.config.network
    for x in (g.inlet_radius, g.outlet_radius, g.length):
        if x.shape != (SUBJECTS, 116) or not np.all(np.isfinite(x) & (x > 0)):
            raise ValueError("invalid geometry")
    return d


def constants(d):
    # k1,k3 in g/(s^2 cm), k2 in 1/cm, b0 in g/s, b1 in g cm/s.
    c = d.config.constants
    k1, k2, k3 = (c.k * [.1, 100., .1]).T
    return c.rho.astype(float), k1, k2, k3, c.gamma_b0 * .001, c.gamma_b1 * .00001


def radius(d, vessel, fraction):
    g = d.config.network
    return (1-fraction)*g.inlet_radius[:, vessel-1] + fraction*g.outlet_radius[:, vessel-1]


def local(d, site):
    """Prescribed coefficients from Charlton et al. (2019), Eqs. 2-4, SI."""
    rho, k1, k2, k3, b0, b1 = constants(d)
    r = radius(d, *SENSORS[site])
    a0 = np.pi*r**2
    speed = np.sqrt(2*(k1*np.exp(k2*r)+k3)/(3*rho))
    beta = 2*rho*speed**2*np.sqrt(a0)
    gamma = b0+b1/(2*r)
    length = d.config.network.length[:, SENSORS[site][0]-1]
    active = length > ELASTIC_LIMIT_M
    effective = np.where(active, gamma, 0.)
    return dict(area=a0, rho=rho, speed=speed, beta=beta, length=length,
                law_gamma=gamma, law_tau=2*gamma/beta, gamma=effective, tau=2*effective/beta)


def signals(d, site):
    w = d.waves
    keys = [k+"_"+site for k in "PUA"]
    p, u, a = [getattr(w, k) for k in keys]
    t, tu, ta = [getattr(w.onset_times, k) for k in keys]
    n = np.array(list(map(len, p)))
    if (not all(x.shape == (SUBJECTS,) for x in (p, u, a, t)) or
            not np.array_equal(t, tu) or not np.array_equal(t, ta)
            or not np.array_equal(n, list(map(len, u))) or not np.array_equal(n, list(map(len, a)))
            or not np.all((n >= 16) & (t >= 0) & (t < n/FS))):
        raise ValueError("non-synchronous or incomplete PUA cells at "+site)
    for x in (p, u, a):
        raw = np.concatenate(x)
        if raw.ndim != 1 or not np.all(np.isfinite(raw)) or (x is a and np.min(raw) <= 0):
            raise ValueError("invalid PUA values at "+site)
    return p, u, a, t, n


def write_pua(d, sites, out, ids=None):
    """One row per (site, one-based subject). No alignment or interpolation."""
    ids = list(ids) if ids is not None else list(range(1, SUBJECTS+1))
    if (not ids or len(ids) != len(set(ids)) or min(ids) < 1 or max(ids) > SUBJECTS
            or not sites or len(sites) != len(set(sites))):
        raise ValueError("expected unique sites and one-based subjects")
    cycles = {s: signals(d, s) for s in sites}
    width = max(v[-1][i-1] for v in cycles.values() for i in ids)
    writer = csv.writer(out, lineterminator="\n")
    writer.writerow(["site", "subject", "onset_s", "reference_area_m2", "density_kg_m3", "c_ref_m_s"]
                    + [f"{k}{j+1}" for j in range(width) for k in "pua"])
    for site, (p, u, a, t, n) in cycles.items():
        params = local(d, site)
        for subject in ids:
            i = subject-1
            values = np.column_stack((p[i], u[i], a[i])).ravel().tolist()
            writer.writerow([site, subject, float(t[i]), float(params["area"][i]),
                             float(params["rho"][i]), float(params["speed"][i])]
                            + values + ["NaN"]*(3*(width-n[i])))


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("mat", type=Path)
    parser.add_argument("sites", choices=SITES, nargs="+")
    parser.add_argument("--subjects", nargs="+", type=int, help="one-based IDs (default all)")
    args = parser.parse_args()
    write_pua(load_dataset(args.mat), args.sites, sys.stdout, args.subjects)
