"""Isolate quadratic and cubic Voigt response using signed time-domain drives."""
import argparse
from dataclasses import dataclass
import math
from pathlib import Path
import subprocess
import sys
import tempfile

try:
    import numpy as np
except ImportError:
    if __name__ == "__main__" and "--check" in sys.argv:
        print("Voigt tube replay requires NumPy")
        sys.exit(77)
    raise

from validate_graph9 import dump, project, rows
from voigt_tube import (A0, ARCHIVE, C0, CAP, E, FIELDS, INTERIOR, L, LEVELS, MESHES, MODULUS, MU, PERIOD,
                        PHI, RD, RHO, RP, SITES, TOP, cases, grid_cases, params)

WEIGHTS = np.r_[1., np.full(TOP, 2.)]
NAMES = ("linear", "second", "third")
BANDS = dict(drive=(1, 4), mixed=(2, 3), quadratic=(5, 8), cubic=(6, 7, 9, 12))


@dataclass
class Record:
    spectrum: np.ndarray  # P, Q and A-A0 by nonnegative harmonic and site
    tail: np.ndarray      # RMS beyond the retained band for each field and site
    work: np.ndarray      # measured pressure-area loop integral


def read(source, high=TOP, grid=False):
    if not 0 <= high <= ARCHIVE:
        raise ValueError("reference does not resolve the requested band")
    stem = "balance-grid" if grid else "voigt-tube"
    checks = iter(rows(source/f"{stem}-quality.csv"))
    waves = iter(rows(source/f"{stem}-native.csv"))
    result = {}
    for key in (grid_cases() if grid else cases()):
        spectrum = np.zeros((len(FIELDS), ARCHIVE+1, len(SITES)), complex)
        tail = np.zeros((len(FIELDS), len(SITES)))
        work = np.zeros(len(SITES))
        for j, site in enumerate(SITES):
            def require(record):
                if (not all(str(value) == record[k] for k, value in params(key).items())
                        or float(record["x_m"]) != site*L):
                    raise ValueError("missing or out-of-order time-domain reference")
            row = next(checks)
            require(row)
            if not (0 <= float(row["wall_linf_pa"]) < 1.e-7 and 0 < float(row["max_abs_u_c"]) < 1):
                raise ValueError("invalid pressure or subcritical reference")
            work[j] = float(row["work_j_m"])
            if not np.isfinite(work[j]) or (key[0] != "elastic" and work[j] <= 0):
                raise ValueError("invalid pressure-area loop")
            for k, name in enumerate(FIELDS):
                if not 0 <= float(row[name+"_cycle"]) < 1.e-7:
                    raise ValueError("nonperiodic reference")
                tail[k, j] = float(row[name+"_tail_rms"])
            for h in range(ARCHIVE+1):
                row = next(waves)
                require(row)
                if int(row["h"]) != h:
                    raise ValueError("unexpected frequency")
                for k, name in enumerate(FIELDS):
                    spectrum[k, h, j] = complex(float(row[name+"_re"]), float(row[name+"_im"]))
        if (not np.isfinite(spectrum).all() or (spectrum[:, 0].imag != 0).any()
                or not np.all(np.isfinite(tail) & (tail >= 0))):
            raise ValueError("invalid reference energy or spectrum")
        # All archived positive modes lie below Nyquist and have a negative partner.
        omitted = 2*np.sum(abs(spectrum[:, high+1:])**2, axis=1)
        result[key] = Record(spectrum[:, :high+1], np.sqrt(tail**2+omitted), work)
    if next(checks, None) is not None or next(waves, None) is not None:
        raise ValueError("extra reference data")
    return result


def solve(exe, folder, amplitude, tau, high, options):
    folder.mkdir(parents=True)
    phase = np.arange(128)/128
    drive = A0*amplitude*(np.sin(2*np.pi*phase)+.5*np.sin(8*np.pi*phase))
    dump(folder/"input.csv", [dict(t=float(t*PERIOD), q_m3_s=float(q)) for t, q in zip(phase, drive)])
    dump(folder/"tree.csv", [dict(id=f"t{i}", **{"from": str(i)}, to=str(i+1), length_m=L/3,
                                  area_m2=A0, c_m_s=C0, c_source="test", r_from="", r_to="")
                             for i in range(3)])
    dump(folder/"rcr.csv", [dict(id="t2", rp_pa_s_m3=RP, rd_pa_s_m3=RD, c_m3_pa=CAP)])
    out = folder/"out"
    subprocess.run([exe, folder/"tree.csv", folder/"rcr.csv", folder/"input.csv", out,
                    "--resistance", "explicit", *options, "--area", "--drive-bins", "4",
                    "--bins", str(high), "--rho", str(RHO), "--pout", "0", "--mu", str(MU),
                    "--profile", "2", "--wall-time", str(tau)], check=True, stdout=subprocess.DEVNULL)
    return out


def spectra(out, files, high):
    phase = np.arange(128)/128
    result = []
    for file in files:
        records = rows(out/(file+".csv"))
        if not np.array_equal([float(r["t"]) for r in records], phase*PERIOD):
            raise ValueError("unexpected model clock")
        values = np.array([[[float(r[f"mt{j}_mid_{f}"]) for j in range(3)] for r in records]
                           for f in ("p", "q", "area")])
        values[2] -= A0
        z = np.fft.rfft(values, axis=1)/len(phase)
        scale = np.array([MODULUS, A0*C0, A0])[:, None, None]
        if not np.all(np.isfinite(z)) or np.max(abs(z[:, high+1:]/scale)) > 1.e-12:
            raise ValueError("nonfinite or unprojected field")
        result.append(z[:, :high+1])
    return np.array(result)


def model(exe, folder, amplitude, tau):
    out = solve(exe, folder, amplitude, tau, TOP, ["--third-order"])
    return spectra(out, ("full", "second_order", "third_order"), TOP)


def energy(spectrum):
    return np.sum(abs(spectrum[..., 0, :])**2, axis=-1)+2*np.sum(abs(spectrum[..., 1:, :])**2,
                                                                axis=(-2, -1))


def relative(pred, base, tail=0.):
    return 100*np.sqrt((energy(pred-base)+tail)/(energy(base)+tail))


def measure(key, predicted, data):
    # Orthogonality: unresolved energy is present in both the error
    # and the time-domain reference. Retain DC and both frequency signs.
    tail = np.sum(data.tail**2, axis=-1)
    row = params(key)
    for f, name in enumerate(FIELDS):
        row[name+"_tail_pct"] = 100*math.sqrt(tail[f]/(energy(data.spectrum)[f]+tail[f]))
    for order, z in zip(NAMES, predicted):
        for name, value in zip(FIELDS, relative(z, data.spectrum, tail)):
            row[order+"_"+name+"_pct"] = value
        # Integral P dA per unit length at each station, in J/m.
        rate = 2j*np.pi*np.arange(TOP+1)/PERIOD
        work = PERIOD*np.sum(WEIGHTS[:, None]*(np.conj(z[0])*rate[:, None]*z[2]).real, axis=0)
        if key[0] != "elastic":
            if not np.all(work > 0):
                raise ValueError("nonpositive model wall work")
            row[order+"_work_pct"] = 100*np.linalg.norm(work-data.work)/np.linalg.norm(data.work)
        else:
            row[order+"_work_pct"] = ""
    return row


def extract(values, a):
    """Signed drives isolate odd and even orders before extrapolating.

    Coefficients include their factor of a, a^2 or a^3 respectively.
    Compare only modes shared by the model and the reference (h<=12).
    """
    def odd(b):
        return (values[b]-values[-b])/2

    def even(b):
        return (values[b]+values[-b])/2

    def first(b):
        return (8*odd(b)-odd(2*b))/6

    def third(b):
        return (odd(2*b)-2*odd(b))/6

    raw = np.stack((first(a), even(a), third(a)))
    refined = np.stack(((32*first(a/2)-first(a))/15, (16*even(a/2)-even(a))/3,
                        (32*third(a/2)-third(a))/3))
    return raw, refined


def coefficients(models, records, n, ratio, a):
    values = {sign*b: records[INTERIOR, n, ratio, sign*b].spectrum
              for b in (a/2, a, 2*a) for sign in (1, -1)}
    raw, refined = extract(values, a)
    y = models[False, a]
    expected = np.stack((y[0], y[1]-y[0], y[2]-y[1]))
    result = []
    for i, order in enumerate(NAMES):
        row = dict(cells=n, steps_per_cell=ratio, amplitude_m_s=a, order=order)
        for name, z in (("raw", raw), ("refined", refined)):
            for f, e in zip(FIELDS, relative(expected[i], z[i])):
                row[name+"_"+f+"_pct"] = e
        result.append(row)
    return result


def bands(a, predicted, data):
    rows = []
    for band, bins in BANDS.items():
        selector = np.zeros(TOP+1, dtype=bool)
        selector[list(bins)] = True
        ref = data.spectrum[:, selector]
        for k, name in enumerate(FIELDS):
            v = ref[k]
            row = dict(amplitude_m_s=a, band=band, field=name,
                       native_pct=100*np.sqrt(2*np.sum(abs(v)**2) /
                                    (energy(data.spectrum)[k]+np.sum(data.tail[k]**2))))
            for order, z in zip(NAMES, predicted):
                row[order+"_pct"] = 100*np.linalg.norm(z[k, selector]-v)/np.linalg.norm(v)
            rows.append(row)
    return rows


def mesh_changes(records):
    result = []
    for boundary in (INTERIOR, "zero_gradient", "elastic"):
        for n, m in zip(MESHES, MESHES[1:]):
            a = records[boundary, n, 32, .30]
            b = records[boundary, m, 32, .30]
            result.append(difference(boundary, n, m, 32, a, b))
    a = records[INTERIOR, 639, 32, .30]
    b = records[INTERIOR, 639, 64, .30]
    result.append(difference(INTERIOR, 639, 639, 64, a, b))
    return result


def difference(boundary, n, m, ratio, a, b):
    row = dict(boundary=boundary, from_cells=n, to_cells=m, from_ratio=32, to_ratio=ratio)
    for name, e in zip(FIELDS, relative(a.spectrum, b.spectrum)):
        row[name+"_pct"] = e
    return row


def report(dest, table, data, check):
    name = f"voigt-tube{table}.csv"
    dump(dest/name, data)
    if not check:
        return
    ref = rows(project/"validation"/name)
    if len(ref) != len(data):
        raise ValueError("different number of cases in "+name)
    for index, (x, y) in enumerate(zip(data, ref)):
        if x.keys() != y.keys():
            raise ValueError("different columns in "+name)
        for k, value in x.items():
            good = (value == y[k] if isinstance(value, str) else
                    math.isclose(value, float(y[k]), abs_tol=2.e-6, rel_tol=2.e-8))
            if not good:
                raise ValueError(f"{name} record {index} {k}: {value} vs {y[k]}")


def run(exe, source, dest, check):
    records = read(source)
    models, cases_out, estimates, spectral = {}, [], [], []
    for key, data in records.items():
        boundary, n, ratio, a = key
        elastic = boundary == "elastic"
        if (elastic, a) not in models:
            name = ("elastic" if elastic else "voigt")+f"-{a}"
            models[elastic, a] = model(exe, dest/name, a, 0. if elastic else PHI/E)
        z = models[elastic, a]
        cases_out.append(measure(key, z, data))
        if boundary == INTERIOR and n == MESHES[-1] and a > 0:
            spectral.extend(bands(a, z, data))
    for n, ratio in [(m, 32) for m in MESHES]+[(639, 64)]:
        for a in LEVELS[1:-1]:
            estimates.extend(coefficients(models, records, n, ratio, a))
    report(dest, "", cases_out, check)
    report(dest, "-coefficients", estimates, check)
    report(dest, "-bands", spectral, check)
    report(dest, "-grid", mesh_changes(records), check)
    print(f"{len(cases_out)} time-domain responses, {len(estimates)} order estimates, "
          f"{len(spectral)} spectral bands and fields")


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("executable", type=Path)
    parser.add_argument("dest", nargs="?", type=Path, help="new directory for model outputs and scores")
    parser.add_argument("--source", type=Path, default=project/"validation",
                        help="reference_voigt_tube.py output (default archived spectra)")
    parser.add_argument("--check", action="store_true")
    args = parser.parse_args()
    with tempfile.TemporaryDirectory() as tmp:
        run(args.executable.resolve(), args.source, args.dest or Path(tmp), args.check)
