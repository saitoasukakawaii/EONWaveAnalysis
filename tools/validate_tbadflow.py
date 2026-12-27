"""Replay the public TBADFlow pressure archive (Stanford DOI 10.25740/tz375fg1985)."""
import argparse
import csv
from hashlib import sha256
import math
from pathlib import Path
import subprocess
from zipfile import ZipFile


digest = "4f69989adf5cef224df73de1803edf9ba0102daab0cba7347648d8f4df359f14"
mmhg = 133.322387415
period, n, cycles = 1., 400, 5
# Model directory, measured inlet systolic, diastolic and mean pressure
# (Table 1) and signed systolic inter-luminal extreme (Fig. 7 and text).
reference = {"OR": ("tbadNat", 126.4, 60., 86.1, 7.9),
             "EN": ("tbadEnt", 137.7, 69.9, 96.2, 14.6),
             "EX": ("tbadExt", 142.1, 73.5, 98.9, -13.2)}


def read(path):
    with path.open() as f:
        return list(csv.DictReader(f))


def write(path, rows):
    with path.open("x", newline="") as f:
        writer = csv.DictWriter(f, fieldnames=rows[0], lineterminator="\n")
        writer.writeheader()
        writer.writerows(rows)


def import_archive(path):
    if sha256(path.read_bytes()).hexdigest() != digest:
        raise ValueError("expected the documented version of cathPressure.zip")
    pairs = {}
    with ZipFile(path) as archive:
        def record(folder, site):
            name = f"cathPressure/{folder}/{folder}_{site}.txt"
            table = archive.read(name).decode("ascii").splitlines()
            if len(table) != cycles*n:
                raise ValueError("incomplete pressure record in "+name)
            y = []
            for i, line in enumerate(table):
                t, p = map(float, line.split())
                if t != period*i/n or not math.isfinite(p):
                    raise ValueError("unexpected time or pressure in "+name)
                y.append(p)
            return y
        for model, (folder, *_) in reference.items():
            pairs[model+"_axial"] = record(folder, "inlet"), record(folder, "outlet")
            for j in range(1, 6):
                pairs[f"{model}_{j}"] = record(folder, "T"+str(j)), record(folder, "F"+str(j))
    return pairs


def average(y, omit=None):
    return [math.fsum(y[k*n+i] for k in range(cycles) if k != omit)/(cycles-(omit is not None))
            for i in range(n)]


def independent_bounds(a, b, shift_ms, offset):
    # A separate enumeration of every integer circular shift. The chosen
    # sensitivity cases use integer shifts at the native sample rate.
    radius = round(shift_ms*n/(1000*period))
    if abs(radius*1000*period/n-shift_ms) > 1.e-10:
        raise ValueError("expected integer shift in this reference")
    differences = [p-b[(i+k) % n] for i, p in enumerate(a) for k in range(-radius, radius+1)]
    return min(differences)-offset, max(differences)+offset


def jackknife(a, b, sign):
    # A and B can have been recorded separately. Do not assume matching
    # beat identities across catheters or artificially realign the peaks.
    omitted = [average(y, omit=i) for y in (a, b) for i in range(cycles)]
    extrema = [(max if sign > 0 else min)(p-q for p, q in zip(x, y))
               for x in omitted[:cycles] for y in omitted[cycles:]]
    return min(extrema), max(extrema)


def first_contact_ms(a, b, bias=0.):
    """Smallest absolute relative shift that allows equal pressures.

    At first contact one of the piecewise linear interpolants has a knot.
    Scan outwards from each knot on either trace, stopping within a half
    period. No monotonicity of the pressure wave itself is assumed.
    """
    if math.fsum(a) < math.fsum(b):
        a, b = b, a
    best = math.inf
    for j, (x, y) in enumerate(zip(a, b)):
        start = x-y-bias
        if start <= 0:
            return 0.
        for direction in (-1, 1):
            prev = [start, start]
            for k in range(1, n//2+1):
                if k-1 >= best:
                    break
                other = (j+direction*k) % n
                gaps = [x-b[other]-bias, a[other]-y-bias]
                for before, after in zip(prev, gaps):
                    if after <= 0:
                        best = min(best, k-1+before/(before-after))
                prev = gaps
    return best*1000*period/n if math.isfinite(best) else None


def run(exe, archive, dest):
    pairs = import_archive(archive)
    dest.mkdir(parents=True)
    path = dest/"pairs.csv"
    with path.open("x", newline="") as f:
        table = csv.writer(f, lineterminator="\n")
        table.writerow(("pair", "t", "p_a_pa", "p_b_pa"))
        for key, (a, b) in pairs.items():
            for j, (x, y) in enumerate(zip(a, b)):
                table.writerow((key, period*j/n, x*mmhg, y*mmhg))
    scenarios = [(0., 0.), (2.5, 0.), (5., 0.), (10., 0.), (25., 0.), (0., 1.), (2.5, 1.), (10., 2.)]
    details, anchors, sensitivity = [], [], []
    for i, (shift, offset) in enumerate(scenarios):
        out = dest/f"run{i}"
        subprocess.run([exe, "--pressure-pairs", path, out, "--period", str(period),
                        "--timing-bound", str(shift*.001), "--offset-bound", str(offset*mmhg)], check=True)
        records = read(out/"pressure_pairs.csv")
        results = {r["pair"]: r for r in records}
        if results.keys() != pairs.keys() or len(records) != len(pairs):
            raise ValueError("incomplete pressure pair report")
        for key, (a, b) in pairs.items():
            r = results[key]
            x, y = average(a), average(b)
            lower, upper = independent_bounds(x, y, shift, offset)
            if (abs(lower-float(r["lower_bound_pa"])/mmhg) > 1.e-9 or
                    abs(upper-float(r["upper_bound_pa"])/mmhg) > 1.e-9):
                raise ValueError("incorrect interpolation envelope")
            if key.endswith("axial"):
                continue
            contact = first_contact_ms(x, y, offset)
            critical = r["critical_shift_s"]
            if ((contact is None) != (critical == "") or
                    (contact is not None and abs(contact-float(critical)*1000) > 1.e-9)):
                raise ValueError("incorrect critical timing threshold")
            stable = r["direction"] in ("positive", "negative")
            if stable != (contact is None or shift < contact):
                raise ValueError("critical timing threshold disagrees with the pressure envelope")
            sensitivity.append(dict(pair=key, shift_ms=shift, offset_mmhg=offset, lower_mmhg=lower,
                                    upper_mmhg=upper, direction=r["direction"]))
            if i == 0:
                loo = jackknife(a, b, reference[key[:2]][-1])
                details.append(dict(pair=key, min_mmhg=float(r["min_pa"])/mmhg, min_phase_s=r["min_phase_s"],
                                    max_mmhg=float(r["max_pa"])/mmhg, max_phase_s=r["max_phase_s"],
                                    mean_mmhg=float(r["mean_pa"])/mmhg, direction=r["direction"],
                                    critical_ms=contact, zero_margin_mmhg=max(lower, -upper, 0.),
                                    t_residual_mmhg=float(r["a_residual_rms_pa"])/mmhg,
                                    f_residual_mmhg=float(r["b_residual_rms_pa"])/mmhg,
                                    omit_extreme_low_mmhg=loo[0], omit_extreme_high_mmhg=loo[1]))
        print("Timing (ms)", shift, "offset (mmHg)", offset, "uniform sign at",
              sum(not k.endswith("axial") and r["direction"] in ("positive", "negative")
                  for k, r in results.items()),
              "of 15 pairs")
        if i:
            continue
        for model, (_, sbp, dbp, mean, target) in reference.items():
            inlet = results[model+"_axial"]
            sites = [r for k, r in results.items() if k.startswith(model+"_") and not k.endswith("axial")]
            field, select = ("max_pa", max) if target > 0 else ("min_pa", min)
            extremum = select(sites, key=lambda v: float(v[field]))
            # Check the time of the global extremum, without adjusting time
            # origins to force a match to a particular systolic landmark.
            if not 0. < float(extremum[field[:-2]+"phase_s"]) < period/2:
                raise ValueError("unexpected phase of pressure extreme")
            for metric, r, label, expected in (("sbp", inlet, "a_max_pa", sbp), ("dbp", inlet, "a_min_pa", dbp),
                                               ("map", inlet, "a_mean_pa", mean),
                                               ("delta_p", extremum, field, target)):
                value = float(r[label])/mmhg
                if abs(value-expected) >= .05:
                    raise ValueError("disagreement with published one-decimal pressure")
                anchors.append(dict(model=model, pair=r["pair"], metric=metric, measured_mmhg=value,
                                    published_mmhg=expected, difference_mmhg=value-expected))
    write(dest/"anchors.csv", anchors)
    write(dest/"sites.csv", details)
    write(dest/"sensitivity.csv", sensitivity)


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("wave", type=Path)
    parser.add_argument("archive", type=Path)
    parser.add_argument("output", type=Path)
    args = parser.parse_args()
    run(args.wave, args.archive, args.output)
