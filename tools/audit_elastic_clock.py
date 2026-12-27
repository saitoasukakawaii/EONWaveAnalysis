"""Exploratory row-index audit against the published RMS entries. Never retime an EON prediction."""
import argparse
import math
from pathlib import Path
from tempfile import TemporaryDirectory

from import_elastic import fields, first, offset, samples, stations
from validate_boileau37 import rms, write
from validate_elastic import measurements

# Numeric comparison targets, Boileau et al. (2015), doi:10.1002/cnm.2732,
# Tables IV, VI, VIII. P, Q, delta radius, then delta P for single vessels.
# B4 order: aorta midpoint, aorta end and iliac midpoint.
order = ("DCG", "LCG", "FEM", "FVM", "McC", "STM")
targets = {
    2: ((.20, .24, .23, .28, .24, .24), (.39, .26, .28, .29, .30, .29),
        (.96, 1., 1., 1.07, 1.01, .98), (4.42, 4.35, 4.27, 4.21, 4.47, 4.47)),
    3: ((1.09, 1.21, 1.09, 1.14, 1.08, 1.12), (2.55, 2.19, 2.23, 2.17, 2.22, 2.28),
        (2.32, 2.41, 2.33, 2.44, 2.33, 2.90), (7.70, 7.23, 7.23, 7.14, 7.23, 7.52)),
    4: ((.37, .39, .37, .40, .38, .38), (.89, .71, .82, .81, .83, .82),
        (2.48, 2.43, 2.55, 2.49, 2.48, 2.45), (.42, .43, .41, .44, .42, .42),
        (1.20, 1.13, 1.12, 1.08, 1.12, .46), (4.07, 4.02, 4.14, 4.08, 4.08, 4.05),
        (.45, .45, .44, .47, .45, .44), (.92, .66, .65, .68, .67, .66),
        (4.29, 4.30, 4.35, 4.31, 4.31, 4.26))}


def audit():
    for b in (2, 3, 4):
        records = measurements(b)
        n = samples[b]
        for j, site in enumerate(stations[b]):
            for i, method in enumerate(order):
                # Candidate protocol inferred from matching aggregate scores.
                # A row later for DCG (first time 0.001), and another for B3.
                lag = 1+int(b == 3)+int(method == "DCG")
                for k, f in enumerate(fields[:3 if b == 4 else 4]):
                    x, y = records[method, site, f], records["3D", site, f]
                    peak = max(y)

                    def errors(shift):
                        return [100*(x[(t+shift) % n]-v)/(v if f == "p_kpa" else peak)
                                for t, v in enumerate(y)]

                    def omit_last(values, start):
                        end = (start-1) % n
                        return rms(values[:end]+values[end+1:])

                    diff, reported = errors(lag), targets[b][3*j+k][i]
                    yield dict(benchmark=b, site=site, method=method, field=f,
                               reported_rms_pct=reported, timestamp_pct=rms(errors(0)),
                               candidate_shift_ms=lag, shifted_pct=rms(diff),
                               skip_last_inlet_pct=omit_last(diff, 0),
                               skip_last_3d_pct=omit_last(diff, first[b]+offset[b]),
                               skip_last_1d_pct=omit_last(diff, first[b]),
                               shifted_max_pct=max(map(abs, diff)),
                               shifted_diastolic_pct=100*(min(x)-min(y))/(min(y) if f == "p_kpa" else peak))


def run(dest):
    data = list(audit())
    if len(data) != 102:
        raise ValueError("incomplete clock comparison")
    for key, count in (("timestamp_pct", 0), ("shifted_pct", 94), ("skip_last_inlet_pct", 102),
                       ("skip_last_3d_pct", 102), ("skip_last_1d_pct", 102)):
        distances = [abs(r[key]-r["reported_rms_pct"]) for r in data]
        matched = sum(d < .005 for d in distances)
        if matched != count or not all(map(math.isfinite, distances)):
            raise ValueError("unexpected clock replay")
        print(key, matched, "of 102 within rounding, maximum difference", max(distances), "pp")
    write(dest, data)


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("output", type=Path, nargs="?")
    args = parser.parse_args()
    if args.output:
        run(args.output)
    else:
        with TemporaryDirectory() as folder:
            run(Path(folder)/"audit.csv")
