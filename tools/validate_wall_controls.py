"""Fit wall parameters to 35 published elastic P and displacement pairs, B2 to B4."""
import argparse
import csv
import math
from pathlib import Path
import subprocess
from tempfile import TemporaryDirectory

from validate_boileau37 import read, write
from validate_elastic import diastole, fixture, geometry, measurements, methods, rho, samples, stations

PRIMARY = 40
BANDS = (10, PRIMARY, 80)
BOUND = .0005
ARCHIVE = fixture.parents[2]/"validation"/"elastic-wall.csv"


def case(exe, b, loc, source, signals, bands):
    name = {2: "cca", 3: "uta", 4: "left" if loc == "IliacMid" else "aorta"}[b]
    _, r, h, young = geometry[b][name]
    a0 = math.pi*r*r
    c = math.sqrt(2*young*h/(3*rho*r))
    p = [v*1.e3 for v in signals[source, loc, "p_kpa"]]
    q = [v*1.e-6 for v in signals[source, loc, "q_ml_s"]]
    dr = [v*.001 for v in signals[source, loc, "dr_mm"]]
    if min(dr) <= -r or len(p) != samples[b]:
        raise ValueError("invalid reference radius or period")
    with TemporaryDirectory() as temp:
        folder = Path(temp)
        tree = folder/"tree.csv"
        tree.write_text("id,parent,length_m,area_m2,c_m_s,c_source,load_pa_s_m3\n"
                        f"probe,,0,{a0},{c},elastic,\n")
        signal = folder/"signals.csv"
        with signal.open("w", newline="") as f:
            writer = csv.writer(f)
            writer.writerow(["t", "probe_mid_p", "probe_mid_q", "probe_mid_area"])
            writer.writerows((j*.001, y, v, math.pi*(r+x)**2)
                             for j, (y, v, x) in enumerate(zip(p, q, dr)))
        result = []
        for band in bands:
            out = folder/str(band)
            subprocess.run([exe, tree, signal, out, "--wall-fit", "--rho", str(rho),
                            "--bins", str(band), "--timing-bound", str(BOUND)],
                           check=True, stdout=subprocess.DEVNULL)
            row, = read(out/"wall_fit.csv")
            def num(key):
                v = float(row[key])
                if not math.isfinite(v):
                    raise ValueError("nonfinite wall estimate")
                return v
            est = num("c_wall_m_s")
            mean_p, mean_dr = math.fsum(p)/len(p), math.fsum(dr)/len(dr)
            fitted = num("pressure_at_reference_pa")
            expected = mean_p-2*rho*est**2*mean_dr/r
            if (abs(fitted-expected) > 1.e-8 or not num("min_reference_pressure_pa")
                    <= fitted <= num("max_reference_pressure_pa")):
                raise ValueError("inconsistent reference pressure")
            result.append(dict(benchmark=b, site=loc, method=source, harmonics=band,
                               reference_c_m_s=c, fit_c_m_s=est, error_pct=100*(est/c-1),
                               reference_p_pa=diastole[b], fit_reference_p_pa=fitted,
                               reference_error_pa=fitted-diastole[b],
                               fixed_slope_error_pa=mean_p-2*rho*c*c*mean_dr/r-diastole[b],
                               wall_ms=1000*num("wall_time_s"),
                               residual_pct=100*num("relative_residual"), work_n=num("loop_work_n"),
                               bound_ms=1000*BOUND, min_wall_ms=1000*num("min_wall_time_s"),
                               max_wall_ms=1000*num("max_wall_time_s"),
                               loss_under_timing=row["loss_under_timing"]))
    return result


def run(exe, check, dest):
    records = []
    for b in (2, 3, 4):
        # Compare the two signals inside each published run. Cross-run
        # phase alignment is irrelevant to the regression.
        signals = measurements(b, raw=True)
        for loc in stations[b]:
            for source in ("3D", *methods):
                records.extend(case(exe, b, loc, source, signals, [PRIMARY] if check else BANDS))
    if check:
        reference = [row for row in read(ARCHIVE) if int(row["harmonics"]) == PRIMARY]
        if len(reference) != 35 or len(records) != len(reference):
            raise ValueError("incomplete elastic pressure-area controls")
        for d, ref in zip(records, reference):
            for k, v in d.items():
                if not (v == ref[k] if isinstance(v, str) else
                        math.isclose(v, float(ref[k]), rel_tol=1.e-9, abs_tol=1.e-8)):
                    raise ValueError(f"{d['benchmark']} {d['site']} {d['method']} {k} differs")
    else:
        dest.mkdir(parents=True)
        write(dest/ARCHIVE.name, records)
    print(len(records), "elastic wall comparisons")


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("wave", type=Path)
    group = parser.add_mutually_exclusive_group(required=True)
    group.add_argument("--check", action="store_true")
    group.add_argument("--out", type=Path)
    args = parser.parse_args()
    run(args.wave.resolve(), args.check, args.out)
