"""Scan a denser spatial grid before interpreting a unique coarse grid site."""
import argparse
from dataclasses import asdict
from pathlib import Path
import tempfile

import paired_case as c
from fit_paired import assess, measurements, train
from paired_model import Candidate, Response, prepare, read, solve, wave, write


extra = ("q_T@15",)
sensors = (*c.layouts["extended"], *extra)


def grid(refinement):
    # Include the original candidate positions. Exclude flow sensor
    # locations at which a hydraulic jump has no single point value.
    c.cell(0, refinement)
    for nonlinear in [False, True]:
        for cf in c.compliance_factors:
            yield Candidate("absent", 0., cf, nonlinear)
            for j in range(c.cell(11, refinement), c.cell(19, refinement)+1):
                x = 1000*c.length*(j+.5)/(refinement*c.cells)
                if any(abs(x-p) < 1.e-8 for p in (162., 180., 210., 234.)):
                    continue
                site = f"x{x:.10g}"
                for rf in c.resistance_factors:
                    yield Candidate(site, rf, cf, nonlinear)


def generate(exe, dest, refinement, high):
    rows = []
    for i, k in enumerate(grid(refinement)):
        with tempfile.TemporaryDirectory(dir=dest.parent) as tmp:
            folder = Path(tmp)/"model"
            prepare(folder, refinement)
            result = solve(exe, folder, k, refinement, high, extra)
        for channel, spectrum in result.spectra.items():
            for h, v in spectrum.items():
                rows.append(dict(**asdict(k), channel=channel, h=h, real=v.real, imag=v.imag,
                                 distal_net_m3=result.volumes.get("distal_net_m3", 0.)))
        if i % 30 == 0:
            print(i+1, k.label(), flush=True)
    write(dest, rows)


def load(path, refinement, high):
    spectra = {}
    for row in read(path):
        k = Candidate(row["site"], float(row["resistance"]), float(row["compliance"]),
                      {"True": True, "False": False}[row["orifice"]])
        v = float(row["distal_net_m3"])
        data = spectra.setdefault(k, Response({}, {"distal_net_m3": v}, {}))
        terms = data.spectra.setdefault(row["channel"], {})
        h = int(row["h"])
        if h in terms or v != data.volumes["distal_net_m3"]:
            raise ValueError("conflicting templates")
        terms[h] = complex(float(row["real"]), float(row["imag"]))
    if spectra.keys() != set(grid(refinement)):
        raise ValueError("incomplete spatial sweep")
    for k, result in spectra.items():
        if result.spectra.keys() != set(c.channels+extra):
            raise ValueError("incomplete sensor set")
        for key, terms in result.spectra.items():
            expected = set(range(high+1)) if k.orifice else set(c.drive)
            if terms.keys() != expected:
                raise ValueError("incomplete spectrum")
            result.waves[key] = wave(terms)
    return spectra


def profile(groups, templates):
    rows = []
    for (case, n), data in groups.items():
        ranking = train({k: data[k] for k in sensors}, templates, sensors)
        for tol in (.5, 1., 2.):
            result = assess(ranking, tol, templates, {k: data[k] for k in c.held})
            x = {k.position_mm() for score, k in ranking if score <= tol}
            no_tear = None in x
            x.discard(None)
            rows.append(dict(case=case, refinement=n, tolerance=tol, includes_absence=no_tear,
                             positions_mm="|".join(f"{z:g}" for z in sorted(x)),
                             **{k: v for k, v in result.items() if k != "compatible_sites"}))
    return rows


if __name__ == "__main__":
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("graph", type=Path)
    p.add_argument("measurements", type=Path)
    p.add_argument("output", type=Path)
    p.add_argument("--refinement", type=int, default=3)
    p.add_argument("--harmonics", type=int, default=15)
    p.add_argument("--templates", type=Path, help="reuse spectra generated with identical settings")
    args = p.parse_args()
    args.output.mkdir(parents=True)
    cache = args.templates
    if not cache:
        cache = args.output/"templates.csv"
        generate(args.graph, cache, args.refinement, args.harmonics)
    responses = load(cache, args.refinement, args.harmonics)
    observations = measurements(args.measurements, extra)
    write(args.output/"profile.csv", profile(observations, responses))
