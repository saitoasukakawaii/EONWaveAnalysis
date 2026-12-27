"""Screen an explicit grid of opening locations using simultaneous waveform bounds."""
import argparse
import math
from pathlib import Path

import paired_case as c
from design_paired import proposed
from paired_model import read, sweep, write


def measurements(path, extra=()):
    groups = {}
    for r in read(path):
        identity = r["case"], int(r["refinement"])
        data = groups.setdefault(identity, {key: [] for key in (*c.channels, *extra)})
        j = len(data[c.channels[0]])
        if not math.isclose(float(r["phase_s"]), c.period*j/c.samples, rel_tol=0., abs_tol=1.e-12):
            raise ValueError("expected a half-open, synchronized cycle for "+str(identity))
        for key in data:
            v = float(r[key])
            if not math.isfinite(v):
                raise ValueError("non-finite waveform")
            data[key].append(v)
    if not groups or any(len(y) != c.samples for data in groups.values() for y in data.values()):
        raise ValueError("expected one complete cycle per case")
    return groups


def discrepancy(observed, predicted, key):
    """Waveform RMS in units of the stated channel budget."""
    a, b = observed[key], predicted[key]
    if len(a) != len(b) or len(a) != c.samples:
        raise ValueError("incomplete cycle")
    value = math.sqrt(math.fsum((x-y)**2 for x, y in zip(a, b))/len(a))/c.budget[key[0]]
    if not math.isfinite(value):
        raise ValueError("non-finite discrepancy")
    return value


def train(observed, templates, sensors):
    if not sensors or set(sensors) & set(c.held) or len(set(sensors)) != len(sensors):
        raise ValueError("invalid training set or overlap with held-out sites")
    if not templates:
        raise ValueError("empty candidate set")
    # Read only selected channels. Freeze the ranking before opening held data.
    return sorted(((max(discrepancy(observed, r.waves, k) for k in sensors), candidate)
                   for candidate, r in templates.items()), key=lambda row: (row[0], row[1].label()))


def assess(ranking, tolerance, templates, held):
    if not (math.isfinite(tolerance) and tolerance > 0):
        raise ValueError("expected a positive discrepancy tolerance")
    compatible = [candidate for score, candidate in ranking if score <= tolerance]
    locations = sorted({v.site for v in compatible})
    best, winner = ranking[0]
    alternate = min((v for v, candidate in ranking if candidate.site != winner.site), default="")
    # Evaluate the single predetermined representative. Held data may veto
    # a proposed site, never choose it or break a tie.
    held_error = max(discrepancy(held, templates[winner].waves, k) for k in c.held)
    if not locations:
        status = "model_mismatch"
    elif len(locations) > 1:
        status = "unresolved"
    elif held_error > tolerance:
        status = "held_out_mismatch"
    else:
        status = "unique_in_grid"
    volumes = [templates[v].volumes.get("distal_net_m3", 0.) for v in compatible]
    return dict(status=status, accepted_site=winner.site if status == "unique_in_grid" else "",
                compatible_sites="|".join(locations), compatible_count=len(compatible),
                representative=winner.label(), training_max=best, other_site_min=alternate,
                held_out_max=held_error, distal_min_m3=min(volumes, default=""),
                distal_max_m3=max(volumes, default=""))


def evaluate(groups, templates, dest, extra=()):
    outcomes, rankings = [], []
    layouts = c.layouts.copy()
    if extra:
        layouts["augmented"] = (*layouts["extended"], *extra)
    for (case, n), obs in groups.items():
        for name, sensors in layouts.items():
            ranking = train({k: obs[k] for k in sensors}, templates, sensors)
            for score, candidate in ranking:
                rankings.append(dict(case=case, refinement=n, layout=name, candidate=candidate.label(),
                                     site=candidate.site, resistance_factor=candidate.resistance,
                                     compliance_factor=candidate.compliance, orifice=candidate.orifice,
                                     training_max=score))
            for tolerance in (.5, 1., 2.):
                outcome = assess(ranking, tolerance, templates, {k: obs[k] for k in c.held})
                outcomes.append(dict(case=case, refinement=n, layout=name, tolerance=tolerance, **outcome))
    write(dest/"ranking.csv", rankings)
    write(dest/"selection.csv", outcomes)
    return outcomes


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("graph", type=Path)
    parser.add_argument("measurements", type=Path)
    parser.add_argument("output", type=Path)
    parser.add_argument("--refinement", default=1, type=int)
    parser.add_argument("--include-orifices", action="store_true")
    parser.add_argument("--harmonics", default=15, type=int)
    parser.add_argument("--extra", choices=proposed(), nargs="+", default=[])
    args = parser.parse_args()
    inputs = measurements(args.measurements, args.extra)
    args.output.mkdir(parents=True)
    responses = sweep(args.graph, args.output/"candidates", args.refinement,
                      args.include_orifices, args.harmonics, args.extra)
    evaluate(inputs, responses, args.output, args.extra)
