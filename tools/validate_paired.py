"""Verify the paired opening sweep with fixed training sites and a held-out veto."""
import argparse
from collections import Counter
import math
from pathlib import Path
import random
import tempfile

import paired_case as c
from fit_paired import assess, discrepancy, measurements, train
from paired_model import Candidate, candidates, prepare, read, read_solution, solve, sweep, wave, write
from profile_paired import extra, sensors


root = Path(__file__).resolve().parents[1]
example = root/"examples"/"paired"
layouts = {**c.layouts, "augmented": sensors}
targets = {"site12": "12", "site14": "14", "site16": "16", "site18": "18",
           "closed": "absent", "between": "15", "orifice": "16"}


def perturb(data, case, draw, level):
    # Freeze noise across models, nested sensor sets and meshes. A constant
    # and independent sine/cosine components up to harmonic 7 are included.
    perturbed = {}
    for key, values in data.items():
        rng = random.Random(f"paired-v1/{case}/{draw}/{key}")
        error = wave({0: rng.gauss(0., 1.),
                      **{h: complex(rng.gauss(0., .5), rng.gauss(0., .5)) for h in range(1, 8)}})
        scale = c.budget[key[0]]*level/math.sqrt(math.fsum(x*x for x in error)/len(error))
        perturbed[key] = [v+scale*e for v, e in zip(values, error)]
    return perturbed


def trial(data, templates, tolerances):
    # Share discrepancies across layouts. The two held channels are only
    # consulted in assess(), after the ranking has been frozen.
    scores = {key: {k: discrepancy(data, r.waves, key) for k, r in templates.items()} for key in sensors}
    held = {k: data[k] for k in c.held}
    for family, nonlinear in [("linear", False), ("combined", True)]:
        keys = [k for k in templates if nonlinear or not k.orifice]
        for layout, active in layouts.items():
            ranking = sorted(((max(scores[key][k] for key in active), k) for k in keys),
                             key=lambda row: (row[0], row[1].label()))
            for tolerance in tolerances:
                result = assess(ranking, tolerance, templates, held)
                yield dict(family=family, layout=layout, tolerance=tolerance, **result)


def noise(groups, templates, draws):
    rows = []
    for (case, n), data in groups.items():
        if n not in (4, 5) or case not in targets:
            continue
        for level in (.5, 1.):
            results = {}
            for i in range(draws):
                obs = perturb(data, case, i, level)
                for r in trial(obs, templates, [1.]):
                    key = r["family"], r["layout"]
                    counts = results.setdefault(key, Counter())
                    if r["accepted_site"]:
                        counts["correct" if r["accepted_site"] == targets[case] else "wrong"] += 1
                    else:
                        counts[r["status"]] += 1
            for (family, layout), counts in results.items():
                if sum(counts.values()) != draws:
                    raise ValueError("missing trials")
                rows.append(dict(case=case, refinement=n, noise_budget=level, family=family,
                                 layout=layout, draws=draws, correct=counts["correct"], wrong=counts["wrong"],
                                 unresolved=counts["unresolved"], model_mismatch=counts["model_mismatch"],
                                 held_out_mismatch=counts["held_out_mismatch"]))
    return rows


def convergence(exe, dest, data):
    responses, rows = {}, []
    case = Candidate("16", 1., 1., True)
    for high in (7, 15, 31, 63):
        directory = dest/f"band{high}"
        prepare(directory, 1)
        result = solve(exe, directory, case, 1, high, extra)
        responses[high] = result
        folder = directory/case.label()/"solve"
        summary = read(folder/"orifices.csv")
        if any(float(r["projected_error_pa"]) > 1.e-6 or float(r["relative_flow_residual"]) > 1.e-9
               for r in summary):
            raise ValueError("failed projection")
        # Independent reconstruction includes the undriven harmonics.
        p = [float(r["p_pa"]) for r in read(folder/"node_cycle.csv") if r["node"] == "T0"]
        if discrepancy({"p_T0": p}, result.waves, "p_T0") > 1.e-10:
            raise ValueError("missing response harmonics")
        rows.append(dict(harmonics=high, omitted_rms_pa=max(float(r["omitted_rms_pa"]) for r in summary),
                         projected_error_pa=max(float(r["projected_error_pa"]) for r in summary),
                         quadratic_w=sum(float(r["mean_quadratic_w"]) for r in summary),
                         net_entry_m3=result.volumes["entry_net_m3"],
                         training_max=max(discrepancy(data, result.waves, k) for k in sensors),
                         held_out_max=max(discrepancy(data, result.waves, k) for k in c.held)))
    for row in rows:
        trial_result = responses[row["harmonics"]]
        row["max_change_budgets"] = max(discrepancy(trial_result.waves, responses[63].waves, k)
                                         for k in trial_result.waves)
    if any(a["omitted_rms_pa"] <= b["omitted_rms_pa"] for a, b in zip(rows, rows[1:])):
        raise ValueError("omitted pressure fails to fall on increasing the bandwidth")
    if rows[1]["max_change_budgets"] > .01:
        raise ValueError("insufficient harmonics for sensor study")
    return rows


def check(groups, templates, rows):
    if len(templates) != 78 or not all((case, n) in groups for case in targets for n in (2, 3, 4, 5)):
        raise ValueError("incomplete paired experiment")
    results = {(r["case"], r["refinement"], r["family"], r["layout"]): r
               for r in rows if r["tolerance"] == 1.}
    for n in (2, 4):
        def at(case, layout, family="combined"):
            return results[case, n, family, layout]
        for case, target in targets.items():
            if at(case, "inlet")["status"] != "unresolved":
                raise ValueError("an inlet pressure trace alone should not identify a site")
            if case != "between" and at(case, "augmented")["accepted_site"] != target:
                raise ValueError("unexpected result for "+case)
        if at("orifice", "paired", "linear")["accepted_site"] != "12":
            raise ValueError("lost linear-model false positive control")
        if at("orifice", "extended")["compatible_sites"] != "14|16":
            raise ValueError("a tied site must remain undecided")
        if at("between", "augmented")["accepted_site"] != "16":
            raise ValueError("lost off-grid false positive control")
    for n in (3, 5):
        if any(results[k, n, "combined", "augmented"]["status"] != "model_mismatch" for k in targets):
            raise ValueError("cell coupling mismatch was not detected")
    obs = groups["orifice", 4]
    ranking = train({k: obs[k] for k in sensors}, templates, sensors)
    veto = assess(ranking, 1., templates, {k: [1.e3]*c.samples for k in c.held})
    ref = results["orifice", 4, "combined", "augmented"]
    if (veto["status"] != "held_out_mismatch" or veto["accepted_site"] or
            any(veto[k] != ref[k] for k in ("training_max", "representative", "compatible_sites"))):
        raise ValueError("the holdout veto modified the ranking")
    for keys in [c.held, (), ("p_T0", "p_T0")]:
        try:
            train(obs, templates, keys)
        except ValueError:
            continue
        raise ValueError("invalid training set was accepted")
    noise_test = perturb(obs, "orifice", 0, .5)
    if any(abs(discrepancy(noise_test, obs, key)-.5) > 1.e-10 for key in obs):
        raise ValueError("noise normalization failed")


def validate(exe, output, draws, cache, refinement, challenge):
    data = measurements(example/"observations.csv", extra)
    if challenge:
        additional = measurements(challenge, extra)
        if set(additional) & set(data):
            raise ValueError("duplicate observation identities")
        data.update(additional)
    if cache:
        templates = {v: read_solution(cache/v.label()/"solve", refinement, extra) for v in candidates(True)}
    else:
        templates = sweep(exe, output/"candidates", refinement, True, 15, extra)
    rows = [dict(case=case, refinement=n, **r) for (case, n), obs in data.items()
            for r in trial(obs, templates, [.5, 1., 2.])]
    check(data, templates, rows)
    write(output/"selection.csv", rows)
    write(output/"band.csv", convergence(exe, output, data["orifice", 4]))
    if draws > 0:
        write(output/"noise.csv", noise(data, templates, draws))
    print(len(data), "native cases and meshes,", len(templates), "templates,", draws, "draws per level")


if __name__ == "__main__":
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("graph", type=Path)
    p.add_argument("output", type=Path, nargs="?")
    p.add_argument("--draws", type=int)
    p.add_argument("--candidates", type=Path)
    p.add_argument("--challenge", type=Path)
    p.add_argument("--refinement", type=int, default=1)
    args = p.parse_args()
    if args.output:
        args.output.mkdir(parents=True)
        validate(args.graph, args.output, 32 if args.draws is None else args.draws,
                 args.candidates, args.refinement, args.challenge)
    else:
        with tempfile.TemporaryDirectory() as tmp:
            validate(args.graph, Path(tmp), 1 if args.draws is None else args.draws,
                     args.candidates, args.refinement, args.challenge)
