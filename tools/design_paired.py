"""Choose a supplementary sensor by pairwise separation of predicted waveforms only."""
import argparse
from itertools import combinations
import math
from pathlib import Path

import paired_case as c
from paired_model import candidates, read_solution, write


def proposed():
    return [f"{kind}_{side}@{i}" for i in range(1, c.cells) for kind in "pq" for side in "TF"]


def distance(a, b, key):
    """Parseval distance, in units of the channel budget. Undriven bins may be absent."""
    left, right = a.spectra[key], b.spectra[key]
    total = math.fsum((2 if h else 1)*abs(left.get(h, 0.)-right.get(h, 0.))**2
                      for h in left.keys() | right.keys())
    return math.sqrt(total)/c.budget[key[0]]


def design(templates):
    # Do not compare two nuisance parameters at the same site. Distinguishing
    # the physical site is the objective, not estimating all parameters.
    pairs = [(a, b) for a, b in combinations(templates, 2) if a.site != b.site]

    def distances(key):
        return [distance(templates[a], templates[b], key) for a, b in pairs]

    prior = [max(v) for v in zip(*(distances(k) for k in c.layouts["extended"]))]

    def score(key, values):
        critical = min(range(len(values)), key=values.__getitem__)
        a, b = pairs[critical]
        # A distance > 2 rules out simultaneous compatibility at unit
        # tolerance by the triangle inequality. No noise model is needed.
        return dict(sensor=key, minimum=values[critical], overlap=sum(x <= 2 for x in values),
                    comparisons=len(pairs), critical_a=a.label(), critical_b=b.label())

    rows = [score(k, [max(x, y) for x, y in zip(prior, distances(k))]) for k in proposed()]
    # Maximize worst separation. Then minimize the number of overlapping
    # pairs. Round-off in an inactive channel must not break a tie.
    rows.sort(key=lambda r: (-round(r["minimum"], 10), r["overlap"], r["sensor"]))
    return [score("none", prior), *rows]


def run(folder, dest, refinement):
    responses = {k: read_solution(folder/k.label()/"solve", refinement, proposed(), spectra_only=True)
                 for k in candidates(True)}
    rows = design(responses)
    write(dest, rows)
    print(rows[0])
    print(rows[1])


if __name__ == "__main__":
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("candidates", type=Path)
    p.add_argument("output", type=Path)
    p.add_argument("--refinement", type=int, default=1)
    args = p.parse_args()
    run(args.candidates, args.output, args.refinement)
