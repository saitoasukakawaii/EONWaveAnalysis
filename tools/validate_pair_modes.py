"""Check the distributed membrane against the independent matrix exponential."""
import argparse
import math
from pathlib import Path
import tempfile

import paired_case as c
from paired_model import Candidate, prepare, read, solve, wave, write

project = Path(__file__).resolve().parents[1]


def validate(exe, dest):
    reference = {}
    for r in read(project/"validation"/"paired-modes.csv"):
        reference.setdefault(r["channel"], {})[int(r["h"])] = complex(float(r["real"]), float(r["imag"]))
    if set(reference) != {*c.channels, "entry", "distal"}:
        raise ValueError("missing distributed reference")
    expected = {key: wave(terms) for key, terms in reference.items()}
    v = Candidate("16", 1., 1.)
    results, previous = [], {}
    for refinement in (1, 3, 5):
        folder = dest/str(refinement)
        prepare(folder, refinement)
        response = solve(exe, folder, v, refinement)
        links = read(folder/v.label()/"solve"/"link_cycle.csv")
        fields = response.waves.copy()
        for name in ("entry", "distal"):
            fields[name] = [float(row["exchange_m3_s"]) for row in links if row["id"] == name]
            if abs(response.volumes[name+"_net_m3"]-c.period*reference[name][0].real) > 1e-15:
                raise ValueError("wrong DC exchange")
        for key, curve in fields.items():
            if len(curve) != c.samples:
                raise ValueError("missing samples")
            error = math.sqrt(math.fsum((x-y)**2 for x, y in zip(curve, expected[key])) /
                              math.fsum(x*x for x in expected[key]))
            if not error < .002/refinement**2:
                raise ValueError("membrane discrepancy at "+key)
            order = ""
            if refinement > 1:
                before, value = previous[key]
                order = math.log(value/error)/math.log(refinement/before)
                if not 1.9 < order < 2.1:
                    raise ValueError("unexpected spatial order")
            previous[key] = refinement, error
            results.append(dict(pieces=c.cells*refinement, channel=key, relative_l2=error, order=order))
    write(dest/"summary.csv", results)
    print("Worst relative error on the fine mesh", max(v for _, v in previous.values()))


if __name__ == "__main__":
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("graph", type=Path)
    p.add_argument("output", type=Path, nargs="?")
    args = p.parse_args()
    if args.output:
        validate(args.graph, args.output)
    else:
        with tempfile.TemporaryDirectory() as tmp:
            validate(args.graph, Path(tmp)/"results")
