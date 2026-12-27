"""Rebuild all published ALE CSVs from the supplied integrals, without a 3D solver."""
import argparse
from math import isclose, isfinite
from pathlib import Path

from ale_ledger import calculate, read, write, prefixes
from audit_ale_power import audit
import audit_ale_energy as energy
import audit_ale_momentum as momentum
import audit_ale_weak as weak
import summarize_ale_graph as scores
import validate_ale_graph as network
import validate_ale_law as law
import validate_ale_local as local
import validate_ale_openings as ends
import validate_ale_order as order
import validate_ale_refinement as refinement
import validate_ale_spectrum as spectrum
import validate_ale_weights as weights


def replay(wave, graph, output, scipy=False):
    src = network.source
    output.mkdir(parents=True)

    def dest(name):
        return output/("ale-"+name+".csv")

    for prefix in ("", "extra-", "time-"):
        steps, cuts, pressure = (read(src/(prefix+k+".csv")) for k in ("steps", "cuts", "pressure"))
        write(dest(prefix+"ledger" if prefix else "volume"), calculate(steps))
        write(dest(prefix+"power"), audit(steps, cuts, pressure))
        for name, module in (("energy", energy), ("momentum", momentum), ("weak", weak)):
            write(dest(prefix+name), module.run(src, prefix))
    write(dest("order"), order.validate(src))
    write(dest("local"), local.validate(src))
    write(dest("weights"), weights.run())
    write(dest("spectrum"), [r for p in prefixes for r in spectrum.run(wave, p)])
    fits = [r for p in prefixes for r in law.study(wave, p, scipy)]
    write(dest("law"), fits)
    write(dest("law-transfer"), list(law.transfer([r for r in fits if r["family"] in network.main.values()])))
    network.run(graph, dest("graph"))
    ends.run(graph, dest("ends"))
    write(dest("graph-summary"), scores.run(output))
    for name, rows in refinement.run(graph=graph, late=True).items():
        write(dest(name), rows)


def agree(key, a, b):
    # Keep labels, local permutations (including leading zeros), empty
    # values, counts, and identical rational brackets exact.
    if a == b:
        return True
    if key in {"order", "entry_weight_low", "entry_weight_high", "profile"}:
        return False
    try:
        x, y = float(a), float(b)
    except (TypeError, ValueError):
        return False
    if not (isfinite(x) and isfinite(y)):
        return False
    floor = 1.e-10
    for suffix, tol in (("_m3", 1.e-20), ("_m3_s", 1.e-18), ("_w", 1.e-19),
                        ("_n", 1.e-18), ("_m2", 1.e-18), ("_ml", 1.e-11)):
        if key.endswith(suffix):
            floor = tol
            break
    return isclose(x, y, rel_tol=1.e-8, abs_tol=floor)


def compare(folder, archive):
    def files(path):
        return {p.name for p in path.glob("ale-*.csv")}

    names = files(folder)
    if not names or names != files(archive):
        raise ValueError(f"mismatched output set {sorted(names ^ files(archive))}")
    total = 0
    for name in sorted(names):
        actual, expected = read(folder/name), read(archive/name)
        if not actual or len(actual) != len(expected) or list(actual[0]) != list(expected[0]):
            raise ValueError("table dimensions or columns differ in "+name)
        for i, (a, b) in enumerate(zip(actual, expected), 2):
            if None in a or None in b or None in a.values() or None in b.values():
                raise ValueError(f"incomplete record in {name} line {i}")
            for key, val in a.items():
                if not agree(key, val, b[key]):
                    raise ValueError(f"{name} line {i}, {key}: observed {val}, expected {b[key]}")
        total += len(actual)
    print(f"Verified {total} rows in {len(names)} tables")


if __name__ == "__main__":
    cli = argparse.ArgumentParser(description=__doc__)
    cli.add_argument("wave", type=Path)
    cli.add_argument("graph", type=Path)
    cli.add_argument("output", type=Path, help="fresh directory")
    cli.add_argument("--scipy", action="store_true", help="also test every fit with scipy.optimize.nnls")
    cli.add_argument("--check", action="store_true", help="compare every field with validation/ale-*.csv")
    args = cli.parse_args()
    replay(args.wave.resolve(), args.graph.resolve(), args.output, args.scipy)
    if args.check:
        compare(args.output, Path(__file__).resolve().parents[1]/"validation")
