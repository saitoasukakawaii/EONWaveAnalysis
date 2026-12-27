"""Replay the crossed thickness and time refinements, independently of the FSI executable."""
import argparse
import math
from pathlib import Path

from ale_ledger import calculate, groups, read, write
from audit_ale_power import audit
from audit_ale_energy import report as budget
from audit_ale_weak import compare as weak_balance
from audit_ale_momentum import report as axial
from validate_ale_graph import main, source
from validate_ale_openings import study

cases = ("reference", "side_false", "side_true", "true_branch")
holes = ("proximal", "distal")
levels = {"check": 20, "time": 40, "80": 80}
spatial = {"yz": 1, "xyz": 2}


def index(rows, keys=("family", "case", "opening")):
    table = {tuple(r[k] for k in keys): r for r in rows}
    if not table or len(table) != len(rows):
        raise ValueError("empty or duplicate records")
    return table


def metadata(records, old, late):
    current = index(records, ("family", "case"))
    baseline = index(old, ("family", "case"))
    if len({r["solver_sha256"] for r in records}) != 1:
        raise ValueError("different solvers across refinements")
    expected = {}
    for name in cases:
        for axis, factor in spatial.items():
            base = current["tbad-"+axis+"-check", name]
            if axis == "yz" or name == "reference":
                prior = baseline[main[name] if axis == "yz" else "tbad-xyz", name]
                if any(base[k] != prior[k] for k in ("first", "last", "map_sha256", "input_sha256",
                                                     "frame_hashes_sha256", "sections_sha256")):
                    raise ValueError("repeated run differs from archive")
            for code, n in levels.items():
                if n == 80 and (not late or name not in ("true_branch", "side_true")):
                    continue
                family = f"tbad-{axis}-{code}"
                row = current[family, name]
                if (int(row["first"]) != 4*n or int(row["last"]) != 5*n or
                        row["map_sha256"] != base["map_sha256"]):
                    raise ValueError("changed map or number of cycles")
                expected[family, name] = n, factor
    if expected.keys() != current.keys():
        raise ValueError("unrecognized trajectory")
    return expected


def compare_tables(expected, steps, ports, sections, projected, energy, moments):
    ledgers, checks, projection = (index(x) for x in (calculate(steps), audit(steps, ports, sections), projected))
    work = index(budget(steps,ports,sections,energy))
    weak = index(weak_balance(steps,energy,moments))
    selected = {(f, case, hole) for f, case in expected for hole in holes}
    if not (selected == ledgers.keys() == checks.keys() == projection.keys() == work.keys() == weak.keys()):
        raise ValueError("unpaired opening histories")
    for r in steps:
        count, factor = expected[r["family"], r["case"]]
        if (abs(float(r["dt_s"])-.8/count) > 1.e-12 or int(r["cells"]) != 96*factor or
                int(r["entry_interior"]) != 9 or int(r["exit_interior"]) != 9):
            raise ValueError("unexpected space or time grid")
    rows = []
    for key, item in ledgers.items():
        power, proj, forms = checks[key], projection[key], weak[key]
        family, name, hole = key
        count, factor = expected[family, name]
        if (count != item["steps"] or count != int(proj["steps"]) or power["ref_y_mm"] != 7 or
                forms["cut_support"]!="interior" or forms["free_nodes"]!=9*(factor+1) or
                power["ref_z_mm"] != (14 if hole == "proximal" else 34) or
                not 0 <= float(proj["max_raw_difference_ml"]) < 1.e-13 or
                any(not math.isfinite(float(v)) for k, v in proj.items() if k.endswith("_ml"))):
            raise ValueError("inconsistent projection, geometry or independent check")
        raw = [power[s+"_net_ml"] for s in ("entry", "exit")]
        if any(abs(a-float(proj["raw_"+s+"_ml"])) > 1.e-13 for a, s in zip(raw, ("entry", "exit"))):
            raise ValueError("different raw flows")
        a, b = raw
        gross, limit = (item[k+"_m3"]*1.e6 for k in ("gross", "threshold"))
        drift = power["last_net_change_ml"]
        # Remaining signed volume on the weaker face after allowing for drift.
        margin = max(min(a, b), -max(a, b))-limit-drift
        shift = max(abs(float(proj["projected_"+s+"_ml"])-v) for s, v in zip(("entry", "exit"), raw))
        rows.append(dict(family=family, case=name, opening=hole, thickness_cells=factor,
                         steps=count, dt_ms=800/count, entry_ml=a, exit_ml=b, gross_ml=gross, limit_ml=limit,
                         last_beat_change_ml=drift, margin_ml=margin, margin_pct=100*margin/gross,
                         direction=item["direction"], projected_entry_ml=float(proj["projected_entry_ml"]),
                         projected_exit_ml=float(proj["projected_exit_ml"]), max_projected_change_ml=shift,
                         uniform_entry_ml=float(proj["uniform_entry_ml"]),
                         weak_entry_ml=forms["entry_weak_ml"],weak_exit_ml=forms["exit_weak_ml"],
                         imbalance_nw=forms["imbalance_nw"],traction_change_nw=forms["traction_change_nw"],
                         stabilization_nw=forms["stabilization_nw"],be_nw=work[key]["be_nw"],
                         viscous_nw=work[key]["viscous_nw"],
                         aperture_mean_pa=power["aperture_mean_pa"], station_mean_pa=power["station_mean_pa"],
                         dc_nw=power["dc_nw"], ac_nw=power["ac_nw"], nonuniform_nw=power["nonuniform_nw"],
                         total_nw=power["total_nw"]))
    return rows


def envelope(rows):
    """One sign must survive every input grid at both faces, including beat drift."""
    table = index(rows)
    for name in cases:
        for hole in holes:
            values = [r for r in rows if r["case"] == name and r["opening"] == hole]
            sign = {r["direction"] for r in values}
            margin = min(r["margin_pct"] for r in values)
            direction = next(iter(sign)) if margin > 0 and len(sign) == 1 else "unresolved"
            raw = [r[k+"_ml"] for r in values for k in ("entry", "exit")]
            alternate = [r[k+"_ml"] for r in values for k in ("projected_entry", "projected_exit", "uniform_entry")]
            weak = [r["weak_"+s+"_ml"] for r in values for s in ("entry","exit")]
            series = {axis: [table[f"tbad-{axis}-{code}", name, hole] for code in levels
                             if (f"tbad-{axis}-{code}", name, hole) in table] for axis in spatial}

            def gap(pair):
                return max(abs(pair[0][k]-pair[1][k]) for k in ("entry_ml", "exit_ml"))

            yield dict(case=name, opening=hole, grids=len(values), direction=direction,
                       min_margin_pct=margin, min_raw_ml=min(raw), max_raw_ml=max(raw),
                       min_projected_ml=min(alternate), max_projected_ml=max(alternate),
                       min_weak_ml=min(weak), max_weak_ml=max(weak),
                       max_weak_shift_ml=max(abs(x-y) for x,y in zip(weak,raw)),
                       max_projection_shift_ml=max(r["max_projected_change_ml"] for r in values),
                       max_limit_ml=max(r["limit_ml"] for r in values),
                       max_last_beat_change_ml=max(r["last_beat_change_ml"] for r in values),
                       peak_thickness_change_ml=max(map(gap, zip(*series.values()))),
                       peak_20_40_change_ml=max(gap(s[:2]) for s in series.values()),
                       peak_40_80_change_ml=max(gap(s[1:]) for s in series.values()) if len(values) == 6 else "",
                       min_power_nw=min(r["total_nw"] for r in values), max_power_nw=max(r["total_nw"] for r in values))


def run(out=None, graph=None, late=False):
    def load(table):
        return [r for prefix in (("extra-", "time-") if late else ("extra-",))
                for r in read(source/(prefix+table+".csv"))]
    expected = metadata(load("sources"), read(source/"sources.csv"), late)
    steps, pressure = load("steps"), load("pressure")
    cuts = load("cuts")
    rows = compare_tables(expected, steps, cuts, pressure, load("projection"),load("energy"),load("weak"))
    if len(axial(steps,cuts,load("momentum")))!=2*len(rows):
        raise ValueError("incomplete momentum comparisons")
    summary = list(envelope(rows))
    if len(summary) != 8 or any(r["direction"] != ("unresolved" if (r["case"], r["opening"]) ==
            ("true_branch", "distal") else "forward") for r in summary):
        raise ValueError("unexpected direction under refinement")
    print(len(rows), "cycles, unresolved over grids", [(r["case"], r["opening"]) for r in summary
                                                        if r["direction"] == "unresolved"])
    results = {"refinement":rows, "envelope":summary}
    if graph:
        pairs = [(case, family) for family, case in expected]
        records = list(study(graph, groups(steps), pressure, groups(cuts), pairs, ("2", "rectangular"),
                             ("tube", "both_short"), (0., .76)))
        if len(records) != 8*len(rows):
            raise ValueError("missing graph controls")
        results["matched"] = records
    if out is not None:
        out.mkdir(parents=True)
        for name,table in results.items():
            write(out/(name+".csv"),table)
    return results


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--out", type=Path)
    parser.add_argument("--graph", type=Path)
    parser.add_argument("--late", action="store_true", help="include the two cases with 80 steps")
    args = parser.parse_args()
    run(args.out, args.graph, args.late)
