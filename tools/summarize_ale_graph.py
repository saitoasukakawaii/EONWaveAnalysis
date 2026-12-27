"""Summarize case-level pressures and opening-level transport without double-counting cuts."""
import argparse
import math
from pathlib import Path
from statistics import mean

from ale_ledger import read, write
from validate_ale_graph import main


def summary(rows):
    cases = {(c,h) for c in main for h in ("proximal","distal") if c!="sealed_"+h}
    groups = {}
    for r in rows:
        key = tuple(r[k] for k in ("rule","graph_steps","harmonics","profile","cd"))+(r.get("correction","tube"),)
        sample = (r["case"],r["opening"])
        group = groups.setdefault(key,{})
        if (sample in group or sample not in cases or main[sample[0]]!=r["family"] or
                r["native_steps"]!="20" or r["direction_3d"] not in {"forward","reverse","unresolved"}):
            raise ValueError("duplicate or unpaired case")
        group[sample] = r
    if not groups:
        raise ValueError("empty graph study")
    for settings,group in groups.items():
        if group.keys()!=cases:
            raise ValueError("expected eight cases and fifteen open ports")
        ports = list(group.values())
        # dp_rms_error_pa is the same 12-station RMS on both rows for
        # the same case. Count each case exactly once, sealed or open.
        distal = [group[c,"distal"] for c in main]
        if any(r["dp_rms_error_pa"]!=group[r["case"],"distal"]["dp_rms_error_pa"] for r in ports):
            raise ValueError("inconsistent station RMS")
        known = [r for r in distal if r["direction_3d"]!="unresolved"]
        wrong = [r["case"] for r in known if r["direction_3d"]!=r["direction_graph"]]
        def both(measure):
            return mean(measure(r,side) for r in ports for side in ("entry","exit"))
        def pair_mean(k):
            return both(lambda r,s:float(r[s+"_"+k]))
        result = dict(zip(("rule","graph_steps","harmonics","profile","cd","correction"),settings))
        result.update(cases=len(distal),openings=len(ports),
                      dp_pa=mean(float(r["dp_rms_error_pa"]) for r in distal),
                      flow_ml_s=pair_mean("end_rms_ml_s"),
                      net_ml=both(lambda r,s:abs(float(r["graph_net_ml"])-float(r[s+"_net_ml"]))),
                      known_distal=len(known),mismatches=len(wrong),mismatch_cases="|".join(wrong),
                      local_station_pa="",local_aperture_pa="")
        if "correction" in ports[0]:
            result.update(local_station_pa=pair_mean("station_rms_pa"),
                          local_aperture_pa=pair_mean("aperture_rms_pa"))
        if not all(math.isfinite(x) and x>=0 for x in result.values() if isinstance(x,float)):
            raise ValueError("nonfinite error or negative RMS")
        yield result


def run(folder):
    base,ends = [list(summary(read(folder/("ale-"+name+".csv")))) for name in ("graph","ends")]
    if len(base)!=37 or len(ends)!=36:
        raise ValueError("incomplete parameter sweep")
    repeated = [r for r in ends if r["correction"]=="tube"]
    for row in repeated:
        old, = [r for r in base if all(r[k]==row[k] for k in ("rule","graph_steps","profile","cd"))]
        if any(row[k]!=v for k,v in old.items() if not k.startswith("local_")):
            raise ValueError("inconsistent baseline between sweeps")
    return [r for r in base if not (r["rule"]=="be" and r["graph_steps"]=="20")]+ends


if __name__=="__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("output",type=Path,nargs="?")
    parser.add_argument("--source",type=Path,default=Path(__file__).resolve().parents[1]/"validation")
    args = parser.parse_args()
    results = run(args.source)
    print(len(results),"unique comparisons")
    if args.output:
        write(args.output,results)
