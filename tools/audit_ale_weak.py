"""Reconcile raw moving-volume balances with nodal weak moments on two independent sides."""
import argparse
import math
from pathlib import Path

from ale_ledger import groups, read, summarize, write


def compare(steps, energy, moments):
    data, work, patch = (groups(r) for r in (steps,energy,moments))
    if not data or data.keys()!=work.keys() or data.keys()!=patch.keys():
        raise ValueError("missing nodal balance or energy series")
    results = []
    for key,history in data.items():
        raw = summarize(history)
        if len(patch[key])!=len(history) or len(work[key])!=len(history):
            raise ValueError("incomplete patch series")
        estimates = []
        size,free = (int(patch[key][0][k]) for k in ("patch_cells","free_nodes"))
        for step,energy_row,row in zip(history,work[key],patch[key]):
            if (any(step[k]!=r[k] for k in ("step","phase_s","dt_s") for r in (energy_row,row)) or
                    int(row["patch_cells"])!=size or int(row["free_nodes"])!=free or
                    size<=int(step["cells"]) or free<int(step["entry_interior"])+int(step["exit_interior"])):
                raise ValueError("inconsistent patch or time level")
            w = {k:float(x) for k,x in row.items() if k.endswith(("_w","_n","_m3_s","_m3"))}
            e = {k:float(x) for k,x in energy_row.items() if k.endswith("_w")}
            if not all(map(math.isfinite,[*e.values(),*w.values()])) or min(
                    w["max_momentum_n"],w["max_continuity_m3_s"],w["grad_div_w"],w["fine_w"],
                    w["coarse_momentum_n"],w["coarse_continuity_m3_s"])<0:
                raise ValueError("invalid weak terms")
            # No residual is distributed between cuts. The two corrections
            # use *only* the adjacent lumen elements and pressure-test rows.
            entry = float(step["entry_m3"])+w["entry_outer_m3"]
            exit_volume = float(step["exit_m3"])+w["exit_outer_m3"]
            residual = float(step["dv_m3"])-entry+exit_volume+float(step["wall_m3"])
            delta = residual-float(step["geometry_m3"])-w["mass_residual_m3"]
            pair = max(abs(w[s+"_outer_m3"]-w[s+"_inner_m3"]) for s in ("entry","exit"))
            boundary = math.fsum(e[k+"_w"] for k in ("relative_cut","relative_wall","mesh_pressure",
                                                       "traction_cut","traction_wall"))
            change = w["weak_cut_w"]+w["weak_wall_w"]-boundary
            difference = e["imbalance_w"]-change+w["stabilization_w"]-w["free_residual_w"]
            if abs(delta)>1.e-20 or abs(difference)>1.e-17:
                raise ValueError("weak and strong balances disagree")
            # Loose absolute checks on this SI dataset, separate from the
            # algebraic identities. These do not set the sign tolerance.
            if w["max_momentum_n"]>1.e-10 or w["max_continuity_m3_s"]>1.e-12 or pair>1.e-13:
                raise ValueError("excessive residual across neighboring cells")
            estimates.append(dict(dt=float(step["dt_s"]),entry_m3=entry,exit_m3=exit_volume,
                                  mass_error_m3=abs(delta),work_error_w=abs(difference),pair_m3=pair,
                                  surface_work_w=boundary,traction_change_w=change,imbalance_w=e["imbalance_w"],**w))

        def mean_power(k):
            return 1.e9*math.fsum(r[k+"_w"]*r["dt"] for r in estimates)/.8

        def sum_ml(k):
            return 1.e6*math.fsum(r[k+"_m3"] for r in estimates)

        def peak(k):
            return max(abs(r[k]) for r in estimates)

        details = {}
        for side in ("entry","exit"):
            details[side+"_raw_ml"] = 1.e6*raw[side+"_net_m3"]
            details[side+"_weak_ml"] = sum_ml(side)
            details[side+"_divergence_ml"] = sum_ml(side+"_divergence")
            details[side+"_subscale_ml"] = sum_ml(side+"_outer")-sum_ml(side+"_divergence")
            details[side+"_weak_gross_ml"] = 1.e6*math.fsum(abs(r[side+"_m3"]) for r in estimates)
        for term in ("imbalance","surface_work","weak_cut","weak_wall","traction_change","stabilization",
                     "grad_div","fine","free_residual"):
            details[term+"_nw"] = mean_power(term)
        for term in ("max_momentum_n","max_continuity_m3_s","coarse_momentum_n","coarse_continuity_m3_s",
                     "mass_error_m3","work_error_w","pair_m3","free_residual_w","pressure_test_w"):
            details["peak_"+term.removeprefix("max_")] = peak(term)
        family,name,hole = key
        support = "interior" if min(raw["entry_interior"],raw["exit_interior"])>0 else "rim_only"
        results.append(dict(family=family,case=name,opening=hole,steps=len(history),
                            patch_cells=size,free_nodes=free,cut_support=support,
                            raw_direction=raw["direction"],**details))
    return results


def run(folder,prefix):
    return compare(*(read(folder/(prefix+k+".csv")) for k in ("steps","energy","weak")))


if __name__=="__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("folder",type=Path)
    parser.add_argument("output",type=Path)
    parser.add_argument("--prefix",default="")
    args = parser.parse_args()
    records = run(args.folder,args.prefix)
    write(args.output,records)
    print(len(records),"local weak balances,",sum(r["cut_support"]=="rim_only" for r in records),"rim-only cuts")
