"""Compare the same material and physical faces across even local permutations."""
import argparse
import math
from pathlib import Path

from ale_ledger import groups, read, write
from audit_ale_energy import report
from audit_ale_power import audit
from audit_ale_weak import compare
from validate_ale_refinement import index,source


def validate(folder,tests=("true_branch","reference")):
    original = "tbad-yz-check"
    expected = {"cycle":"1203","v0":"3210","v1":"2301","v2":"1032",
                "regular-original":"0123","regular-v0":"3210",
                "symmetric-original":"0123","symmetric-v0":"3210"}
    checks = index(read(folder/"order-checks.csv"),("family","case"))
    if checks.keys()!={("relabel-"+label,case) for label in expected for case in tests}:
        raise ValueError("unexpected ordering test set")

    def tables(name):
        baseline = [row for row in read(folder/("extra-"+name+".csv"))
                    if row["family"]==original and row["case"] in tests]
        data = read(folder/("order-"+name+".csv"))
        if {(r["family"],r["case"]) for r in data}!=checks.keys():
            raise ValueError("unexpected or missing permutation series")
        return baseline+data

    inputs = index(tables("sources"),("family","case"))
    solvers = {inputs[original,case]["solver_sha256"] for case in tests}
    controls = {inputs["relabel-symmetric-original",case]["solver_sha256"] for case in tests}
    if len(solvers)!=1 or len(controls)!=1 or controls==solvers:
        raise ValueError("expected separate solver revisions for the metric control")
    steps,cuts,pressure,energy,weak = (tables(t) for t in ("steps","cuts","pressure","energy","weak"))
    forms = index(compare(steps,energy,weak))
    power = index(audit(steps,cuts,pressure))
    budgets = index(report(steps,cuts,pressure,energy))
    traces = groups(steps)
    if set(forms)!={(*key,hole) for key in inputs for hole in ("proximal","distal")}:
        raise ValueError("missing openings")
    rows = []
    for (family,case),src in inputs.items():
        variant = family.removeprefix("relabel-")
        part = variant.partition("-")[0]
        alternate = part in ("regular","symmetric")
        baseline = "relabel-"+part+"-original" if alternate else original
        ref = inputs[baseline,case]
        model = {"regular":"regular_tet","symmetric":"symmetric_vms"}.get(part,"svfsi_vms")
        if (src["solver_sha256"] not in (controls if part=="symmetric" else solvers) or
                (part=="symmetric" and src["input_sha256"]!=inputs[original,case]["input_sha256"]) or
                src["input_sha256"]!=ref["input_sha256"] or src["first"]!="80" or src["last"]!="100"):
            raise ValueError("changed solver, applied load or integration interval")
        if family==original:
            order,change,du,dp = "0123",0.,0.,0.
        else:
            r = checks[family,case]
            order = r["order"]
            change,du,dp = (float(r[k]) for k in ("metric_max_rel","velocity_l2_pct","max_pressure_pa"))
            if (r["baseline"]!=baseline or r["model"]!=model or order!=expected[variant] or
                    r["frame_hashes_sha256"]!=src["frame_hashes_sha256"] or
                    r["baseline_hashes_sha256"]!=ref["frame_hashes_sha256"] or
                    not all(0<=v<math.inf for v in (change,du,dp))):
                raise ValueError("unpaired permutation check")
        invariant = alternate or order.endswith("3")
        if invariant:
            if change>1.e-12 or du>1.e-6 or dp>1.e-6:
                raise ValueError("unexpected change with fixed metric")
        elif change<.1:
            raise ValueError("test did not exercise the fourth vertex")
        for hole in ("proximal","distal"):
            key = family,case,hole
            f,p,e = forms[key],power[key],budgets[key]
            base = baseline,case,hole
            trace,reference = traces[key],traces[base]
            if len(trace)!=20 or any(x["step"]!=y["step"] for x,y in zip(trace,reference)):
                raise ValueError("changed sampling grid")
            result = dict(case=case,opening=hole,model=model,order=order,family=family,baseline=baseline,
                          metric_max_rel=change,velocity_l2_pct=du,max_pressure_change_pa=dp,
                          raw_direction=f["raw_direction"],last_beat_change_ml=p["last_net_change_ml"],
                          total_nw=p["total_nw"],viscous_nw=e["viscous_nw"],stabilization_nw=f["stabilization_nw"],
                          peak_momentum_n=f["peak_momentum_n"],peak_continuity_m3_s=f["peak_continuity_m3_s"])
            for side in ("entry","exit"):
                raw,weak_flow = f[side+"_raw_ml"],f[side+"_weak_ml"]
                diff = raw-forms[base][side+"_raw_ml"]
                to_stock = raw-forms[original,case,hole][side+"_raw_ml"]
                delta = [(float(a[side+"_m3"])-float(b[side+"_m3"]))*1.e6/float(a["dt_s"])
                         for a,b in zip(trace,reference)]
                if invariant and (abs(diff)>1.e-8 or max(map(abs,delta))>1.e-7):
                    raise ValueError("opening waveform changed with fixed metric")
                result.update({side+"_raw_ml":raw,side+"_weak_ml":weak_flow,side+"_change_ml":diff,
                               side+"_vs_original_ml":to_stock,
                               side+"_rms_change_ml_s":math.sqrt(math.fsum(d*d for d in delta)/len(delta))})
            rows.append(result)
    return rows


if __name__=="__main__":
    cli = argparse.ArgumentParser(description=__doc__)
    cli.add_argument("output",nargs="?",type=Path)
    args = cli.parse_args()
    data = validate(source)
    print(len(data),"cycle comparisons with verified local connectivity")
    if args.output:
        write(args.output,data)
