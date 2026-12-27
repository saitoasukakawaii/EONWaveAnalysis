"""Resolve the pressure, acceleration, advection and stress terms for two aperture tests."""
import argparse
import math
from pathlib import Path

from ale_ledger import groups, read, summarize, write

terms = ("unsteady","transport","viscous","stabilization")


def report(steps,cuts,tests):
    histories,ports = groups(steps),groups(cuts)
    if not histories or ports.keys()!=histories.keys():
        raise ValueError("missing aperture")
    eligible = {k for k,rows in histories.items()
                if min(int(rows[0][s+"_interior"]) for s in ("entry","exit"))>0}
    if set(r["weight"] for r in tests)!={"flat","parabolic"}:
        raise ValueError("expected both axial tests")
    results = []
    for name in ("flat","parabolic"):
        data = groups(r for r in tests if r["weight"]==name)
        if data.keys()!=eligible:
            raise ValueError("missing test or rim-only opening")
        for key,group in data.items():
            ledger = summarize(histories[key])
            if len(group)!=len(ports[key]) or len(group)!=ledger["steps"]:
                raise ValueError("wrong sample count")
            fields = []
            for r,s,c in zip(group,histories[key],ports[key]):
                if (any(r[k]!=s[k] for k in ("step","dt_s","phase_s")) or
                        r["step"]!=c["step"] or r["phase_s"]!=c["phase_s"]):
                    raise ValueError("inconsistent momentum clock")
                values = {k:float(v) for k,v in r.items() if k.endswith(("_pa","_m","_m2","_s"))}
                measured = float(c["entry_pa"])-float(c["exit_pa"])
                total = math.fsum(values[k+"_pa"] for k in terms)
                error = total-values["driving_pa"]-values["free_residual_pa"]
                if (not all(map(math.isfinite,[measured,*values.values()])) or
                        min(values["test_area_m2"],values["support_m"],values["gap_m"])<=0 or
                        abs(measured-values["aperture_pa"])>1.e-11 or
                        abs(measured-values["sampling_pa"]-values["driving_pa"])>1.e-11 or
                        abs(error)>1.e-10 or abs(values["free_residual_pa"])>1.e-5):
                    raise ValueError("invalid pressure or force identity")
                fields.append(values)

            def avg(k):
                return math.fsum(r[k]*r["dt_s"] for r in fields)/.8

            family,case,hole = key
            row = dict(family=family,case=case,opening=hole,weight=name,steps=len(group),direction=ledger["direction"],
                       entry_net_ml=1.e6*ledger["entry_net_m3"],exit_net_ml=1.e6*ledger["exit_net_m3"],
                       test_area_mm2=1.e6*avg("test_area_m2"),gap_mm=1000*avg("gap_m"),support_mm=1000*avg("support_m"))
            for term in ("aperture","driving","sampling",*terms,"free_residual"):
                k = term+"_pa"
                row[k] = avg(k)
                row[term+"_rms_pa"] = math.sqrt(math.fsum(r[k]**2*r["dt_s"] for r in fields)/.8)
                if term in terms:
                    row[term+"_inside_pa"] = avg(term+"_inside_pa")
                    row[term+"_outside_pa"] = row[k]-row[term+"_inside_pa"]
            row["peak_residual_pa"] = max(abs(r["free_residual_pa"]) for r in fields)
            results.append(row)
    return results


def run(folder,prefix):
    return report(*(read(folder/(prefix+key+".csv")) for key in ("steps","cuts","momentum")))


if __name__=="__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("folder",type=Path)
    parser.add_argument("output",type=Path)
    parser.add_argument("--prefix",default="")
    args = parser.parse_args()
    records = run(args.folder,args.prefix)
    write(args.output,records)
    print(len(records),"axial momentum tests, peak residual (Pa)",max(r["peak_residual_pa"] for r in records))
