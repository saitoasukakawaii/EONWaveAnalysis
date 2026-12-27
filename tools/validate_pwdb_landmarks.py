"""Audit Table A3 fiducials and alternative preprocessing on the complete PWDB v0.2.0."""
import argparse
import math
from pathlib import Path
from zipfile import ZipFile

import numpy as np

from audit_pwdb import analyze, output, rate, samples, tolerance, verify_inputs
from pwdb_cohort import SITES, read_table, reference

RULES = {"raw":("--a3",),"d4":("--a3-d4",),"indexed":("--a3-d4-index",),"archive":("--a3-archive",)}
METHODS = {**RULES,"kaiser":("--a3-kaiser",),
           **{f"bw{f}":("--a3-butterworth",str(f)) for f in (12,16.75,22)}}
POINTS = ("origin","peak","ms","a","b","c","d","e","p1in","p1pk","p2in","p2pk")
STATES = ("resolved","flat","short_cycle","repeated_cycle","rise_order","no_a","no_b",
          "no_p1in","no_e","no_c","no_p2in","pair_order")


def values(rows,key):
    return np.array([float(r[key]) if r[key] else np.nan for r in rows])


def observations(site,refs,ids,n):
    def ref(key):
        return np.array([reference(refs[i],site,key) for i in ids])
    target = 100*ref("AP")/ref("PP")
    good = np.isfinite(target)
    mismatch = abs(ref("P2pk")-ref("P1in")-ref("AP"))>tolerance
    return dict(n=n,age=np.array([int(refs[i]["Age"]) for i in ids]),
                target=target,valid=good,mismatch=mismatch & good,
                **{k.lower():ref(k+"_T") for k in ("Pms","Psys","P1in","P1pk","P2pk")})


def check(rows,p,n,method):
    # The landmark code never sees reference pressures or times.
    mask = np.array([r["a3_status"]=="resolved" for r in rows])
    via = "raw" if method in RULES else ("kaiser2" if method=="kaiser" else "butterworth4")
    fallback = {"d4":"d4","indexed":"d4_index","archive":"archive"}.get(method,"d3")
    allowed = ("","d1","d4","last_d4") if method=="archive" else ("","d1","last_d1",fallback[:2])
    if any(r["a3_filter"]!=via or r["a3_status"] not in STATES or r["a3_p1_fallback"]!=fallback or
           r["a3_p1_method"] not in allowed for r in rows):
        raise ValueError("unexpected state or preprocessing")
    cutoff = values(rows,"a3_cutoff_hz")
    if via=="raw":
        if not np.isnan(cutoff).all():
            raise ValueError("unexpected filter")
    elif not np.allclose(cutoff,16.20006999926327 if method=="kaiser" else float(method[2:]),
                         rtol=0,atol=1.e-10):
        raise ValueError("incorrect cutoff")
    times = {}
    for name in POINTS:
        t = values(rows,"a3_"+name+"_s")
        times[name] = t
        if (not np.isfinite(t[mask]).all() or np.any((t<0)|(rate*t>=n)) or
                not np.allclose(t*rate,np.rint(t*rate),atol=1.e-9,rtol=0,equal_nan=True)):
            raise ValueError("invalid landmark "+name)
    ap,ai = values(rows,"a3_ap_mmhg"),values(rows,"a3_aix_ratio")
    for v in (ap,ai,times["p1pk"],times["p2pk"]):
        if not np.array_equal(mask,np.isfinite(v)):
            raise ValueError("inconsistent missing field")
    loc = lambda key: np.rint(times[key][mask]*rate).astype(int)
    idx = np.flatnonzero(mask)
    direct = p[idx,loc("p2pk")]-p[idx,loc("p1in")]
    pp = np.nanmax(p,axis=1)-np.nanmin(p,axis=1)
    if (not np.allclose(direct,ap[mask],rtol=0,atol=1.e-9) or
            not np.allclose(direct/pp[mask],ai[mask],rtol=0,atol=1.e-10)):
        raise ValueError("AP must use original samples and the original pulse range")
    return dict(status=np.array([r["a3_status"] for r in rows]),estimate=100*ai,
                p1_method=np.array([r["a3_p1_method"] for r in rows]),
                **{k:times[v] for k,v in (("pms","ms"),("psys","peak"),("p1in","p1in"),
                                            ("p1pk","p1pk"),("p2pk","p2pk"))})


def mean(x):
    return float(np.mean(x)) if len(x) else ""


def p95(x):
    return float(np.sort(x)[math.ceil(.95*len(x))-1]) if len(x) else ""


def timing(data,pred,key,mask):
    # Compare timestamps in the exported frame with no inferred timing offset.
    u,v = pred[key][mask],data[key][mask]
    if not np.isfinite(v).all():
        raise ValueError("missing author time on comparison set")
    dt = np.abs(np.rint(rate*(u-v))).astype(int)
    return (1000/rate)*np.minimum(dt,data["n"][mask]-dt)


def summary(site,method,data,pred):
    good,missing = data["valid"],~np.isfinite(pred["estimate"])
    compare = good & ~missing
    error = pred["estimate"][compare]-data["target"][compare]
    mismatch = data["mismatch"][compare]
    absolute = abs(error)
    row = dict(site=site,method=method,records=len(good),valid=int(sum(good)),compared=len(error),
               ref_only=int(sum(good & missing)),estimate_only=int(sum(~good & ~missing)),
               neither=int(sum(~good & missing)),bias_pp=mean(error),mae_pp=mean(absolute),
               p95_pp=p95(absolute),max_pp=float(max(absolute)) if len(error) else "",
               mismatch=int(sum(mismatch)),consistent_mae_pp=mean(absolute[~mismatch]),
               mismatch_mae_pp=mean(absolute[mismatch]))
    steps = ("d1","d3","d4","last_d1","last_d4")
    for step in steps:
        row["using_"+step] = int(sum(pred["p1_method"][compare]==step))
    if sum(row["using_"+step] for step in steps)!=len(error):
        raise ValueError("missing P1in rule")
    for key in ("pms","psys","p1in","p1pk","p2pk"):
        dt = timing(data,pred,key,compare)
        row.update({key+"_exact":int(sum(dt==0)),key+"_mae_ms":mean(dt),key+"_p95_ms":p95(dt)})
    return row


def contrasts(site,data,methods):
    target = data["target"]
    est = {key:x["estimate"] for key,x in methods.items()}
    groups = {"strict":{"raw":est["raw"],"strict":data["strict"]},
              "candidate":{"raw":est["raw"],"candidate":data["candidate"]},
              "filters":{k:x for k,x in est.items() if k=="raw" or k not in RULES},
              "rules":{k:est[k] for k in RULES},
              "archive_vs_strict":{"archive":est["archive"],"strict":data["strict"]},
              "archive_vs_candidate":{"archive":est["archive"],"candidate":data["candidate"]}}
    for other,chosen in groups.items():
        mask = data["valid"] & np.logical_and.reduce([np.isfinite(x) for x in chosen.values()])
        for name,x in chosen.items():
            e = x[mask]-target[mask]
            yield dict(site=site,intersection=other,method=name,compared=len(e),bias_pp=mean(e),
                       mae_pp=mean(abs(e)),p95_pp=p95(abs(e)))


def stack(rows):
    return {k:np.concatenate([r[k] for r in rows]) for k in rows[0]}


def dispositions(site,key,data,x):
    for good in (True,False):
        status = x["status"][data["valid"]==good]
        yield dict(site=site,method=key,reference="valid" if good else "missing",
                   records=len(status),**{s:int(sum(status==s)) for s in STATES})


def validate(exe,source,dest,verify):
    verify_inputs(source)
    dest.mkdir(parents=True)
    refs = read_table(source/"pwdb_pw_indices.csv")
    metrics,pairs,states,ages = [],[],[],[]
    all_data,all_preds = [],[]

    def collect(site,data,pred):
        for key,x in pred.items():
            metrics.append(summary(site,key,data,x))
            states.extend(dispositions(site,key,data,x))
        pairs.extend(contrasts(site,data,pred))

    with ZipFile(source/"PWs_csv.zip") as z:
        for site in SITES:
            blob,ids,p,n = samples(z,site,refs)
            data = observations(site,refs,ids,n)
            base = analyze(exe,blob,ids,n)
            data["strict"] = 100*values(base,"aix_ratio")
            data["candidate"] = 100*values(base,"candidate_aix_ratio")
            pred = {}
            for name,options in METHODS.items():
                rows = analyze(exe,blob,ids,n,*options)
                if any(any(row[k]!=v for k,v in b.items()) for row,b in zip(rows,base)):
                    raise ValueError("option changed legacy results on "+site)
                pred[name] = check(rows,p,n,name)
            collect(site,data,pred)
            all_data.append(data)
            all_preds.append(pred)
            print("Checked",site,len(rows),flush=True)
    data = stack(all_data)
    pred = {key:stack([p[key] for p in all_preds]) for key in METHODS}
    collect("All",data,pred)
    for age in range(25,76,10):
        mask = data["age"]==age
        if sum(mask)!=729*len(SITES):
            raise ValueError("unexpected age group")
        sub = lambda obj:{k:v[mask] for k,v in obj.items()}
        for key in RULES:
            row = summary("All",key,sub(data),sub(pred[key]))
            ages.append(dict(age=age,**row))
    output(dest/"pwdb-a3.csv",metrics,verify)
    output(dest/"pwdb-a3-common.csv",pairs,verify)
    output(dest/"pwdb-a3-status.csv",states,verify)
    output(dest/"pwdb-a3-age.csv",ages,verify)
    for row in metrics[-len(METHODS):]:
        print(row["method"],row["compared"],row["mae_pp"])


if __name__=="__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("executable",type=Path)
    parser.add_argument("directory",type=Path)
    parser.add_argument("output",type=Path)
    parser.add_argument("--check",action="store_true")
    args = parser.parse_args()
    validate(args.executable.resolve(),args.directory,args.output,args.check)
