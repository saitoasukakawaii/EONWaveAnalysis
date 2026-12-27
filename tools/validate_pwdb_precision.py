"""Compare the same 500 Hz pressure beats in PWDB MAT and CSV with identical Table A3 rules."""
import argparse
import csv
import io
from pathlib import Path
from zipfile import ZipFile

import numpy as np

from audit_pwdb import analyze, output, rate, samples, verify_inputs
from pwdb_cohort import SITES, read_table, reference
from pwdb_mat import load_pressure, verify_mat, write_pressure
from validate_pwdb_landmarks import RULES, check, dispositions, mean, observations, p95, stack, summary


def compare_formats(z,site,ids,n,p):
    v = load_pressure(z,site)
    # The MAT cells have no explicit IDs. Verify every position against
    # the independent Subject Number column and five-significant-digit CSV.
    if (not np.array_equal(ids,np.arange(1,len(v)+1)) or
            not np.array_equal(n,np.array(list(map(len,v))))):
        raise ValueError("unexpected MAT order/length for "+site)
    mat = np.full_like(p,np.nan)
    for i,x in enumerate(v):
        mat[i,:len(x)] = x
    delta = abs(mat-p)
    unit = 10.**(np.floor(np.log10(mat))-4)
    if not np.array_equal(np.isnan(mat),np.isnan(p)) or np.any(delta>.500001*unit):
        raise ValueError("MAT and CSV differ beyond decimal rounding in "+site)
    s = io.StringIO()
    write_pressure(v,s)
    return mat,s.getvalue().encode("ascii")


def alignment(data,refs,site,ids,p,mat,writer):
    # This diagnostic does not enter any estimate or AP/PP score.
    idx = np.arange(len(ids))
    n = data["n"]
    valid = data["valid"]
    ap = np.array([reference(refs[i],site,"AP") for i in ids])
    def loc(key):
        return np.rint(rate*np.where(valid,data[key],0)).astype(int)
    def residual(offset):
        return abs(mat[idx,(loc("p2pk")+offset)%n]-mat[idx,(loc("p1in")+offset)%n]-ap)
    a,b = np.nanargmin(p,axis=1),np.nanargmin(mat,axis=1)
    first,second = loc("p1in"),loc("p2pk")
    ai,aj = (first+b)%n,(second+b)%n
    plain = mat[idx,second]-mat[idx,first]
    restored = mat[idx,aj]-mat[idx,ai]
    for i in idx[valid]:
        writer.writerow([site,ids[i],n[i],first[i],second[i],a[i],b[i],ai[i],aj[i],
                         ap[i],plain[i],restored[i]])
    return dict(samples=n,max_delta=np.nanmax(abs(p-mat),axis=1),nadir_change=a!=b,
                nadir=b,direct=residual(0),csv_min=residual(a),mat_min=residual(b),
                sbp_missed=(mat[idx,(loc("psys")+b)%n]<np.nanmax(mat,axis=1)) & valid)


def clock(site,data,diag):
    good = data["valid"]
    row = dict(site=site,records=len(good),samples=int(sum(data["n"])),
               max_delta_mmhg=float(max(diag["max_delta"])),nadir_changes=int(sum(diag["nadir_change"])),
               valid=int(sum(good)))
    for key in ("direct","csv_min","mat_min"):
        d = diag[key][good]
        row[key+"_over_0p0005"] = int(sum(d>.0005))
        row[key+"_max_mmhg"] = float(max(d))
    row["psys_below_sbp_after_min"] = int(sum(diag["sbp_missed"]))
    return row


def contrasts(site,rule,data,diag,a,b):
    good = data["valid"]
    mask = good & np.isfinite(a["estimate"]) & np.isfinite(b["estimate"])
    x,y,t = a["estimate"][mask],b["estimate"][mask],data["target"][mask]
    diff = abs(x-y)
    row = dict(site=site,method=rule,records=len(mask),
               valid=int(sum(good)),status_changes=int(sum(a["status"]!=b["status"])),
               common=len(diff),csv_mae_pp=mean(abs(x-t)),mat_mae_pp=mean(abs(y-t)),
               between_mae_pp=mean(diff),between_p95_pp=p95(diff),between_max_pp=float(max(diff)),
               between_over_5pp=int(sum(diff>5)),between_over_10pp=int(sum(diff>10)),
               csv_over_10pp=int(sum(abs(x-t)>10)),mat_over_10pp=int(sum(abs(y-t)>10)))
    for k in ("pms","psys","p1in","p1pk","p2pk"):
        row[k+"_changes"] = int(sum(a[k][mask]!=b[k][mask]))
    # Separate consistency check in the aligned reference coordinate.
    # Keep it out of the primary timing columns and all AP scores.
    matches = np.ones(len(x),bool)
    for key in ("p1in","p2pk"):
        ref = np.rint(rate*data[key][mask])+diag["nadir"][mask]
        pred = np.rint(rate*b[key][mask])
        matches &= pred==ref%data["n"][mask]
    row["mat_timing_both_after_min"] = int(sum(matches))
    return row


def outliers(site,rule,ids,data,diag,a,b):
    mask = data["valid"] & np.isfinite(a["estimate"]) & np.isfinite(b["estimate"])
    for name,pred in (("csv",a),("mat",b)):
        i = np.argmax(np.where(mask,abs(pred["estimate"]-data["target"]),-1.))
        row = dict(site=site,method=rule,worst=name,subject=int(ids[i]),age=int(data["age"][i]),n=int(data["n"][i]),
                   nadir=int(diag["nadir"][i]),target_pct=data["target"][i],
                   csv_pct=a["estimate"][i],mat_pct=b["estimate"][i])
        for k,obj in (("ref",data),("csv",a),("mat",b)):
            for field in ("p1in","p2pk"):
                row[k+"_"+field] = round(obj[field][i]*rate)
        yield row


def intersection(site,data,methods):
    mask = data["valid"].copy()
    for fmt,rule in methods:
        mask &= np.isfinite(methods[fmt,rule]["estimate"])
    for (fmt,rule),pred in methods.items():
        err = pred["estimate"][mask]-data["target"][mask]
        yield dict(site=site,format=fmt,method=rule,common=len(err),bias_pp=mean(err),
                   mae_pp=mean(abs(err)),p95_pp=p95(abs(err)),over_5pp=int(sum(abs(err)>5)),
                   over_10pp=int(sum(abs(err)>10)))


def validate(exe,source,dest,verify):
    verify_inputs(source)
    verify_mat(source/"PWs_mat.zip")
    refs = read_table(source/"pwdb_pw_indices.csv")
    dest.mkdir(parents=True)
    metrics,pairs,worst,all_rows,clocks,common,states = [],[],[],[],[],[],[]
    def collect(site,data,diag,pred):
        clocks.append(clock(site,data,diag))
        common.extend(intersection(site,data,pred))
        for rule in RULES:
            a,b = pred["csv",rule],pred["mat",rule]
            metrics.append(summary(site,rule,data,b))
            states.extend(dispositions(site,rule,data,b))
            pairs.append(contrasts(site,rule,data,diag,a,b))

    with ZipFile(source/"PWs_csv.zip") as z,ZipFile(source/"PWs_mat.zip") as zmat, \
            (dest/"reference-clock.csv").open("w",newline="") as f:
        writer = csv.writer(f,lineterminator="\n")
        writer.writerow(["site","subject","n","p1in","p2pk","csv_min","mat_min","shifted_p1in",
                         "shifted_p2pk","ref_ap_mmhg","direct_ap_mmhg","shifted_ap_mmhg"])
        for site in SITES:
            blob,ids,p,n = samples(z,site,refs)
            mat,precise = compare_formats(zmat,site,ids,n,p)
            data = observations(site,refs,ids,n)
            pred = {(fmt,key):check(analyze(exe,buf,ids,n,*args),v,n,key)
                    for fmt,buf,v in (("csv",blob,p),("mat",precise,mat)) for key,args in RULES.items()}
            diag = alignment(data,refs,site,ids,p,mat,writer)
            all_rows.append((data,diag,pred))
            collect(site,data,diag,pred)
            for key in RULES:
                worst.extend(outliers(site,key,ids,data,diag,pred["csv",key],pred["mat",key]))
            print(site,pairs[-1]["common"],pairs[-1]["mat_mae_pp"],
                  clocks[-1]["mat_min_over_0p0005"],flush=True)
    datasets,diagnostics,methods = zip(*all_rows)
    collect("All",stack(datasets),stack(diagnostics),
            {key:stack([r[key] for r in methods]) for key in methods[0]})
    output(dest/"pwdb-clock.csv",clocks,verify)
    output(dest/"pwdb-rules.csv",common,verify)
    output(dest/"pwdb-mat.csv",metrics,verify)
    output(dest/"pwdb-mat-status.csv",states,verify)
    output(dest/"pwdb-precision.csv",pairs,verify)
    output(dest/"pwdb-extremes.csv",worst,verify)


if __name__=="__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("executable",type=Path)
    parser.add_argument("directory",type=Path)
    parser.add_argument("output",type=Path)
    parser.add_argument("--check",action="store_true")
    args = parser.parse_args()
    validate(args.executable.resolve(),args.directory,args.output,args.check)
