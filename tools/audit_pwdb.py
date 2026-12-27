"""Check pulse landmarks under cyclic reindexing and audit PWDB's original AP labels."""
import argparse
import csv
import hashlib
import io
import math
from pathlib import Path
import subprocess
from zipfile import ZipFile

import numpy as np
from pwdb_cohort import SITES, read_table, reference

archive = Path(__file__).resolve().parents[1]/"validation"
rate, tolerance = 500, .011  # Hz, mmHg
files = {"PWs_csv.zip":"16d4f0af22faa318e91c4637a673f5a881841dd6eb225bca743daab5db73f12c",
         "pwdb_pw_indices.csv":"4a35c0fe6f7ed6942e9b7bb1f0230ecba3541971a8f840879130a53af5086a08"}


def output(path, rows, check):
    with path.open("w", newline="") as f:
        writer = csv.DictWriter(f, fieldnames=rows[0], lineterminator="\n")
        writer.writeheader()
        writer.writerows(rows)
    if check:
        with (archive/path.name).open() as f:
            expected = list(csv.DictReader(f))
        if len(expected)!=len(rows) or rows[0].keys()!=expected[0].keys():
            raise ValueError("changed output schema for "+path.name)
        for row, ref in zip(rows, expected):
            for k,v in row.items():
                ok = str(v)==ref[k] if isinstance(v,str) else math.isclose(
                    float(v),float(ref[k]),abs_tol=1.e-9,rel_tol=1.e-9)
                if not ok:
                    raise ValueError(f"{row['site']} {k} {v} vs {ref[k]}")


def analyze(exe, blob, ids, n, *options):
    run = subprocess.run([exe,"--shoulder-ms","32",*options],input=blob,stdout=subprocess.PIPE,check=True)
    rows = list(csv.DictReader(io.StringIO(run.stdout.decode("ascii"))))
    if ([int(r["subject"]) for r in rows]!=list(ids) or [int(r["n"]) for r in rows]!=list(n)):
        raise ValueError("unexpected PWDB output order")
    return rows


def rotate(blob, n, shift):
    # Move the original tokens verbatim. Never rotate NaN padding into a pulse.
    header, *lines = blob.splitlines()
    rotated = [header]
    for line, count, k in zip(lines,n,shift):
        v = line.split(b",")
        rotated.append(b",".join(v[:1]+v[1+k:1+count]+v[1:1+k]+v[1+count:]))
    return b"\n".join(rotated)+b"\n"


def cuts(p,n):
    # Choose the first plateau sample and the first tied slope, as a plain
    # left-to-right scan would. Moving the file boundary just beyond these
    # positions tests tie handling, in addition to a fixed half-period rotation.
    pa = p*133.33
    j = np.arange(p.shape[1])
    row = np.arange(len(n))[:,None]
    rise = pa[row,(j+1)%n[:,None]]-pa[row,(j-1)%n[:,None]]
    rise[j>=n[:,None]] = -np.inf
    return {"peak":(np.nanargmax(p,axis=1)+1)%n,"slope":(np.argmax(rise,axis=1)+1)%n,"half":n//2}


def origins(exe, site, blob, ids, p, n, rows, *options):
    labels = ["morphology","foot_method","candidate_method"]
    times = ["foot_s","peak_s","notch_s","candidate_p1_s","candidate_p2_s"]
    ratios = ["aix_ratio","candidate_aix_ratio"]
    if "a3_status" in rows[0]:
        labels.extend(["a3_status","a3_filter","a3_p1_fallback","a3_p1_method"])
        times.extend(k for k in rows[0] if k.startswith("a3_") and k.endswith("_s"))
        ratios.extend(["a3_ap_mmhg","a3_aix_ratio"])
    any_change = np.zeros(len(rows),dtype=bool)
    for rule,shift in cuts(p,n).items():
        after = analyze(exe,rotate(blob,n,shift),ids,n,*options)
        changes = dict.fromkeys(labels+times+ratios,0)
        maxima = {"peak_s":0.,"foot_s":0.}
        changed = np.zeros(len(rows),dtype=bool)
        for i,(a,b) in enumerate(zip(rows,after)):
            for key in ("sbp_mmhg","dbp_mmhg","pp_mmhg","map_mmhg"):
                if abs(float(a[key])-float(b[key]))>1.e-9:
                    raise ValueError("shift changed pressure statistics")
            for key in changes:
                x,y = a[key],b[key]
                if key in labels or not x or not y:
                    different = x!=y
                elif key in ratios:
                    different = abs(float(y)-float(x))>1.e-10
                else:
                    dt = abs(math.remainder(float(y)-float(x)+shift[i]/rate, n[i]/rate))
                    different = dt>1.e-10
                    if key in maxima and different:
                        maxima[key] = max(maxima[key],1000*dt)
                if different:
                    changes[key] += 1
                    changed[i] = True
        any_change |= changed
        yield dict(site=site,cut=rule,records=len(rows),changed=int(sum(changed)),**changes,
                   max_peak_ms=round(maxima["peak_s"],9),max_foot_ms=round(maxima["foot_s"],9),
                   any_cut=int(sum(any_change)) if rule=="half" else "")


def labels(site,refs,ids,p,n,rows):
    def ref(k):
        return np.array([reference(refs[i],site,k) for i in ids])
    ap, pp, ai = map(ref,("AP","PP","AI"))
    valid = np.isfinite(ap)
    index = np.arange(len(p))

    def point(k):
        value,t = ref(k),ref(k+"_T")
        loc = np.rint(np.where(valid,t,0)*rate).astype(int)
        if (not np.all(np.isfinite(value[valid])) or not np.all((0<=loc)&(loc<n)) or
                not np.allclose(t[valid]*rate,loc[valid],atol=1.e-9,rtol=0) or
                not np.array_equal(p[index,loc][valid],value[valid])):
            raise ValueError("inconsistent PWDB pressure sample for "+site+" "+k)
        return value,loc

    p1,i = point("P1in")
    first,_ = point("P1pk")
    second,j = point("P2pk")
    systolic,_ = point("Psys")
    if not np.all(pp[valid]>0) or not np.all(np.isfinite(ai[valid])):
        raise ValueError("missing reference PP or AI")

    def difference(cut):
        return p[index,(j+cut)%n]-p[index,(i+cut)%n]

    # Moving BOTH timestamps is a diagnostic only. Never use a best shift to
    # change the reference, select an estimator or score a fitted waveform.
    error = abs(second-p1-ap)
    mismatch = valid & (error>tolerance)
    nadir = np.nanargmin(p,axis=1)
    restored = abs(difference(nadir)-ap)<=tolerance
    count = np.zeros(len(n),dtype=int)
    for k in range(-12,13):
        count += abs(difference(k)-ap)<=tolerance
    details = dict(site=site,valid=int(valid.sum()),missing=int((~valid).sum()),
                   ap_mismatch=int(mismatch.sum()),max_abs_mmhg=float(max(error[valid])),
                   opposite_sign=int(((second-p1)*ap<0).sum()),
                   psys_below_sbp=int((valid & (systolic<np.nanmax(p,axis=1))).sum()),
                   restored_by_nadir=int((mismatch & restored).sum()),
                   new_mismatch_by_nadir=int((valid & ~mismatch & ~restored).sum()),
                   one_shift=int((mismatch & (count==1)).sum()),
                   multiple_shifts=int((mismatch & (count>1)).sum()),
                   no_shift=int((mismatch & (count==0)).sum()),
                   max_ai_difference_pp=float(max(abs(100*ap[valid]/pp[valid]-ai[valid]))))
    scores = []
    for method,field in (("strict","aix_ratio"),("candidate","candidate_aix_ratio")):
        x = np.array([float(r[field]) if r[field] else np.nan for r in rows])
        mask = valid & np.isfinite(x)
        # Same rows and same denominator for each comparison of the two
        # external references. The model keeps its own measured PP.
        a = 100*x[mask]
        target = 100*ap[mask]/pp[mask]
        external = 100*(second[mask]-first[mask])/pp[mask]
        direct = 100*(second[mask]-p1[mask])/pp[mask]
        def mae(u,v):
            return float(np.mean(abs(u-v))) if len(u) else ""
        scores.append(dict(site=site,method=method,valid=int(valid.sum()),compared=len(a),
                           mismatch=int(sum(mismatch & mask)),opposite_targets=int(sum(target*external<0)),
                           model_to_ap_pp=mae(a,target),model_to_peaks_pp=mae(a,external),
                           ap_to_peaks_pp=mae(target,external),ap_to_p1in_p2pk_pp=mae(target,direct)))
    return details,scores


def samples(z, site, refs):
    member, = (k for k in z.namelist() if Path(k).name==f"PWs_{site}_P.csv")
    blob = z.read(member)
    data = np.loadtxt(io.BytesIO(blob),skiprows=1,delimiter=",")
    ids,p = data[:,0].astype(int),data[:,1:]
    n = np.sum(np.isfinite(p),axis=1)
    if set(ids)!=set(refs) or len(ids)!=4374:
        raise ValueError("unexpected subject set")
    return blob,ids,p,n


def verify_inputs(source):
    for name, expected in files.items():
        digest = hashlib.sha256()
        with (source/name).open("rb") as stream:
            for data in iter(lambda: stream.read(1<<20),b""):
                digest.update(data)
        if digest.hexdigest()!=expected:
            raise ValueError("unexpected PWDB v0.2.0 input "+name)


def audit(exe, source, dest, baseline=None, check=False):
    verify_inputs(source)
    dest.mkdir(parents=True)
    refs = read_table(source/"pwdb_pw_indices.csv")
    details, scores, shifts, previous = [], [], [], []
    with ZipFile(source/"PWs_csv.zip") as z:
        for site in SITES:
            blob,ids,p,n = samples(z,site,refs)
            rows = analyze(exe,blob,ids,n,"--a3")
            diag,ai = labels(site,refs,ids,p,n,rows)
            details.append(diag)
            scores.extend(ai)
            for option in ("--a3","--a3-d4","--a3-d4-index","--a3-archive"):
                if option!="--a3":
                    rows = analyze(exe,blob,ids,n,option)
                shifts.extend(dict(option=option,**r) for r in origins(exe,site,blob,ids,p,n,rows,option))
            if baseline:
                before = analyze(baseline,blob,ids,n)
                previous.extend(origins(baseline,site,blob,ids,p,n,before))
            print(site,"changed",shifts[-1]["any_cut"],"AP residuals above tolerance",diag["ap_mismatch"],flush=True)
    output(dest/"pwdb-labels.csv",details,check)
    output(dest/"pwdb-targets.csv",scores,check)
    output(dest/"pwdb-origin.csv",shifts,check)
    if baseline:
        output(dest/"pwdb-origin-baseline.csv",previous,check)
    if any(r["changed"] for r in shifts):
        raise ValueError("a cyclic shift changed pulse landmarks")


if __name__=="__main__":
    parser=argparse.ArgumentParser(description=__doc__)
    parser.add_argument("executable",type=Path)
    parser.add_argument("directory",type=Path)
    parser.add_argument("output",type=Path)
    parser.add_argument("--baseline",type=Path,help="also run the original 0.21.0 eon-pwdb")
    parser.add_argument("--check",action="store_true")
    args=parser.parse_args()
    audit(args.executable.resolve(),args.directory,args.output,
          args.baseline.resolve() if args.baseline else None,args.check)
