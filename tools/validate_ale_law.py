"""Test local passive BE pressure laws with both raw flows and their midpoint."""
import argparse
import math
from pathlib import Path
import subprocess
from tempfile import TemporaryDirectory

from ale_ledger import groups, prefixes, read, write
from validate_ale_graph import main,source

coefficients = ("r_pa_s_m3","l_pa_s2_m3","k_pa_s2_m6")


def local(records,ports,which):
    dt = [float(r["dt_s"]) for r in records]
    p = [float(r["entry_pa"])-float(r["exit_pa"]) for r in ports]
    blend = {"entry":1.,"midpoint":.5,"exit":0.}[which]
    q = [(blend*float(r["entry_m3"])+(1.-blend)*float(r["exit_m3"]))/step for r,step in zip(records,dt)]
    gradient = [(v-q[i-1])/dt[i] for i,v in enumerate(q)]
    return dt,p,[q,gradient,[v*abs(v) for v in q]]


def validate(record,series,steps,ports,scipy):
    dt,p,matrix = local(steps,ports,record["flow"])
    time = math.fsum(dt)
    def inner(a,b):
        return math.fsum(x*y*h for x,y,h in zip(a,b,dt))/time
    def norm(a):
        return math.sqrt(inner(a,a))

    if (len(series)!=len(steps) or any(r["step"]!=s["step"] or float(r["phase_s"])!=float(s["phase_s"]) or
            abs(float(r["observed_pa"])-v)>1.e-11 for r,s,v in zip(series,steps,p))):
        raise ValueError("unmatched pressure-law waveform")
    if record["rank"]!="3":
        raise ValueError("unexpected deficient waveform on a resolved mesh")
    coefs = [float(record[k]) for k in coefficients]
    if any(not 0<=v<math.inf for v in coefs):
        raise ValueError("invalid passive coefficient")
    fit = [math.fsum(c*v for v,c in zip(row,coefs)) for row in zip(*matrix)]
    difference = [a-b for a,b in zip(p,fit)]
    if not all(abs(float(r["fitted_pa"])-x)<1.e-10 and abs(float(r["residual_pa"])-d)<1.e-10
               for r,x,d in zip(series,fit,difference)):
        raise ValueError("cannot reproduce fitted pressure from R, L and K")
    pressure = norm(p)
    scale = max(pressure,1.e-10)
    for column,coef in zip(matrix,coefs):
        dual = inner(difference,column)/(scale*norm(column))
        if not (abs(dual)<1.e-8 if coef else dual<1.e-8):
            raise ValueError("violated nonnegative least squares dual constraint")
    q = matrix[0]
    target = inner(q,p)
    work = inner(q,fit)
    loss = math.fsum((coefs[0]+coefs[2]*abs(v))*v*v*dt[i]+.5*coefs[1]*(v-q[i-1])**2
                     for i,v in enumerate(q))/time
    if not (abs(loss-work)<1.e-17 and abs(target-float(record["observed_work_w"]))<1.e-17 and
            abs(work-float(record["fitted_work_w"]))<1.e-17 and
            abs(pressure-float(record["observed_rms_pa"]))<1.e-10 and
            abs(norm(difference)-float(record["error_rms_pa"]))<1.e-10 and
            0<=float(record["moment_bound_pa"])<norm(difference)+1.e-10):
        raise ValueError("pressure law energy or RMS error")
    if target>0:
        slopes = [0.]+[inner([1.]*len(dt),matrix[j])/inner(q,matrix[j]) for j in (0,2)]
        if not (abs(float(record["minimum_mean_pa"])-target*min(slopes))<1.e-11 and
                abs(float(record["maximum_mean_pa"])-target*max(slopes))<1.e-11):
            raise ValueError("incorrect fixed-work interval")
    if scipy:
        from scipy.optimize import nnls
        import numpy as np
        factor = np.sqrt(np.asarray(dt)/time)
        x = np.asarray(matrix).T*factor[:,None]
        sizes = np.linalg.norm(x,axis=0)
        result,error = nnls(x/sizes,np.asarray(p)*factor)
        delta = max(abs(x@(result/sizes-np.asarray(coefs))))
        if not (delta<1.e-9*scale and abs(error-norm(difference))<1.e-9*scale):
            raise ValueError("independent SciPy projection mismatch")
        return delta
    return 0.


def study(exe,prefix,scipy=False):
    path,cuts = (source/(prefix+file+".csv") for file in ("steps","cuts"))
    steps,ports = groups(read(path)),groups(read(cuts))
    with TemporaryDirectory() as tmp:
        out = Path(tmp)/"fit"
        subprocess.run([exe,"--opening-ledger",path,out,"--period",".8","--cuts",cuts,"--fit-law"],check=True)
        rows = read(out/"opening_law.csv")
        series = {}
        for r in read(out/"opening_law_steps.csv"):
            key = r["family"],r["case"],r["opening"],r["flow"]
            series.setdefault(key,[]).append(r)
    eligible = {(*k,s) for k,l in steps.items() if min(int(l[0][side+"_interior"]) for side in ("entry","exit"))
                for s in ("entry","exit","midpoint")}
    if series.keys()!=eligible or len(rows)!=len(eligible):
        raise ValueError("unexpected opening-law test set")
    peak = 0.
    for r in rows:
        key = r["family"],r["case"],r["opening"]
        trace = series.pop(key+(r["flow"],))
        delta = validate(r,trace,steps[key],ports[key],scipy)
        peak = max(peak,delta)
    print(prefix or "main",len(rows),"fits",f"max SciPy waveform difference {peak:.3g} Pa" if scipy else "")
    return rows


def transfer(rows):
    """Transfer the reference fit to unchanged bores in seven other cases."""
    steps,ports = [groups(read(source/(s+".csv"))) for s in ("steps","cuts")]
    data = {(r["case"],r["opening"],r["flow"]):r for r in rows if r["family"]==main[r["case"]]}
    for (name,hole,which),r in data.items():
        if name=="reference" or name=="small_"+hole:
            continue
        train = data["reference",hole,which]
        coefs = [float(train[k]) for k in coefficients]
        key = main[name],name,hole
        dt,p,matrix = local(steps[key],ports[key],which)
        predict = [math.fsum(c*v for v,c in zip(row,coefs)) for row in zip(*matrix)]
        def mean(values):
            return math.fsum(x*h for x,h in zip(values,dt))/math.fsum(dt)
        err = math.sqrt(mean((x-y)**2 for x,y in zip(predict,p)))
        if err<float(r["error_rms_pa"])-1.e-10:
            raise ValueError("transfer beat the local lower optimum")
        yield dict(train="reference",case=name,opening=hole,flow=which,observed_mean_pa=mean(p),
                   transfer_mean_pa=mean(predict),local_mean_pa=float(r["fitted_mean_pa"]),
                   local_rms_pa=float(r["error_rms_pa"]),transfer_rms_pa=err,
                   observed_work_w=float(r["observed_work_w"]),transfer_work_w=mean(x*y for x,y in zip(predict,matrix[0])))


if __name__=="__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("wave",type=Path)
    parser.add_argument("--scipy",action="store_true")
    parser.add_argument("--out",type=Path)
    parser.add_argument("--prefix", nargs="+", choices=prefixes, default=prefixes)
    args = parser.parse_args()
    results = [r for prefix in args.prefix for r in study(args.wave,prefix,args.scipy)]
    testing = list(transfer([r for r in results if r["family"] in main.values()])) if "" in args.prefix else []
    if "" in args.prefix and len(testing)!=33:
        raise ValueError("expected 11 unseen apertures and three flow definitions")
    if args.out:
        args.out.mkdir(parents=True)
        write(args.out/"law.csv",results)
        if testing:
            write(args.out/"law-transfer.csv",testing)
