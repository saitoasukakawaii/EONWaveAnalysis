"""Nonlinear refinement of short-listed RCR changes in the 55-artery model.

Standard library only. Periodic linear 1D sensitivities propose steps. Only
a new nonlinear 1D + 0D RCR solve can reduce the accepted residual.
"""
import argparse
import cmath
import math
from pathlib import Path
import subprocess
import sys
import tempfile
from concurrent.futures import ThreadPoolExecutor

from validate_inverse import read, save, run, graph, loads, examples, common
from validate_pairs import rp

N = 1000
H = 12
BASIS = [[cmath.exp(-2j*math.pi*k*i/N) for i in range(N)] for k in range(H+1)]


def channels(path):
    result = {}
    for row in read(path):
        name,s = row["channel"],float(row["scale"])
        if name in result or name=="root_mid_q" or not math.isfinite(s) or s<=0:
            raise ValueError("invalid or duplicate sensor")
        result[name] = s
    if not result:
        raise ValueError("no sensors")
    return result


def project(rows,sensors):
    if len(rows)!=N or any(not abs(float(r["t"])-i/N)<1e-10 for i,r in enumerate(rows)):
        raise ValueError("expected aligned 1 s beats sampled at 1 kHz")
    out = []
    for key,scale in sensors.items():
        values = [float(r[key]) for r in rows]
        for k,basis in enumerate(BASIS):
            z = sum(v*b for v,b in zip(values,basis))/(N*scale)
            if k:
                out.extend([math.sqrt(2)*z.real,math.sqrt(2)*z.imag])
            else:
                out.append(z.real)
    if not all(map(math.isfinite,out)):
        raise ValueError("nonfinite waveform")
    return out


def diff(a,b):
    return [x-y for x,y in zip(a,b,strict=True)]


def dot(a,b):
    return math.fsum(x*y for x,y in zip(a,b,strict=True))


def norm(a):
    return math.sqrt(dot(a,a))


def parameters(inverse,rank):
    ranking = read(inverse/"ranking.csv")
    if not 1<=rank<=len(ranking):
        raise ValueError("invalid rank")
    ids,x = [],[]
    for row in read(inverse/"parameters.csv"):
        if int(row["rank"])==rank:
            ids.append(row["id"])
            x.extend(math.log(float(row[k])) for k in ("rd_factor","c_factor"))
    if (not 1<=len(ids)<=3 or len(set(ids))!=len(ids) or
            "+".join(ids)!=ranking[rank-1]["ids"] or
            not all(abs(v)<=math.log(4)+1e-10 for v in x)):
        raise ValueError("need one to three fitted RCRs within the default bounds")
    return ids,x


def laws(ids,x,explicit):
    out = []
    for row in read(loads):
        site = row["id"]
        z = rp(site)
        rd,c = float(row["r_pa_s_m3"])-z,float(row["c_m3_pa"])
        if site in ids:
            i = 2*ids.index(site)
            rd *= math.exp(x[i])
            c *= math.exp(x[i+1])
        if explicit:
            out.append(dict(id=site,rp_pa_s_m3=z,rd_pa_s_m3=rd,c_m3_pa=c))
        else:
            out.append(dict(id=site,r_pa_s_m3=z+rd,c_m3_pa=c))
    if not set(ids).issubset(r["id"] for r in out):
        raise ValueError("unknown terminal")
    return out


def jacobian(periodic,tree,q,sensors,ids,x):
    # Central differences at the current log factors, retaining the original
    # Rp even when the mean-pressure geometry differs from the reference.
    h = 1.e-4
    def model(j,step):
        trial = x.copy()
        trial[j] += step
        with tempfile.TemporaryDirectory() as tmp:
            d = Path(tmp)
            save(d/"law.csv",laws(ids,trial,True))
            run(periodic,tree,d/"law.csv",q,d/"result","--resistance","explicit",*common)
            return project(read(d/"result/full.csv"),sensors)
    return [[v/(2*h) for v in diff(model(i,h),model(i,-h))] for i in range(len(x))]


def direction(jac,residual,damping):
    # Diagonally scaled Levenberg-Marquardt step, solved by Cholesky.
    n = len(jac)
    scales = [norm(col) for col in jac]
    if not all(s>1e-10 for s in scales):
        raise ValueError("unobservable parameter")
    cols = [[v/s for v in col] for col,s in zip(jac,scales)]
    a = [[dot(c,d) for d in cols] for c in cols]
    b = [-dot(c,residual) for c in cols]
    for i in range(n):
        a[i][i] += damping
        for j in range(i+1):
            v = a[i][j]-dot(a[i][:j],a[j][:j])
            a[i][j] = math.sqrt(v) if i==j else v/a[j][j]
        b[i] = (b[i]-dot(a[i][:i],b[:i]))/a[i][i]
    for i in reversed(range(n)):
        b[i] = (b[i]-sum(a[j][i]*b[j] for j in range(i+1,n)))/a[i][i]
    return [v/s for v,s in zip(b,scales)]


def propose(jac,residual,x,damping,radius):
    step = direction(jac,residual,damping)
    a = radius/max(radius,max(map(abs,step)))
    bound = math.log(4.)
    y = [max(-bound,min(bound,u+a*v)) for u,v in zip(x,step)]
    predicted = [r+dot(row,diff(y,x)) for r,row in zip(residual,zip(*jac))]
    return y,norm(predicted)


def check_flow(rows,q):
    if len(rows)!=N or any(not abs(float(r["root_mid_q"])-v)<1e-14
                           for r,v in zip(rows,q,strict=True)):
        raise ValueError("expected the benchmark inflow")


def optimize(x,target,measure,linearize,steps):
    """Both the score and the rejection test use nonlinear predictions."""
    residual = diff(measure(0,x),target)
    best = norm(residual)
    current = 0
    history = [(0,True,best,best,x)]
    radius,damping = .25,.001
    for step in range(1,steps+1):
        if best<1e-10:
            break
        jac = linearize(x)
        y,pred = propose(jac,residual,x,damping,radius)
        if norm(diff(y,x))<1e-8 or pred>=best:
            break
        trial = diff(measure(step,y),target)
        score = norm(trial)
        history.append((step,score<best,score,pred,y))
        if score<best:
            current,x,residual,best = step,y,trial,score
        else:
            radius *= .5
            damping *= 10
    return history,current


def compare_loads(expected,actual):
    if len(expected)!=len(actual):
        raise ValueError("different number of terminal loads")
    for a,b in zip(expected,actual):
        if a["id"]!=b["id"] or not all(math.isclose(float(a[k]),float(b[k]),rel_tol=1e-6)
                                       for k in ("r_pa_s_m3","c_m3_pa")):
            raise ValueError("archived trajectory belongs to different fitted loads")


def refine(args):
    if not 1<=args.steps<=10 or not 1<=args.count<=len(read(args.inverse/"ranking.csv")):
        raise ValueError("invalid step budget or shortlist size")
    sensors = channels(args.sensors)
    before,after = read(args.before),read(args.after)
    q = [float(r["root_mid_q"]) for r in before]
    target = project(after,sensors)
    signal = norm(diff(target,project(before,sensors)))
    if signal<1e-9:
        raise ValueError("no change in measured signals")
    check_flow(after,q)
    if args.archive and (args.count>2 or args.steps>2):
        raise ValueError("archive contains only two candidates and two updates")
    seeds = [parameters(args.inverse,r+1) for r in range(args.count)]
    if len({len(ids) for ids,x in seeds})!=1:
        raise ValueError("compare candidates with the same number of outlets")
    tree = args.inverse/"operating-tree.csv"
    if not tree.is_file():
        raise ValueError("expected a sparse fit with --wall-reference 10000")
    args.out.mkdir(parents=True)
    drive = args.out/"inflow.csv"
    with drive.open("wb") as f:
        subprocess.run([sys.executable,examples/"inflow.py"],stdout=f,check=True)
    check_flow(before,[float(r["q_m3_s"]) for r in read(drive)])

    def fit(rank):
        ids,x = seeds[rank-1]
        d = args.out/f"rank{rank}"
        d.mkdir()
        def measure(step,trial):
            law = laws(ids,trial,False)
            law_file = d/f"loads{step}.csv"
            save(law_file,law)
            if args.archive:
                name = f"refine{rank}-step{step}" if step else f"sparse-rank{rank}"
                compare_loads(law,read(examples/(name+"-loads.csv")))
                data = read(examples/(name+".csv"))
            else:
                dest = d/f"solve{step}"
                extra = ["--history"] if args.history else []
                run(args.driver,graph,law_file,drive,dest,"14","1",*extra)
                beats = read(dest/"beats.csv")
                if len(beats)!=14 or not float(beats[-1]["root_change_pa"])<.2:
                    raise RuntimeError("nonlinear forward solve did not converge by beat 14")
                data = read(dest/"full.csv")
            check_flow(data,q)
            return project(data,sensors)

        def linearize(x):
            return jacobian(args.periodic,tree,drive,sensors,ids,x)

        trace,current = optimize(x,target,measure,linearize,args.steps)
        rows,estimates = [],[]
        for step,accepted,loss,pred,y in trace:
            rows.append(dict(rank=rank,ids="+".join(ids),step=step,accepted=int(accepted),
                             predicted_L2=pred/signal,native_L2=loss/signal,
                             noise_ratio=loss*math.sqrt(N/(2*len(target)))))
            for j,site in enumerate(ids):
                estimates.append(dict(rank=rank,step=step,id=site,rd_factor=math.exp(y[2*j]),
                                      c_factor=math.exp(y[2*j+1])))
        return rows,estimates,rows[current]

    with ThreadPoolExecutor(max_workers=args.jobs) as executor:
        candidates = list(executor.map(fit,range(1,args.count+1)))
    save(args.out/"iterations.csv",[row for rows,_,_ in candidates for row in rows])
    save(args.out/"parameters.csv",[r for _,values,_ in candidates for r in values])
    ranking = sorted((best for _,_,best in candidates),key=lambda r:r["native_L2"])
    save(args.out/"shortlist.csv",ranking)
    for r in ranking:
        print(r["ids"],"best update",r["step"],"nonlinear relative L2",r["native_L2"])
    return ranking


def arguments():
    parser = argparse.ArgumentParser(description=__doc__)
    for name in ("periodic","inverse","before","after","sensors","out"):
        parser.add_argument(name,type=Path)
    group = parser.add_mutually_exclusive_group(required=True)
    group.add_argument("--driver",type=Path,help="eon-wave-55 executable")
    group.add_argument("--archive",action="store_true",help="replay the bundled example")
    parser.add_argument("--steps",type=int,default=2)
    parser.add_argument("--count",type=int,default=2)
    parser.add_argument("--jobs",type=int,choices=(1,2),default=1)
    parser.add_argument("--history",action="store_true",help="also branch two beats of zero inflow per solve")
    args = parser.parse_args()
    if args.history and not args.driver:
        parser.error("--history requires --driver")
    return args


if __name__=="__main__":
    refine(arguments())
