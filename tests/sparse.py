"""Sparse support selection and independent checks of marginal effects."""
import csv
import itertools
import math
from pathlib import Path
import subprocess
import sys
import tempfile

infer, periodic = (Path(p).resolve() for p in sys.argv[1:3])
example = Path(__file__).resolve().parents[1]/"examples"/"alastruey2009"
header = (example/"arteries.csv").read_text().splitlines()[0]+"\n"
fork = ("1,a,b,.1,.001,5,test,0,\n2,b,c,.15,.0005,5,test,,0\n"
        "3,b,d,.15,.0005,5,test,,0\n")
opts = ["--rho","1000","--mu",".003","--bins","6","--wall-time",".002",
        "--resistance","explicit"]


def rows(path):
    with path.open() as f:
        return list(csv.DictReader(f))


def solve(name, factors, scale=1.):
    law = root/(name+".csv")
    law.write_text("id,rp_pa_s_m3,rd_pa_s_m3,c_m3_pa\n"+"".join(
        f"{j},1e7,{r*4e7},{c*2e-9}\n" for j,(r,c) in enumerate(factors,2)))
    with q.open("w") as f:
        print("t,q_m3_s",file=f)
        for i in range(96):
            t = i/96
            print(t,scale*1e-4*(1+.6*math.sin(2*math.pi*t)+.35*math.cos(6*math.pi*t)),sep=",",file=f)
    subprocess.run([periodic,graph,law,q,root/name,*opts],check=True,stdout=subprocess.DEVNULL)
    return root/name/"full.csv"


def invoke(*cmd, error=None):
    p = subprocess.run([infer,*cmd,*opts],capture_output=True,text=True)
    if error:
        assert p.returncode and error in p.stderr,p
    else:
        assert not p.returncode,p


def fit(name,after,status,ids="",*extra,channels=None,limit=3):
    out = root/name
    invoke(graph,law,base,after,channels or pool,out,"--sparse",str(limit),*extra)
    state, = rows(out/"status.csv")
    rank = rows(out/"ranking.csv")
    assert (state["status"],state["resolved_ids"])==(status,ids),(name,state,rank[:3])
    assert int(state["models"])==len(rank)
    assert len(rank)==(0 if status=="no_signal" else sum(math.comb(3,i) for i in range(limit+1)))
    for f in ("estimated.csv","reflection.csv","uncertainty.csv"):
        assert (out/f).exists()==bool(ids),f
    if ids:
        assert rank[0]["ids"]==ids and float(rank[0]["relative_error"])<1e-8
    return out


with tempfile.TemporaryDirectory() as folder:
    root = Path(folder)
    graph, q, pool, law = [root/f"{k}.csv" for k in ("graph","drive","pool","base")]
    graph.write_text(header+fork+"4,b,e,.13,.0004,5,test,,0\n")
    fixed = root/"fixed.csv"
    fixed.write_text("channel,scale\nroot_mid_p,1\n")
    pool.write_text(fixed.read_text()+"m2_mid_q,1e-8\nm3_mid_q,1e-8\nm4_mid_q,1e-8\n")
    unity = (1.,1.)
    base = solve("base",[unity]*3)
    factors = [(1.6,.7),(.63,1.4),(1.33,1.22)]
    states = {s:solve(f"state{s}",[v if s&(1<<i) else unity for i,v in enumerate(factors)],1.14)
              for s in range(8)}
    fit("none",base,"no_signal")
    fit("onlydrive",states[0],"no_signal")
    fit("one",states[1],"resolved","2")
    fit("two",states[5],"resolved","2+4")
    out = fit("all",states[7],"resolved","2+3+4")
    assert len(rows(out/"reflection.csv"))==18
    for r,(rd,c) in zip(rows(out/"estimated.csv"),factors):
        assert abs(float(r["rd_pa_s_m3"])/4e7-rd)<1e-7
        assert abs(float(r["c_m3_pa"])/2e-9-c)<1e-7
    # Reference attribution by averaging six forward permutations at each
    # sample of every channel, independent of the subset-weight formula.
    data = [rows(states[s]) for s in range(8)]
    for i,r in enumerate(rows(out/"fit.csv")):
        k = i%96
        v = [float(x[k][r["channel"]]) for x in data]
        phi = [0.,0.,0.]
        for perm in itertools.permutations(range(3)):
            mask = 0
            for j in perm:
                nxt = mask|(1<<j)
                phi[j] += (v[nxt]-v[mask])/6
                mask = nxt
        actual = [float(r[f"outlet_{j}"]) for j in [2,3,4]]
        assert abs(sum(actual)+float(r["drive_delta"])-float(r["predicted_delta"]))<1e-9
        tol = 1e-6 if r["channel"]=="root_mid_p" else 1e-13
        assert abs(float(r["residual"]))<tol
        assert all(abs(x-y)<tol for x,y in zip(actual,phi))
    # Conditional log standard errors must scale with observation noise.
    noisy = root/"noise.csv"
    noisy.write_text(pool.read_text().replace("_p,1\n","_p,2\n").replace("1e-8","2e-8"))
    extra = fit("noisy",states[7],"resolved","2+3+4",channels=noisy)
    se = rows(out/"uncertainty.csv")
    assert len(se)==6
    for a,b in zip(se,rows(extra/"uncertainty.csv")):
        assert abs(float(b["conditional_log_se"])/float(a["conditional_log_se"])-2)<1e-6
    fit("miss",states[7],"model_mismatch",limit=2)
    fit("symmetry",states[1],"ambiguous",channels=fixed,limit=1)
    fit("ambig",states[5],"ambiguous","","--score-gap","1e9")
    for mode,params in [("rd",[(1.4,1),unity,(.8,1)]),("c",[(1,.7),unity,(1,1.5)])]:
        d = fit(mode,solve(mode+"only",params),"resolved","2+4","--fit",mode,"--ac")
        assert len(rows(d/"uncertainty.csv"))==2
    for extra,err in [(("--sparse","4"),"limit"),(("--sparse","0"),"limit"),
                      (("--sparse","3","--pair"),"incompatible"),
                      (("--sparse","3","--score-gap","-1"),"gap")]:
        invoke(graph,law,base,states[7],pool,root/"bad",*extra,error=err)
        assert not (root/"bad").exists()
