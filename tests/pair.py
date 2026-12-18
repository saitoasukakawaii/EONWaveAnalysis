"""Two-outlet inverse, full replay, symmetric fork and sensor selection."""
import csv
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


def fit(name, after, expected, *extra, channels=None):
    d = root/name
    invoke(graph,law,base,after,channels or pool,d,"--pair",*extra)
    status, = rows(d/"status.csv")
    assert status["status"]==expected,(name,status,rows(d/"ranking.csv")[:2])
    assert (d/"estimated.csv").exists()==(expected=="resolved")
    assert (d/"reflection.csv").exists()==(expected=="resolved")
    assert (d/"fit.csv").exists()==(expected!="no_signal")
    assert bool(status["first_id"])==bool(status["second_id"])==(expected=="resolved")
    return rows(d/"ranking.csv")


with tempfile.TemporaryDirectory() as folder:
    root = Path(folder)
    graph, q, pool, law = [root/f"{k}.csv" for k in ("graph","drive","pool","base")]
    graph.write_text(header+fork+"4,b,e,.13,.0004,5,test,,0\n")
    fixed = root/"fixed.csv"
    fixed.write_text("channel,scale\nroot_mid_p,1\n")
    pool.write_text(fixed.read_text()+"m2_mid_q,1e-8\nm3_mid_q,1e-8\nm4_mid_q,1e-8\n")
    unity = (1.,1.)
    base = solve("base",[unity]*3)
    changed = solve("joint",[(1.6,.7),unity,(.63,1.4)],1.14)
    best,*rest = fit("fit",changed,"resolved")
    assert len(rest)==2 and (best["first_id"],best["second_id"])==("2","4")
    assert float(best["relative_error"])<1e-8
    for k,v in zip(("rd_factor_1","c_factor_1","rd_factor_2","c_factor_2"),(1.6,.7,.63,1.4)):
        assert abs(float(best[k])-v)<1e-7
    data = rows(root/"fit/fit.csv")
    assert len(data)==96*4 and len(rows(root/"fit/reflection.csv"))==12
    assert max(abs(float(r["drive_delta"])) for r in data)>10
    assert max(abs(float(r["interaction_delta"])) for r in data)>1
    for r in data:
        pieces = sum(float(r[k+"_delta"]) for k in ("drive","first","second","interaction"))
        assert abs(pieces-float(r["predicted_delta"]))<1e-9
        assert abs(float(r["residual"]))<1e-6
    fit("none",base,"no_signal")
    fit("drive",solve("inflow",[unity]*3,1.1),"no_signal")
    fit("one",solve("single",[(1.6,.7),unity,unity]),"single_sufficient")
    for mode,change in [("rd",[(1.6,1),unity,(.7,1)]),("c",[(1,.65),unity,(1,1.5)])]:
        rank = fit(mode,solve(mode+"only",change),"resolved","--fit",mode)
        assert float(rank[0]["relative_error"])<1e-8
    for name in ("design","repeat"):
        invoke("--design",graph,law,q,pool,root/name,"--budget","3","--fixed","root_mid_p",
               "--wall-reference","2000")
    choices = rows(root/"design/design.csv")
    assert choices==rows(root/"repeat/design.csv") and len(choices)==3
    assert len(set(r["channel"] for r in choices))==3 and choices[0]["fixed"]=="1"
    assert all(float(r["logdet_gain"])>0 for r in choices)
    assert len(rows(root/"design/operating.csv"))==4
    assert len(rows(root/"design/operating-tree.csv"))==4
    assert all(float(r["rp_pa_s_m3"])==1e7 for r in rows(root/"design/baseline.csv"))
    invoke("--design",graph,law,q,pool,root/"bad","--budget","0",error="budget")
    invoke("--design",graph,law,q,pool,root/"bad","--budget","5",error="budget")
    invoke("--design",graph,law,q,pool,root/"bad","--budget","2","--fixed","unknown",error="fixed")
    invoke(graph,law,base,changed,pool,root/"bad","--suggest",pool,error="incompatible")
    assert not (root/"bad").exists()

    graph.write_text(header+fork)
    pool.write_text(fixed.read_text()+"m2_mid_q,1e-8\nm3_mid_q,1e-8\n")
    base = solve("base2",[unity]*2)
    law = root/"base2.csv"
    changed = solve("joint2",[(1.8,1.2),(.55,.8)])
    top, = fit("swap",changed,"ambiguous","--min-improvement","0","--suggest",pool,channels=fixed)
    assert top["exchangeable"]=="1" and float(top["relative_error"])<1e-7
    assert len(rows(root/"swap/suggestions.csv"))==2
    top, = fit("extra",changed,"resolved",channels=root/"swap/augmented.csv")
    assert abs(float(top["rd_factor_1"])-1.8)<1e-7
