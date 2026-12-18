"""Reproduce two-outlet validation with the archived beats or --native DRIVER."""
import argparse
import math
from pathlib import Path
import random
import subprocess
import sys
import tempfile

from validate_inverse import read, save, run, bandlimited, graph, loads, examples, sensors, common

pool = examples/"sensor-pool.csv"
op = ["--wall-reference","10000"]
held = ["m11_mid_q","m47_mid_q"]
scales = [(row["channel"],float(row["scale"])) for row in read(pool)]
columns = ["t","root_mid_q",*(k for k,_ in scales),*held]
edges = {row["id"]:row for row in read(graph)}
native_sites = ("11","47")


def rp(site):
    return 1050*float(edges[site]["c_m_s"])/float(edges[site]["area_m2"])


def change(path, sites):
    rows = read(loads)
    for site, r, c in zip(sites,(.65,1.6),(1.35,.7)):
        row = next(x for x in rows if x["id"]==site)
        z = rp(site)
        row["r_pa_s_m3"] = z+r*(float(row["r_pa_s_m3"])-z)
        row["c_m3_pa"] = c*float(row["c_m3_pa"])
    save(path,rows)


def extract(source, dest):
    beats = read(source/"beats.csv")
    assert len(beats)==14 and float(beats[-1]["root_change_pa"])<.2
    rows = [{k:r[k] for k in columns} for r in read(source/"full.csv")]
    assert len(rows)==1000
    save(dest,rows)


def design(args, d, n, options):
    with (d/"q.csv").open("wb") as f:
        subprocess.run([sys.executable,examples/"inflow.py",str(n)],check=True,stdout=f)
    run(args.infer,"--design",graph,loads,d/"q.csv",pool,d/"layout","--budget","11",
        "--fixed","root_mid_p","--resistance","total",*common,*options)
    return d/"layout/channels.csv"


def infer(args, d, before, after, layout, target, *options):
    run(args.infer,graph,loads,before,after,layout,d,"--pair","--resistance","total",*common,*options)
    state, = read(d/"status.csv")
    ranking = read(d/"ranking.csv")
    assert len(ranking)==(0 if state["status"]=="no_signal" else 378)
    top = ranking[0] if ranking else {}
    def label(r):
        return "+".join((r["first_id"],r["second_id"])) if r.get("first_id") else ""
    actual = "+".join(target)
    truth = next((r for r in ranking if label(r)==actual),{})
    return dict(target=actual,status=state["status"],resolved=label(state),best=label(top),
                competitive=state["competitive_count"],target_rank=truth.get("rank",""),
                signal=state["signal_rms"],single_error=state["single_error"],error=state["pair_error"],
                next_error=ranking[1]["relative_error"] if ranking else "",
                **{k:top.get(k,"") for k in ("rd_factor_1","c_factor_1","rd_factor_2","c_factor_2")})


def sweep(args):
    rng = random.Random(18047)
    opts = ["--wall-time",".0025"]
    ids = [r["id"] for r in read(loads)]
    results = []
    with tempfile.TemporaryDirectory() as tmp:
        d = Path(tmp)
        planned = design(args,d,128,opts)
        run(args.periodic,graph,loads,d/"q.csv",d/"base","--resistance","total",*common,*opts)
        for pair in zip(ids[:14],ids[14:]):
            with tempfile.TemporaryDirectory(dir=d) as folder:
                p = Path(folder)
                change(p/"loads.csv",pair)
                run(args.periodic,graph,p/"loads.csv",d/"q.csv",p/"trial","--resistance","total",*common,*opts)
                before, after = d/"base/full.csv",p/"trial/full.csv"
                for case in ("clean","noise"):
                    if case=="noise":
                        for src, dst in ((before,p/"a.csv"),(after,p/"b.csv")):
                            data = read(src)
                            for r in data:
                                for k,s in scales:
                                    r[k] = float(r[k])+rng.gauss(0,s)
                            save(dst,data)
                        before, after = p/"a.csv",p/"b.csv"
                    for setup,layout in (("distributed",sensors["distributed"]),("design",planned)):
                        extra = ["--suggest",pool] if setup=="design" else []
                        row = infer(args,p/(case+setup),before,after,layout,pair,*opts,*extra)
                        if setup=="design":
                            planned_fit = row
                        results.append(dict(case=case,setup=setup,added="",**row))
                        if case=="clean" and row["error"]:
                            assert float(row["error"])<1e-7 and row["resolved"] in ("",row["target"]),row
                    # Only add a channel if the 11-channel fit is ambiguous and
                    # the predicted difference reaches the specified resolution.
                    row = planned_fit
                    suggested = p/(case+"design")/"augmented.csv"
                    added = ""
                    if row["status"]=="ambiguous" and suggested.exists():
                        added = read(suggested)[-1]["channel"]
                        row = infer(args,p/(case+"adaptive"),before,after,suggested,pair,*opts)
                    results.append(dict(case=case,setup="adaptive",added=added,**row))
    save(args.out/"pair-sweep.csv",results)
    for case in ("clean","noise"):
        for setup in ("distributed","design","adaptive"):
            group = [r for r in results if r["case"]==case and r["setup"]==setup]
            ok = sum(r["resolved"]==r["target"] for r in group)
            unsure = sum(not r["resolved"] for r in group)
            print(case,setup,"correct",ok,"unresolved",unsure,"wrong",len(group)-ok-unsure,flush=True)


def replay(args,d,before,after):
    # Neither held channel belongs to the candidate pool. Use only the
    # solver's exported graph and explicit loads to predict these flows.
    fitted = d/"adaptive"
    a,b = read(before),read(after)
    for name,beat,law in (("base",a,fitted/"baseline.csv"),("fit",b,fitted/"estimated.csv")):
        q = d/(name+"-q.csv")
        save(q,[dict(t=r["t"],q_m3_s=r["root_mid_q"]) for r in beat])
        run(args.periodic,fitted/"operating-tree.csv",law,q,d/name,"--resistance","explicit",*common)
    x,y = [read(d/name/"full.csv") for name in ("base","fit")]
    assert len(x)==len(y)==len(a)==len(b)==1000
    traces = [dict(t=r["t"]) for r in a]
    scores = {}
    for k in held:
        obs = bandlimited([float(v[k])-float(u[k]) for u,v in zip(a,b)])
        pred = [float(v[k])-float(u[k]) for u,v in zip(x,y)]
        scores[k+"_L2"] = math.sqrt(sum((u-v)**2 for u,v in zip(pred,obs))/sum(v*v for v in obs))
        for r,u,v in zip(traces,obs,pred):
            r[k+"_measured"],r[k+"_predicted"] = u,v
    root = [r for r in read(d/"adaptive/fit.csv") if r["channel"]=="root_mid_p"]
    for r,s in zip(traces,root):
        r.update({k:float(v) for k,v in s.items() if k not in ("t","channel")})
    scores["interaction_peak_pa"] = max(abs(r["interaction_delta"]) for r in traces)
    scores["root_mean_delta_pa"] = sum(r["observed_delta"] for r in traces)/len(traces)
    return scores,traces


def nonlinear(args,d,before,scores,traces):
    # One more 14-beat forward run from rest, now using the inferred loads.
    estimated = read(d/"adaptive/estimated.csv")
    total = [dict(id=r["id"],r_pa_s_m3=float(r["rp_pa_s_m3"])+float(r["rd_pa_s_m3"]),
                  c_m3_pa=r["c_m3_pa"]) for r in estimated]
    save(d/"replay-loads.csv",total)
    if args.native:
        run(args.native,graph,d/"replay-loads.csv",args.out/"q.csv",d/"replay","14","1")
        extract(d/"replay",d/"replay.csv")
        replay = d/"replay.csv"
    else:
        archived = read(examples/"pair1-replay-loads.csv")
        assert len(archived)==len(total)
        for old,new in zip(archived,total):
            assert old["id"]==new["id"]
            for key in ("r_pa_s_m3","c_m3_pa"):
                assert math.isclose(float(old[key]),float(new[key]),rel_tol=1e-6)
        replay = examples/"pair1-replay.csv"
    base,rerun = read(before),read(replay)
    assert len(base)==len(rerun)==len(traces)==1000
    for a,b in zip(base,rerun):
        assert a["t"]==b["t"] and abs(float(a["root_mid_q"])-float(b["root_mid_q"]))<1e-14
    for key in held:
        obs = [r[key+"_measured"] for r in traces]
        delta = bandlimited([float(v[key])-float(u[key]) for u,v in zip(base,rerun)])
        scores[key+"_native_L2"] = math.sqrt(sum((u-v)**2 for u,v in zip(delta,obs))/sum(v*v for v in obs))
        for r,v in zip(traces,delta):
            r[key+"_replay"] = v
    save(args.out/"pair-held.csv",traces)


def paired(args):
    planned = design(args,args.out,1000,op)
    save(args.out/"pair-design.csv",read(args.out/"layout/design.csv"))
    change(args.out/"loads-pair.csv",native_sites)
    results,checks,suggestions = [],[],[]
    for mesh in (1,2):
        d = args.out/f"grid{mesh}"
        d.mkdir()
        beats = []
        for side in ("before","after"):
            path = examples/f"pair{mesh}-{side}.csv"
            if args.native:
                path = d/(side+".csv")
                src = d/(side+"-raw")
                if side=="before" and args.baseline:
                    src = args.baseline/f"grid{mesh}"
                else:
                    law = loads if side=="before" else args.out/"loads-pair.csv"
                    run(args.native,graph,law,args.out/"q.csv",src,"14",str(mesh))
                extract(src,path)
            beats.append(path)
        for name,layout in [("root",sensors["root"]),("rest",sensors["branches"]),
                            ("branches",sensors["branches"]),("distributed",sensors["distributed"]),
                            ("design",planned),("adaptive",d/"design/augmented.csv"),("all",pool)]:
            opt = [] if name in ("root","rest") else list(op)
            if name=="design":
                opt.extend(["--suggest",pool])
            row = infer(args,d/name,*beats,layout,native_sites,*opt)
            results.append(dict(mesh=mesh,setup=name,n=len(read(layout)),**row))
            print(mesh,name,row["status"],row["best"],row["error"],flush=True)
            if name=="design":
                extra = read(d/"design/suggestions.csv")
                suggestions.extend(dict(mesh=mesh,**r) for r in extra)
                assert row["status"]=="ambiguous" and extra[0]["channel"]=="m9_mid_q"
                assert not (d/"design/estimated.csv").exists()
            if name=="adaptive":
                assert row["resolved"]==row["target"] and float(row["error"])<.15
                for k,v in zip(("rd_factor_1","c_factor_1","rd_factor_2","c_factor_2"),(.65,1.35,1.6,.7)):
                    assert abs(float(row[k])/v-1)<.15,row
                scores,traces = replay(args,d,*beats)
                if mesh==1:
                    nonlinear(args,d,beats[0],scores,traces)
                else:
                    scores.update({k+"_native_L2":"" for k in held})
                    save(args.out/"pair-reflection.csv",read(d/name/"reflection.csv"))
                checks.append(dict(mesh=mesh,**scores))
    save(args.out/"pair-native.csv",results)
    save(args.out/"pair-replay.csv",checks)
    save(args.out/"pair-suggestions.csv",suggestions)


if __name__=="__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    for name in ("infer","periodic","out"):
        parser.add_argument(name,type=Path)
    parser.add_argument("--native",type=Path,help="eon-wave-55 executable")
    parser.add_argument("--baseline",type=Path,help="reuse native grid1 and grid2")
    args = parser.parse_args()
    if args.baseline and not args.native:
        parser.error("--baseline requires --native")
    args.out.mkdir(parents=True)
    paired(args)
    sweep(args)
