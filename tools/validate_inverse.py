"""Single RCR inverse benchmark. Python standard library only.

From the repository root: python tools/validate_inverse.py INFER PERIODIC NEW_DIR
Use --native DRIVER to recompute both paired meshes, optionally with --baseline
pointing at a directory with precomputed grid1/full.csv and grid2/full.csv.
"""
import argparse
import cmath
import csv
import math
from pathlib import Path
import random
import subprocess
import sys
import tempfile

repo = Path(__file__).resolve().parents[1]
examples = repo/"examples"/"alastruey2009"
graph = examples/"arteries.csv"
loads = examples/"loads.csv"
sensors = {"root": examples/"root-sensor.csv", "branches": examples/"branch-sensors.csv",
           "distributed": examples/"distributed-sensors.csv"}
common = ["--rho", "1050", "--mu", ".004", "--bins", "12"]
held = ["m44_mid_q", "m47_mid_p"]
columns = ["t", "root_mid_q", "root_mid_p", "m42_mid_q", "m43_mid_q", *held]


def read(path):
    with path.open() as stream:
        return list(csv.DictReader(stream))


def save(path, rows):
    with path.open("w", newline="") as stream:
        writer = csv.DictWriter(stream, fieldnames=list(rows[0]), lineterminator="\n")
        writer.writeheader()
        writer.writerows(rows)


def run(*cmd):
    subprocess.run(cmd, check=True, stdout=subprocess.DEVNULL)


def changed_loads(path, site):
    edges = {row["id"]: row for row in read(graph)}
    rcr = read(loads)
    r = next(x for x in rcr if x["id"]==site)
    z = 1050*float(edges[site]["c_m_s"])/float(edges[site]["area_m2"])
    r["r_pa_s_m3"] = z+1.6*(float(r["r_pa_s_m3"])-z)
    r["c_m3_pa"] = .7*float(r["c_m3_pa"])
    save(path,rcr)


def extract(source, dest):
    rows = [{k:r[k] for k in columns} for r in read(source/"full.csv")]
    beats = read(source/"beats.csv")
    assert len(rows)==1000 and len(beats)==14 and float(beats[-1]["root_change_pa"])<.2
    save(dest,rows)


def estimate(args, before, after, setup, dest, site, wall=0.):
    run(args.infer, graph, loads, before, after, sensors[setup], dest, "--resistance", "total",
        *common, "--wall-time", str(wall))
    status, = read(dest/"status.csv")
    ranking = read(dest/"ranking.csv")
    target = next((r for r in ranking if r["id"]==site), {})
    result = dict(target=site,setup=setup,status=status["status"],resolved=status["resolved_id"],
                  competitive=status["competitive_count"],representative=ranking[0]["id"] if ranking else "",
                  target_rank=target.get("rank",""),best_error=ranking[0]["relative_error"] if ranking else "",
                  target_error=target.get("relative_error",""),rd_factor=target.get("rd_factor",""),
                  c_factor=target.get("c_factor",""))
    return result, ranking


def synthetic(args):
    # All 28 sites use the same change. Both layouts see identical noise on shared channels.
    # Compare to a repeat with independent, reproducible additive noise.
    results = []
    rng = random.Random(17047)
    scales = [(r["channel"],float(r["scale"])) for r in read(sensors["distributed"])]
    with tempfile.TemporaryDirectory() as tmp:
        d = Path(tmp)
        q = d/"inflow.csv"
        with q.open("wb") as stream:
            subprocess.run([sys.executable, examples/"inflow.py", "128"],check=True,stdout=stream)
        opts = [*common,"--resistance","total","--wall-time",".0025"]
        run(args.periodic,graph,loads,q,d/"base",*opts)
        base = d/"base/full.csv"
        for load in read(loads):
            site = load["id"]
            with tempfile.TemporaryDirectory(dir=d) as scratch:
                p = Path(scratch)
                changed_loads(p/"rcr.csv",site)
                run(args.periodic,graph,p/"rcr.csv",q,p/"changed",*opts)
                after = p/"changed/full.csv"
                for case in ("clean","noise"):
                    if case=="noise":
                        for src,target in [(base,p/"before.csv"),(after,p/"after.csv")]:
                            data = read(src)
                            for row in data:
                                for k,sigma in scales:
                                    row[k] = float(row[k])+rng.gauss(0,sigma)
                            save(target,data)
                        before, altered = p/"before.csv",p/"after.csv"
                    else:
                        before, altered = base,after
                    for layout in ("branches","distributed"):
                        result, ranking = estimate(args,before,altered,layout,p/(case+layout),site,.0025)
                        results.append(dict(case=case,**result))
                        if case=="clean" and ranking:
                            assert float(result["target_error"])<1e-7
                            assert abs(float(result["rd_factor"])-1.6)<1e-6
                            assert abs(float(result["c_factor"])-.7)<1e-6
                            assert result["resolved"] in ("",site)
    save(args.out/"inverse-sweep.csv",results)
    for case in ("clean","noise"):
        for layout in ("branches","distributed"):
            group = [r for r in results if r["case"]==case and r["setup"]==layout]
            ok = sum(r["resolved"]==r["target"] for r in group)
            unsure = sum(not r["resolved"] for r in group)
            print(case,layout,"correct",ok,"unresolved",unsure,"wrong",len(group)-ok-unsure,flush=True)


def bandlimited(delta):
    n=len(delta)
    coefs=[sum(v*cmath.exp(-2j*math.pi*k*i/n) for i,v in enumerate(delta))/n for k in range(13)]
    return [coefs[0].real+2*sum((a*cmath.exp(2j*math.pi*k*i/n)).real for k,a in enumerate(coefs) if k)
            for i in range(n)]


def held_out(args, d, before, after):
    # Forward replay using only the inferred load file, tested on two
    # additional signals never used by eon-infer.
    a,b = read(before),read(after)
    with tempfile.TemporaryDirectory() as tmp:
        folder = Path(tmp)
        for name,data,law,mode in [("before",a,loads,"total"),
                                  ("after",b,d/"branches/estimated.csv","explicit")]:
            q = folder/(name+".csv")
            save(q,[dict(t=r["t"],q_m3_s=r["root_mid_q"]) for r in data])
            run(args.periodic,graph,law,q,folder/name,"--resistance",mode,*common)
        x,y = [read(folder/name/"full.csv") for name in ("before","after")]
    assert len(a)==len(b)==len(x)==len(y)==1000
    scores={}
    traces=[dict(t=r["t"]) for r in a]
    for key in held:
        obs = bandlimited([float(v[key])-float(u[key]) for u,v in zip(a,b)])
        pred = [float(v[key])-float(u[key]) for u,v in zip(x,y)]
        scores[key+"_L2"] = math.sqrt(sum((u-v)**2 for u,v in zip(pred,obs))/sum(v*v for v in obs))
        for row,u,v in zip(traces,obs,pred):
            row[key+"_native"]=u
            row[key+"_predicted"]=v
    save(d/"held.csv", traces)
    return scores


def nonlinear_replay(args, before, after):
    # One independent follow-up solve on mesh 1, using the inferred loads.
    d = args.out/"grid1"
    estimated = read(d/"branches/estimated.csv")
    total = [dict(id=r["id"],r_pa_s_m3=float(r["rp_pa_s_m3"])+float(r["rd_pa_s_m3"]),
                  c_m3_pa=r["c_m3_pa"]) for r in estimated]
    save(d/"replay-loads.csv",total)
    if args.native:
        run(args.native,graph,d/"replay-loads.csv",args.out/"inflow.csv",d/"replay","14","1")
        extract(d/"replay",d/"replay.csv")
        replay = d/"replay.csv"
    elif args.raw:
        extract(args.raw/"grid1/replay",d/"replay.csv")
        replay = d/"replay.csv"
    else:
        # Do not claim that an archive corresponds to a different fit.
        saved = read(examples/"inverse1-replay-loads.csv")
        assert len(saved)==len(total)
        for a,b in zip(saved,total):
            assert a["id"]==b["id"]
            for key in ("r_pa_s_m3","c_m3_pa"):
                assert math.isclose(float(a[key]),float(b[key]),rel_tol=1e-6)
        replay = examples/"inverse1-replay.csv"
    base, experiment, rerun = map(read,(before,after,replay))
    traces = read(d/"held.csv")
    assert len(base)==len(experiment)==len(rerun)==len(traces)==1000
    for a,b,c in zip(base,experiment,rerun):
        assert a["t"]==b["t"]==c["t"]
        assert abs(float(a["root_mid_q"])-float(c["root_mid_q"]))<1e-14
    summary=[]
    for key in held:
        delta = bandlimited([float(r[key])-float(b[key]) for r,b in zip(rerun,base)])
        target = [float(r[key+"_native"]) for r in traces]
        linear = [float(r[key+"_predicted"]) for r in traces]
        def relative(x):
            return math.sqrt(sum((u-v)**2 for u,v in zip(x,target))/sum(v*v for v in target))
        for row,v in zip(traces,delta):
            row[key+"_replay"]=v
        summary.append(dict(mesh=1,channel=key,linear_L2=relative(linear),replay_L2=relative(delta)))
        print(summary[-1],flush=True)
    save(args.out/"inverse-held.csv",traces)
    save(args.out/"inverse-replay.csv",summary)


def paired(args):
    results=[]
    ranking=[]
    changed_loads(args.out/"load47.csv","47")
    if args.native:
        with (args.out/"inflow.csv").open("wb") as f:
            subprocess.run([sys.executable,examples/"inflow.py"],stdout=f,check=True)
    for mesh in (1,2):
        d=args.out/f"grid{mesh}"
        d.mkdir()
        if args.native or args.raw:
            for side in ("before","after"):
                source = d/(side+"-raw")
                if args.raw:
                    source=args.raw/f"grid{mesh}"/side
                elif side=="before" and args.baseline:
                    source=args.baseline/f"grid{mesh}"
                else:
                    law=loads if side=="before" else args.out/"load47.csv"
                    run(args.native,graph,law,args.out/"inflow.csv",source,"14",str(mesh))
                extract(source,d/(side+".csv"))
            before,after=d/"before.csv",d/"after.csv"
        else:
            before,after=[examples/f"inverse{mesh}-{s}.csv" for s in ("before","after")]
        for setup in ("root","branches"):
            result, fits = estimate(args,before,after,setup,d/setup,"47")
            scores = {k+"_L2":"" for k in held}
            if setup=="root":
                assert result["status"]=="ambiguous"
                pair=[float(r["relative_error"]) for r in fits if r["id"] in ("47","53")]
                assert len(pair)==2 and abs(pair[0]-pair[1])<1e-9
            else:
                assert result["resolved"]=="47"
                assert abs(float(result["rd_factor"])/1.6-1)<.1
                assert abs(float(result["c_factor"])/.7-1)<.15
                scores = held_out(args,d,before,after)
            results.append(dict(mesh=mesh,**result,**scores))
            ranking.extend(dict(mesh=mesh,setup=setup,**r) for r in fits)
            print(results[-1],flush=True)
        if mesh==1:
            nonlinear_replay(args,before,after)
    save(args.out/"inverse-native.csv",results)
    save(args.out/"inverse-ranking.csv",ranking)


if __name__=="__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    for name in ("infer","periodic","out"):
        parser.add_argument(name,type=Path)
    group=parser.add_mutually_exclusive_group()
    group.add_argument("--native",type=Path,help="eon-wave-55 executable")
    group.add_argument("--raw",type=Path,help="grid1 and grid2 with before/after and grid1/replay native outputs")
    parser.add_argument("--baseline",type=Path,help="reuse native baseline folders grid1 and grid2")
    args=parser.parse_args()
    if args.baseline and not args.native:
        parser.error("--baseline requires --native")
    args.out.mkdir(parents=True)
    synthetic(args)
    paired(args)
