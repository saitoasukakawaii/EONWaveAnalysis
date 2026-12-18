"""Sparse source selection, independent noisy repeats and nonlinear replay."""
import argparse
import math
from pathlib import Path
import random
import subprocess
import sys
import tempfile
from validate_pairs import (read, save, run, change, design, scales, examples, common,
                            graph, loads, pool, op, rp, bandlimited)

sites = {"11":(.65,1.35),"26":(1.28,.82),"47":(1.60,.70)}
layout = examples/"sparse-sensors.csv"
check_channels = ["m11_mid_q","m26_mid_q","m47_mid_q","m27_mid_q"]
columns = ["t","root_mid_q",*(r["channel"] for r in read(layout)),*check_channels]


def infer(args,before,after,channels,out,limit,*opts):
    run(args.infer,graph,loads,before,after,channels,out,"--resistance","total",
        "--sparse",str(limit),*common,*opts)
    state, = read(out/"status.csv")
    ranking = read(out/"ranking.csv")
    assert int(state["models"])==len(ranking)==(0 if state["status"]=="no_signal"
        else sum(math.comb(28,k) for k in range(limit+1)))
    assert bool(state["resolved_ids"])==(out/"estimated.csv").exists()
    return state,ranking


def sweep(args):
    # First repeat matches 0.18 including the order of all noise draws.
    opts = ["--wall-time",".0025"]
    ids = [r["id"] for r in read(loads)]
    generators = [random.Random(18047+j) for j in range(5)]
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
                for j,rng in enumerate([None,*generators]):
                    before,after = d/"base/full.csv",p/"trial/full.csv"
                    if rng is not None:
                        for src,dst in ((before,p/"a.csv"),(after,p/"b.csv")):
                            data = read(src)
                            for r in data:
                                for k,s in scales:
                                    r[k] = float(r[k])+rng.gauss(0,s)
                            save(dst,data)
                        before,after = p/"a.csv",p/"b.csv"
                    out = p/f"fit{j}"
                    state,ranking = infer(args,before,after,planned,out,2,*opts)
                    truth = "+".join(pair)
                    leader = ranking[0] if ranking else {}
                    if not j:
                        assert state["resolved_ids"] in ("",truth)
                        if ranking:
                            assert min(float(r["relative_error"]) for r in ranking if r["ids"]==truth)<1e-7
                    covered,total = 0,0
                    if state["resolved_ids"]==truth:
                        for row in read(out/"uncertainty.csv"):
                            target = {pair[0]:{"rd":.65,"c":1.35},pair[1]:{"rd":1.6,"c":.7}}
                            error = abs(math.log(float(row["factor"])/target[row["id"]][row["parameter"]]))
                            covered += error<=1.96*float(row["conditional_log_se"])
                            total += 1
                    results.append(dict(case="noise" if j else "clean",seed=18046+j if j else "",
                        target=truth,status=state["status"],resolved=state["resolved_ids"],
                        leader=leader.get("ids",""),competitive=state["competitive_count"],
                        error=leader.get("relative_error",""),inflation=state["noise_inflation"],
                        covered=covered,parameters=total))
    save(args.out/"sparse-sweep.csv",results)
    for seed in ["",*range(18047,18052)]:
        group = [r for r in results if r["seed"]==seed]
        ok = sum(r["target"]==r["resolved"] for r in group)
        unsure = sum(not r["resolved"] for r in group)
        print(seed or "clean",ok,"correct",unsure,"unresolved",14-ok-unsure,"wrong",
              sum(r["covered"] for r in group),"/",sum(r["parameters"] for r in group),"covered",flush=True)


def triple(args):
    from replay_sparse55 import extract, replay
    rows = read(loads)
    for row in rows:
        i = row["id"]
        if i in sites:
            rd,c = sites[i]
            row["r_pa_s_m3"] = rp(i)+rd*(float(row["r_pa_s_m3"])-rp(i))
            row["c_m3_pa"] = c*float(row["c_m3_pa"])
    new = args.out/"triple.csv"
    save(new,rows)
    q = args.out/"q.csv"
    with q.open("wb") as f:
        subprocess.run([sys.executable,examples/"inflow.py"],stdout=f,check=True)
    results,root = [],[]
    for name in ("periodic","grid1","grid2"):
        d = args.out/name
        d.mkdir()
        beats = []
        for side,law in (("before",loads),("after",new)):
            raw = d/(side+"-raw")
            if name=="periodic":
                run(args.periodic,graph,law,q,raw,"--resistance","total",*common,"--wall-time",".0025")
                path = raw/"full.csv"
            elif args.native:
                if side=="before" and args.baseline:
                    raw = args.baseline/name
                else:
                    extra = ["--history"] if args.capture_history and name=="grid1" and side=="after" else []
                    run(args.native,graph,law,q,raw,"14",name[-1],*extra)
                path = d/(side+".csv")
                extract(raw,path,columns)
            else:
                path = examples/f"sparse{name[-1]}-{side}.csv"
            beats.append(path)
        opts = ["--wall-time",".0025"] if name=="periodic" else op
        state,rank = infer(args,*beats,layout,d/"inverse",3,*opts)
        if name=="periodic":
            assert state["resolved_ids"]=="+".join(sites) and float(rank[0]["relative_error"])<1e-7
            for row in read(d/"inverse/uncertainty.csv"):
                i = 0 if row["parameter"]=="rd" else 1
                assert abs(float(row["factor"])-sites[row["id"]][i])<1e-6
            save(args.out/"sparse-uncertainty.csv",read(d/"inverse/uncertainty.csv"))
            save(args.out/"sparse-reflection.csv",read(d/"inverse/reflection.csv"))
        else:
            assert state["status"]=="model_mismatch" and not (d/"inverse/uncertainty.csv").exists()
        signals = read(d/"inverse/fit.csv")
        assert len(signals)==12000
        for r in signals:
            s = float(r["drive_delta"])+sum(float(v) for k,v in r.items() if k.startswith("outlet_"))
            assert abs(s-float(r["predicted_delta"]))<(1e-8 if r["channel"]=="root_mid_p" else 1e-16)
            if name=="periodic" and r["channel"]=="root_mid_p":
                root.append(r)
        for r in rank[:2]:
            results.append(dict(model=name,status=state["status"],inflation=state["noise_inflation"],**r))
        print(name,state["status"],rank[0]["ids"],rank[0]["relative_error"],flush=True)
        if name=="grid1":
            scores,traces = replay(d/"inverse",*beats,layout,d/"replay",2,
                                    driver=args.native,archive=examples,held=check_channels)
            save(args.out/"sparse-replay.csv",scores)
            save(args.out/"sparse-held.csv",traces)
            print(scores,flush=True)
    save(args.out/"sparse-selection.csv",results)
    save(args.out/"sparse-pressure.csv",root)


if __name__=="__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    for name in ("infer","periodic","out"):
        parser.add_argument(name,type=Path)
    parser.add_argument("--native",type=Path,help="recompute the two meshes and both short-listed candidates")
    parser.add_argument("--capture-history",action="store_true",help="also export the grid1 zero-flow continuation")
    parser.add_argument("--baseline",type=Path,help="reuse native grid1 and grid2")
    args = parser.parse_args()
    if args.capture_history and not args.native:
        parser.error("--capture-history requires --native")
    if args.baseline and not args.native:
        parser.error("--baseline requires --native")
    args.out.mkdir(parents=True)
    triple(args)
    sweep(args)
