"""Re-evaluate sparse candidates with the 55-artery finite-volume solver.

Assumes the supplied 55-segment benchmark, SI units, common inflow, total
resistance and 1050 kg/m^3. Candidate replay never changes the inverse fit.
"""
import argparse
import math
from pathlib import Path
import subprocess
import sys

from validate_pairs import read, save, run, bandlimited, examples, graph, loads, rp


def candidate_loads(folder, rank):
    rows = read(loads)
    by_id = {r["id"]:r for r in rows}
    for r in read(folder/"parameters.csv"):
        if int(r["rank"])==rank:
            z = rp(r["id"])
            x = by_id[r["id"]]
            x["r_pa_s_m3"] = z+float(r["rd_factor"])*(float(x["r_pa_s_m3"])-z)
            x["c_m3_pa"] = float(x["c_m3_pa"])*float(r["c_factor"])
    return rows


def extract(src, dest, columns):
    beats = read(src/"beats.csv")
    if len(beats)!=14 or float(beats[-1]["root_change_pa"])>=.2:
        raise ValueError("last beat has not converged")
    records = read(src/"full.csv")
    if len(records)!=1000:
        raise ValueError("expected 1000 samples")
    save(dest,[{k:r[k] for k in columns} for r in records])


def replay(inverse,before,after,channels,d,count,driver=None,archive=None,held=()):
    """Score each candidate on the original sensors. Held data never enter ranking."""
    d.mkdir(parents=True)
    a,b = read(before),read(after)
    candidates = read(inverse/"ranking.csv")
    if count<1 or count>len(candidates):
        raise ValueError("insufficient candidates for requested count")
    selected = {r["channel"]:float(r["scale"]) for r in read(channels)}
    if not selected or any(k in selected for k in held):
        raise ValueError("missing sensors or overlapping holdouts")
    with (d/"q.csv").open("wb") as f:
        subprocess.run([sys.executable,examples/"inflow.py"],stdout=f,check=True)
    q = read(d/"q.csv")
    def aligned(rows):
        return len(rows)==len(q)==1000 and all(abs(float(x["t"])-float(y["t"]))<1e-10 and
            abs(float(x["root_mid_q"])-float(y["q_m3_s"]))<1e-14 for x,y in zip(rows,q))
    if not aligned(a) or not aligned(b):
        raise ValueError("expected aligned benchmark beats with the same inflow")
    def delta(rows,key):
        return bandlimited([float(y[key])-float(x[key]) for x,y in zip(a,rows)])
    obs = {k:delta(b,k) for k in [*selected,*held]}
    traces = [dict(t=r["t"]) for r in a]
    for k in held:
        for t,v in zip(traces,obs[k]):
            t[k+"_observed"] = v
    def energy(data):
        return math.fsum((v/scale)**2 for k,scale in selected.items() for v in data[k])
    summary = []
    for i,item in enumerate(candidates[:count],1):
        rows = candidate_loads(inverse,i)
        law = d/f"rank{i}-loads.csv"
        save(law,rows)
        if driver:
            folder = d/f"raw{i}"
            run(driver,graph,law,d/"q.csv",folder,"14","1")
            dest = d/f"rank{i}.csv"
            extract(folder,dest,["t","root_mid_q",*selected,*held])
        else:
            saved = read(archive/f"sparse-rank{i}-loads.csv")
            if len(saved)!=len(rows) or any(old["id"]!=new["id"] or
                    any(not math.isclose(float(old[k]),float(new[k]),rel_tol=1e-6)
                        for k in ("r_pa_s_m3","c_m3_pa")) for old,new in zip(saved,rows)):
                raise ValueError("archive belongs to different parameters")
            dest = archive/f"sparse-rank{i}.csv"
        data = read(dest)
        if not aligned(data):
            raise ValueError("unaligned replay")
        errors = {}
        record = dict(linear_rank=i,ids=item["ids"],linear_L2=item["relative_error"])
        for key,target in obs.items():
            prediction = delta(data,key)
            errors[key] = [u-v for u,v in zip(prediction,target)]
            if key in held:
                record[key+"_L2"] = math.sqrt(sum(x*x for x in errors[key])/sum(x*x for x in target))
                for t,v in zip(traces,prediction):
                    t[key+f"_rank{i}"] = v
        record["native_L2"] = math.sqrt(energy(errors)/energy(obs))
        summary.append(record)
    summary.sort(key=lambda r:r["native_L2"])
    save(d/"scores.csv",summary)
    if held:
        save(d/"held.csv",traces)
    return summary,traces


if __name__=="__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    for name in ("driver","inverse","before","after","channels","out"):
        parser.add_argument(name,type=Path)
    parser.add_argument("--count",type=int,default=2)
    args = parser.parse_args()
    scores,_ = replay(args.inverse,args.before,args.after,args.channels,args.out,args.count,driver=args.driver)
    for row in scores:
        print(row["ids"],"nonlinear relative L2",row["native_L2"])
