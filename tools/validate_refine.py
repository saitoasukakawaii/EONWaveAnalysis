"""Reproduce the 55-artery nonlinear calibration and two-beat pressure audit."""
import argparse
import math
from pathlib import Path
from refine55 import channels, diff, norm, project, refine
from validate_inverse import read, save, run, examples, common, graph, loads, bandlimited

sensors = examples/"sparse-sensors.csv"
before = examples/"sparse1-before.csv"
after = examples/"sparse1-after.csv"
held = ("m11_mid_q","m26_mid_q","m47_mid_q","m27_mid_q")


def validate_fits(args):
    inv = args.out/"initial"
    run(args.infer,graph,loads,before,after,sensors,inv,"--sparse","3","--resistance","total",
        "--wall-reference","10000",*common)
    cfg = argparse.Namespace(periodic=args.periodic,inverse=inv,before=before,after=after,
            sensors=sensors,out=args.out/"fit",steps=2,count=2,jobs=args.jobs,archive=not args.driver,
            driver=args.driver,history=False)
    winners = refine(cfg)
    a,b = read(before),read(after)
    selected = channels(sensors)
    assert not set(held).intersection(selected)
    assert winners[0]["ids"]=="11+26+47" and winners[0]["native_L2"]<.005
    trials = read(cfg.out/"iterations.csv")
    save(args.out/"refine-iterations.csv",trials)
    save(args.out/"refine-parameters.csv",read(cfg.out/"parameters.csv"))
    # Transfer the predicted *change* to the existing, independently
    # simulated finer-grid reference, without a second fit.
    fine_a,fine_b = [read(examples/f"sparse2-{side}.csv") for side in ("before","after")]
    fine_delta = diff(project(fine_b,selected),project(fine_a,selected))
    coarse_base = project(a,selected)
    measures = []
    traces = [dict(t=r["t"]) for r in a]
    ref = {k:project(b,{k:1}) for k in held}
    base = {k:project(a,{k:1}) for k in held}
    for key in held:
        for r,value in zip(traces,bandlimited([float(y[key])-float(x[key]) for x,y in zip(a,b)])):
            r[key+"_observed"] = value
    # Post-fit check only. No selection, stopping or gradient uses these four signals.
    for r in trials:
        rank,step = int(r["rank"]),int(r["step"])
        if args.driver:
            data = read(cfg.out/f"rank{rank}"/f"solve{step}"/"full.csv")
        else:
            name = f"refine{rank}-step{step}" if step else f"sparse-rank{rank}"
            data = read(examples/(name+".csv"))
        coarse_delta = diff(project(data,selected),coarse_base)
        cross_grid = norm(diff(coarse_delta,fine_delta))/norm(fine_delta)
        record = dict(rank=rank,ids=r["ids"],step=step,accepted=r["accepted"],
                      coarse_vs_fine_L2=cross_grid)
        for key in held:
            record[key+"_L2"] = norm(diff(project(data,{key:1}),ref[key]))/norm(diff(ref[key],base[key]))
            if step==next(v["step"] for v in winners if v["rank"]==rank):
                delta = bandlimited([float(z[key])-float(x[key]) for z,x in zip(data,a)])
                for row,v in zip(traces,delta):
                    row[key+f"_rank{rank}"] = v
        measures.append(record)
    save(args.out/"refine-held.csv",measures)
    save(args.out/"refine-traces.csv",traces)
    print("Held channels",measures[-1],flush=True)


def history(wave,case,out):
    ct = float((case/"compliance.txt").read_text())
    dest = out/"history"
    run(wave,case/"tree.csv",case/"full.csv",dest,"--rho","1050","--nonlinear","--events",".01",
        "--bins","12","--distributed",case/"terminal.csv",str(ct),"0","--arrest",case/"arrest.csv")
    grid = read(case/"beats.csv")
    assert len(grid)==14 and float(grid[-1]["root_change_pa"])<.2
    assert max(float(r["max_volume_residual_m3"]) for r in grid)<1e-14
    full = read(case/"full.csv")
    raw = read(case/"arrest.csv")
    check = read(dest/"history_check.csv")
    wi = read(dest/"history_intensity.csv")
    def inlet(name):
        return [r for r in read(dest/name) if r["id"]=="root"]
    h = inlet("history.csv")
    w2 = inlet("distributed.csv")
    w3 = inlet("windkessel3.csv")
    assert len(check)==len(raw)==2000 and len(full)==len(wi)==len(w2)==len(w3)==len(h)==1000
    p = [float(r["root_mid_p"]) for r in full]
    q = [float(r["root_mid_q"]) for r in full]
    rt = math.fsum(p)/math.fsum(q)
    tau = rt*ct
    assert abs(p[0]-float(raw[0]["p_pa"]))<1e-8
    assert all(abs(float(r["q_m3_s"]))<1e-14 for r in raw)

    # Independent RK4 integration of the W2 ODE using the slope of each
    # terminal-flow interval. Test both normal ejection and its suspension.
    ports = {}
    for r in read(case/"terminal.csv"):
        ports.setdefault(r["id"],[]).append(r)
    assert len(ports)==28
    def source(keys):
        values = [0.]*(len(keys)*1000)
        for rows in ports.values():
            assert len(rows)==1000 and rows[0]["q"]==rows[0]["zero_q"]
            rp,rd,c = (float(rows[0][key]) for key in ("rp","rd","c"))
            alpha = c*rp*rd/(rp+rd)
            for i,v in enumerate(float(r[key]) for key in keys for r in rows):
                values[i] += alpha*v
        return values
    def rk4(inflow,correction,target):
        dt = .001
        x = p[0]
        errors = [abs(target[0]-x)]
        for i in range(1,len(inflow)):
            rate = (correction[i]-correction[i-1])/dt
            lo,hi = inflow[i-1],inflow[i]
            def slope(y,drive):
                return (drive+rate-y/rt)/ct
            k1 = slope(x,lo)
            k2 = slope(x+dt*k1/2,(lo+hi)/2)
            k3 = slope(x+dt*k2/2,(lo+hi)/2)
            k4 = slope(x+dt*k3,hi)
            x += dt*(k1+2*k2+2*k3+k4)/6
            errors.append(abs(x-target[i]))
        return max(errors)
    normal = rk4(q,source(["q"]),[float(r["reservoir_pa"]) for r in w2])
    arrest = rk4([0.]*2000,source(["zero_q","zero_next_q"]),[float(r["w2_pa"]) for r in check])
    assert max(normal,arrest)<1e-7
    for i,(x,y,z) in enumerate(zip(w2,w3,h)):
        for r in (x,y):
            assert abs(float(r["reservoir_pa"])+float(r["excess_pa"])-p[i])<1e-8
        assert abs(sum(float(z[k]) for k in ("cycle_pa","previous_pa","older_pa"))-p[i])<1e-8
        assert abs(float(wi[i]["arrest_cycle_pa"])+float(raw[i]["p_pa"])-p[i])<1e-8
    summary = dict(ct_m3_pa=ct,rt_pa_s_m3=rt,tau_s=tau,rk4_normal_pa=normal,rk4_history_pa=arrest)
    for model in ("w2","exponential"):
        e = [float(r[model+"_error_pa"]) for r in check]
        summary[model+"_rmse_pa"] = norm(e)/math.sqrt(len(e))
        summary[model+"_max_pa"] = max(map(abs,e))
    for name in ("raw","arrest","w2","exponential"):
        fwd = math.fsum(float(r[name+"_forward_W_m2_s2"]) for r in wi)
        back = math.fsum(float(r[name+"_backward_W_m2_s2"]) for r in wi)
        summary[name+"_wi_ratio"] = -back/fwd
    save(out/"arrest-summary.csv",[summary])
    save(out/"arrest-pressure.csv",check)
    save(out/"arrest-intensity.csv",wi)
    print("History",summary,flush=True)


if __name__=="__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    for key in ("infer","periodic","wave","out"):
        parser.add_argument(key,type=Path)
    parser.add_argument("--driver",type=Path,help="recompute nonlinear fits with eon-wave-55")
    parser.add_argument("--history-case",type=Path,default=examples/"history55",
                        help="output directory of eon-wave-55 ... 14 1 --history")
    parser.add_argument("--jobs",type=int,choices=(1,2),default=1)
    args = parser.parse_args()
    args.out.mkdir(parents=True)
    validate_fits(args)
    history(args.wave,args.history_case,args.out)
