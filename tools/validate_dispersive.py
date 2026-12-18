"""Compare startup wave tracking with the independent steady harmonic solver."""
import cmath
import csv
import math
from pathlib import Path
import subprocess
import sys
import tempfile

import silicone37

examples = Path(__file__).resolve().parents[1]/"examples"


def rows(path):
    with path.open() as stream:
        yield from csv.DictReader(stream)


def write(path, data):
    with path.open("w", newline="") as f:
        out = csv.DictWriter(f, fieldnames=data[0], lineterminator="\n")
        out.writeheader()
        out.writerows(data)


def norm(x):
    return math.sqrt(math.fsum(abs(v)**2 for v in x))


def error(a, b):
    assert len(a) == len(b)
    return norm([x-y for x, y in zip(a, b)])/norm(b)


def sine_drive(path, n):
    write(path, [dict(t=j/n, q_m3_s=1e-6*sum(math.sin(2*math.pi*k*j/n) for k in range(1, 21)))
                 for j in range(n)])


def phasor(values, k):
    return sum(x*cmath.exp(-2j*math.pi*k*j/len(values)) for j,x in enumerate(values))/len(values)


def silicone():
    vessels = list(rows(examples/"alastruey2011/table2.csv"))
    folder, mids, _ = silicone37.mesh(dest, 9, vessels, 1050.)
    selected = {name:i for name,i in mids.items() if i in ("15","24","30")}
    assert len(selected)==3
    first = next(rows(folder/"graph.csv"))["id"]
    n, beats = 4000, 16
    sine_drive(folder/"pulse.csv", n)
    sine_drive(folder/"tones.csv", 128)
    tables, summary = [], []
    for mode in ("elastic", "voigt"):
        opts = ["--resistance", "pure", "--rho", "1050", "--mu", ".0025"]
        if mode=="voigt":
            opts += ["--walls", folder/"walls.csv"]
        with tempfile.TemporaryDirectory() as tmp:
            ref = Path(tmp)/"ref"
            subprocess.run([periodic, folder/"graph.csv", folder/"r.csv", folder/"tones.csv",
                            ref, "--bins", "20", *opts], check=True)
            harmonics = [r for r in rows(ref/"harmonics.csv") if r["id"] in selected and float(r["hz"])>0]
        for name,i in selected.items():
            with tempfile.TemporaryDirectory() as tmp:
                out = Path(tmp)/"run"
                subprocess.run([tracker, folder/"graph.csv", first, name, ".5", str(beats), out,
                                "--loads", folder/"r.csv", "--inflow", folder/"pulse.csv",
                                "--beats", str(beats), *opts], check=True)
                flow = [float(r["q_m3_s"]) for r in rows(out/"response.csv")]
            assert len(flow)==n*beats
            predicted, reference = [], []
            for h in harmonics:
                if h["id"]!=name:
                    continue
                k = round(float(h["hz"]))
                q0 = complex(float(h["q_mid_re"]),float(h["q_mid_im"]))
                q1 = phasor(flow[-n:], k)
                predicted.append(q1)
                reference.append(q0)
                tables.append(dict(id=i,mode=mode,hz=k,gain=abs(q1)/5e-7,reference_gain=abs(q0)/5e-7,
                                   phase_error_deg=math.degrees(cmath.phase(q1/q0))))
            assert len(reference)==20
            summary.append(dict(id=i,mode=mode,complex_L2=error(predicted,reference),
                                last_two_beats_L2=error(flow[-n:],flow[-2*n:-n]),
                                gain_1_4=norm(predicted[:4])/5e-7,gain_5_20=norm(predicted[4:])/5e-7))
            print(summary[-1],flush=True)
    write(dest/"cq37.csv",tables)
    write(dest/"cq37-check.csv",summary)
    assert all(x["complex_L2"]<.005 and x["last_two_beats_L2"]<.001 for x in summary)
    assert all(v["gain_5_20"] < e["gain_5_20"] for v,e in zip(summary[3:],summary[:3]))


def arterial():
    source = examples/"alastruey2009"
    graph, loads = source/"arteries.csv", source/"loads.csv"
    drive = dest/"beat.csv"
    n, beats = 1000, 18
    with drive.open("wb") as stream:
        subprocess.run([sys.executable, source/"inflow.py",str(n)], stdout=stream, check=True)
    opts = ["--resistance","total","--rho","1050","--mu",".004","--wall-time",".0025"]
    with tempfile.TemporaryDirectory() as tmp:
        ref = Path(tmp)/"periodic"
        subprocess.run([periodic,graph,loads,drive,ref,"--bins","120",*opts],check=True)
        reference = [(float(r["m27_mid_p"]),float(r["m27_mid_q"])) for r in rows(ref/"full.csv")]
    results = []
    records = [dict(t=i/n) for i in range(n)]
    for steps in (1,2):
        with tempfile.TemporaryDirectory() as tmp:
            out = Path(tmp)/"run"
            subprocess.run([tracker,graph,"1","27",".5",str(beats),out,"--inflow",drive,"--loads",loads,
                            "--substeps",str(steps),"--beats",str(beats),*opts],check=True)
            signals = list(rows(out/"response.csv"))
            history = list(rows(out/"history.csv"))
        assert len(signals)==len(history)==n*beats
        for index,field in enumerate(("p_pa","q_m3_s")):
            ref = [pair[index] for pair in reference]
            values = [float(r[field]) for r in signals]
            for beat in range(beats):
                y = values[beat*n:(beat+1)*n]
                results.append(dict(substeps=steps,beat=beat+1,field=field,mean=math.fsum(y)/n,
                                    relative_L2=error(y,ref),peak=max(y),trough=min(y)))
            print(results[-1],flush=True)
            if steps==2:
                for j,row in enumerate(records):
                    row["periodic_"+field]=ref[j]
                    row["total_"+field]=values[-n+j]
                    row["past_"+field]=float(history[-n+j]["past_"+field])
                    row["current_"+field]=float(history[-n+j]["current_"+field])
    write(dest/"cq55-history.csv",records)
    write(dest/"cq55.csv",results)
    for field in ("p_pa","q_m3_s"):
        a,b = [r["relative_L2"] for r in results if r["field"]==field and r["beat"]==beats]
        assert b<a and b<.0002, (field,a,b)


def elastic_limit():
    # Compare to the archived, independently computed 0.15 native pair.
    # The native run used inviscid elastic walls, so keep both losses off.
    source = examples/"alastruey2009"
    archived = examples.parent/"validation"
    results = []
    for site, edge, at, fields in [("root","1","0",["pb_pa"]), ("probe","27",".5",["p_pa","q_m3_s"])]:
        reference = list(rows(archived/f"rcr-{site}.csv"))
        with tempfile.TemporaryDirectory() as tmp:
            out = Path(tmp)/"run"
            subprocess.run([tracker,source/"arteries.csv","1",edge,at,".5",out,
                            "--inflow",source/"pulse40ms.csv","--loads",source/"loads.csv",
                            "--resistance","total","--rho","1050","--substeps","4"],check=True)
            table = list(rows(out/"peripheral.csv"))
        assert len(reference)==len(table)==2000
        assert all(abs(float(a["t"])-float(b["t"]))<1e-12 for a,b in zip(reference,table))
        for key in fields:
            test = [float(r["peripheral_"+key]) for r in table]
            delay = [float(r["peripheral_"+key]) for r in reference]
            native = [float(r["native2_"+key]) for r in reference]
            results.append(dict(site=site,field=key,delay_L2=error(test,delay),native_L2=error(test,native)))
    write(dest/"cq55-elastic.csv",results)
    assert all(r["delay_L2"]<.002 and r["native_L2"]<.005 for r in results)


if __name__ == "__main__":
    tracker, periodic, dest = map(Path, sys.argv[1:4])
    dest.mkdir(parents=True)
    elastic_limit()
    arterial()
    silicone()
