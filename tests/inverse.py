"""Paired inverse fits, symmetry, zero excitation and refusal to overinterpret."""
import cmath
import csv
import math
from pathlib import Path
import subprocess
import sys
import tempfile

infer, periodic = (Path(p).resolve() for p in sys.argv[1:3])
example = Path(__file__).resolve().parents[1]/"examples"/"alastruey2009"
header = (example/"arteries.csv").read_text().splitlines()[0]+"\n"
single = "1,a,b,.1,.001,5,test,0,0\n"
fork = ("1,a,b,.1,.001,5,test,0,\n2,b,c,.15,.0005,5,test,,0\n"
        "3,b,d,.15,.0005,5,test,,0\n")
signals = "channel,scale\nroot_mid_p,1\n"
params = "id,rp_pa_s_m3,rd_pa_s_m3,c_m3_pa\n"
options = ["--resistance","explicit","--bins","6","--rho","1000","--mu",".003",
           "--wall-time",".002"]
n = 96


def rows(file):
    with file.open() as stream:
        return list(csv.DictReader(stream))


def loads(ids, rd=1., c=1., both=False):
    return params+"".join(f"{i},1e7,{4e7*(rd if i==ids[0] or both else 1)},"
                         f"{2e-9*(c if i==ids[0] or both else 1)}\n" for i in ids)


def solve(name, rcr, amplitude=1., constant=False):
    pressure = tmp/(name+".csv")
    pressure.write_text(rcr)
    drive = tmp/"q.csv"
    with drive.open("w") as stream:
        print("t,q_m3_s",file=stream)
        for i in range(n):
            t = i/n
            q = 1 if constant else 1+.6*math.sin(2*math.pi*t)+.35*math.cos(6*math.pi*t)
            print(t,amplitude*1e-4*q,sep=",",file=stream)
    subprocess.run([periodic,graph,pressure,drive,tmp/name,*options],check=True,stdout=subprocess.DEVNULL)
    return tmp/name/"full.csv"


def run(name, before, after, sensors, *opts, status="resolved", error=None):
    selection = tmp/"use.csv"
    selection.write_text(sensors)
    out = tmp/name
    p = subprocess.run([infer,graph,tmp/"base.csv",before,after,selection,out,*options,*opts],
                       capture_output=True,text=True)
    if error:
        assert p.returncode and error in p.stderr and not out.exists(),p
        return
    assert not p.returncode,p
    s, = rows(out/"status.csv")
    assert s["status"]==status,(name,s,rows(out/"ranking.csv")[:2])
    assert bool(s["resolved_id"]) == (status=="resolved")
    assert (out/"estimated.csv").exists() == (status=="resolved")
    assert (out/"reflection.csv").exists() == (status=="resolved")
    assert (out/"fit.csv").exists() == (status!="no_signal")
    return rows(out/"ranking.csv")


def close(actual, expected):
    assert math.isclose(float(actual), expected, abs_tol=1e-7,rel_tol=1e-7),(actual,expected)


with tempfile.TemporaryDirectory() as folder:
    tmp = Path(folder)
    graph = tmp/"tree.csv"
    graph.write_text(header+single)
    base = solve("base",loads([1]))
    change = solve("change",loads([1],1.65,.72),amplitude=1.17)
    fit, = run("both",base,change,signals)
    close(fit["rd_factor"],1.65)
    close(fit["c_factor"],.72)
    assert float(fit["relative_error"])<1e-9
    check = rows(tmp/"both"/"fit.csv")
    assert len(check)==n and max(abs(float(r["residual"])) for r in check)<1e-5
    assert max(abs(float(r["drive_delta"])) for r in check)>100
    replay, = rows(tmp/"both"/"estimated.csv")
    close(replay["rp_pa_s_m3"],1e7)
    close(replay["rd_pa_s_m3"],4e7*1.65)
    close(float(replay["c_m3_pa"])/2e-9,.72)
    spectrum = rows(tmp/"both"/"reflection.csv")
    assert len(spectrum)==6
    for k,r in enumerate(spectrum,1):
        s=2j*math.pi*k
        series=22*math.pi*.003/.001**2+s*1000/.001
        shunt=s*.001/(1000*25)/(1+s*.002)
        z=cmath.sqrt(series*shunt)/shunt
        load=1e7+4e7*1.65/(1+s*4e7*1.65*2e-9*.72)
        close(r["hz"], k)
        assert abs(complex(float(r["after_re"]),float(r["after_im"]))-(load-z)/(load+z))<1e-8
    run("same",base,base,signals,status="no_signal")
    assert not run("onlydrive",base,solve("newflow",loads([1]),1.1),signals,status="no_signal")
    rd = solve("rdonly",loads([1],1.4))
    cap = solve("caponly",loads([1],1.,.65))
    close(run("rd",base,rd,signals,"--fit","rd")[0]["rd_factor"],1.4)
    close(run("cap",base,cap,signals,"--fit","c","--ac")[0]["c_factor"],.65)
    run("wrong",base,cap,signals,"--fit","rd",status="poor_fit")
    run("bound",base,rd,signals,"--fit","rd","--upper","1.38",status="boundary")
    dc = solve("dc",loads([1]),constant=True)
    dc2 = solve("dc2",loads([1],1.3),constant=True)
    run("singular",dc,dc2,signals,status="ill_conditioned")
    run("nodc",dc,dc2,signals,"--ac",status="no_signal")
    run("unobserved",base,rd,"channel,scale\nroot_mid_q,1\n",error="independent")
    run("invalid",base,rd,signals,"--lower","1",error="bounds")
    run("duplicate",base,rd,signals+"root_mid_p,2\n",error="duplicate")
    run("badscale",base,rd,"channel,scale\nroot_mid_p,0\n",error="invalid")
    mistimed = tmp/"bad.csv"
    lines = rd.read_text().splitlines()
    lines[2]="0.01,"+lines[2].split(",",1)[1]
    mistimed.write_text("\n".join(lines)+"\n")
    run("clock",base,mistimed,signals,error="aligned")

    graph.write_text(header+fork)
    base = solve("fork0",loads([2,3]))
    (tmp/"base.csv").write_text(loads([2,3]))
    changed = solve("fork1",loads([2,3],1.5,.8))
    candidates = run("root",base,changed,signals,status="ambiguous")
    assert len(candidates)==2 and all(r["competitive"]=="1" for r in candidates)
    assert all(float(r["relative_error"])<1e-9 for r in candidates)
    both = signals+"m2_mid_q,1e-8\nm3_mid_q,1e-8\n"
    best,second = run("branch",base,changed,both)
    assert best["id"]=="2" and second["competitive"]=="0"
    close(best["rd_factor"],1.5)
    close(best["c_factor"],.8)
    two = solve("multiple",loads([2,3],1.5,.8,both=True))
    run("model",base,two,both,status="poor_fit")
