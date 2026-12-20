"""Independent first-beat replay using an integer delay and one RCR."""
import csv
import math
from pathlib import Path
import subprocess
import sys
import tempfile

solver = Path(sys.argv[1])
example = Path(__file__).resolve().parents[1]/"examples"/"aramburu2024"/"heart.csv"
mmhg, rho, dt = 133.322387415, 1060., .0001
z, rd, c, delay = rho*5/.0002, 1.5e8, 1.2e-8, 100


def check(actual, expected, tol=1.e-8):
    assert abs(actual-expected)<tol, (actual, expected)


def records(path):
    with path.open() as file:
        for row in csv.DictReader(file):
            yield {k:float(v) for k,v in row.items() if v}


def hill(phase, m1, m2, t1, t2):
    a = (phase/t1)**m1
    return a/((1+a)*(1+(phase/t2)**m2))


def activation(offset, *par):
    # Normalize with a dense independent search.
    peak = max(hill(i/100000, *par) for i in range(100001))
    return [hill((i/8570-offset)%1, *par)/peak for i in range(8570)]


def valve(x, q, dp, xi, old_q, area, length, ko, kc):
    end = float(dp>=0)
    rate = ko if end else kc
    check(x, end+(xi-end)*math.exp(-dt*rate*abs(dp)/mmhg), 1.e-12)
    assert 0<=x<=1
    if x>1.e-6:
        # Evaluate the original differential equation, not its quadratic root.
        area *= x
        dv = area*dp/(rho*length)-abs(q)*q/(2*length*area)
        check(q-old_q, dt*dv, 5.e-14)
    else:
        assert abs(q)<1.e-7


with tempfile.TemporaryDirectory() as tmp:
    d = Path(tmp)/"心脏 回放"
    d.mkdir()
    graph, load = d/"graph", d/"load"
    graph.write_text("id,from,to,length_m,area_m2,c_m_s,c_source,r_from,r_to\na,0,1,.05,.0002,5,test,,\n")
    load.write_text(f"id,r_pa_s_m3,c_m3_pa\na,{rd},{c}\n")

    def run(name, *options, heart=example, error=None):
        folder = d/name
        proc = subprocess.run([solver,graph,load,heart,folder,"--resistance","distal","--beats","1",
                               *options], capture_output=True, text=True)
        if error:
            assert proc.returncode and error in proc.stderr and not folder.exists(), proc
        else:
            assert not proc.returncode, proc.stderr
        return folder

    out = run("pulse")
    assert abs(next(records(out/"beats.csv"))["volume_error_ml"])<1.e-6
    atrial = activation(.7,20,30,.1,.25)
    ventricular = activation(0,1.3,30,.18,.45)
    va, vv, ven, pc = 40.e-6, 115.e-6, 12*mmhg, 70*mmhg
    qa = qv = xa = xv = 0.
    # Absolute forward/backward characteristics start at half arterial pressure.
    f, b = [pc/2]*delay, [pc/2]*delay
    curve = list(records(out/"heart.csv"))
    arterial = list(records(out/"signals.csv"))
    assert len(curve)==len(arterial)==8570
    for j,(s,r) in enumerate(zip(curve, arterial)):
        check(s["t"],j*dt,1.e-14)
        a, v, ret = s["qavv_m3_s"], s["qao_m3_s"], s["qreturn_m3_s"]
        va += dt*(ret-a)
        vv += dt*(a-v)
        check(s["va_m3"], va, 1.e-16)
        check(s["vv_m3"], vv, 1.e-16)
        check(s["ea_pa_m3"]*1.e-6/mmhg,.2+.2*atrial[j])
        check(s["ev_pa_m3"]*1.e-6/mmhg,.065+1.905*ventricular[j])
        pa = s["ea_pa_m3"]*(va-5.5e-6)*(1-750*a)
        pv = s["ev_pa_m3"]*(vv-10.5e-6)*(1-140*v)
        check(s["pa_pa"],pa)
        check(s["pv_pa"],pv)
        check(ret,(s["pven_pa"]-pa)/(.05*mmhg*1e6),2e-15)
        pao = 2*b[j]+z*v
        check(s["pao_pa"],pao)
        check(r["root_mid_p"],pao)
        check(r["root_mid_q"],v,1.e-18)
        check(r["ma_mid_p"],f[j+delay//2]+b[j+delay//2])
        check(r["ma_mid_q"],(f[j+delay//2]-b[j+delay//2])/z,1.e-15)
        valve(s["xi_avv"],a,pa-pv,xa,qa,4.5e-4,.04,8,8)
        valve(s["xi_ao"],v,pv-pao,xv,qv,1.68e-4,.08,4,2)
        qa,qv,xa,xv = a,v,s["xi_avv"],s["xi_ao"]
        # Solve both capacitor equations as a 2 x 2 system.
        y1, y2 = c/dt+1/(2*z)+1/rd, 25e-6/mmhg/dt+1/rd
        rhs1, rhs2 = c*pc/dt+f[j]/z, 25e-6/mmhg*ven/dt-ret
        det = y1*y2-1/rd**2
        pc, ven = (y2*rhs1+rhs2/rd)/det, (rhs1/rd+y1*rhs2)/det
        check(s["pven_pa"],ven,1e-7)
        f.append(pao-b[j])
        b.append(pc/2)
    run("stride","--stride","7",error="stride")
    run("delay","--steps","100",error="substeps")
    for name, contents, error in [
        ("dup",example.read_text()+"period_s,0.7\n","duplicate"),
        ("unknown",example.read_text()+"ignored,1\n","unknown"),
        ("negative",example.read_text().replace("area_cm2,1.68","area_cm2,-1"),"invalid heart"),
        ("missing",example.read_text().replace("period_s,0.857\n",""),"missing")]:
        path = d/(name+".csv")
        path.write_text(contents)
        run(name,heart=path,error=error)

    # Uniform 10 mmHg and constant chamber stiffness is a steady solution.
    steady = d/"rest.csv"
    override = {"atrial_emax_mmhg_ml":.2,"ventricular_emin_mmhg_ml":.1,
                "ventricular_emax_mmhg_ml":.1,"initial_atrial_ml":55.5,
                "initial_ventricular_ml":110.5,"initial_venous_mmhg":10,
                "initial_arterial_mmhg":10}
    with example.open() as src, steady.open("w") as dest:
        for k,v in csv.reader(src):
            print(k,override.get(k,v),sep=",",file=dest)
    rest = run("rest", "--steps", "1000", heart=steady)
    for s in records(rest/"heart.csv"):
        for name in ("pa_pa","pv_pa","pven_pa","pao_pa"):
            check(s[name],10*mmhg,1.e-7)
        for name in ("qao_m3_s","qavv_m3_s","qreturn_m3_s"):
            check(s[name],0.,1.e-14)
