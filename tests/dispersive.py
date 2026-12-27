"""Causal wall propagation, outlet attribution, history and the elastic limit."""
import cmath
import csv
import math
from pathlib import Path
import subprocess
import sys
import tempfile

exe = Path(sys.argv[1]).resolve()
example = Path(__file__).resolve().parents[1]/"examples"/"alastruey2009"
header = (example/"arteries.csv").read_text().splitlines()[0]+"\n"
tube = "1,a,b,.4,.0001,5,test,0,0\n"
pure = "id,r_pa_s_m3\n1,100000000\n"
fork = ("1,a,j,.04,.0002,5,test,0,\n2,j,l,.135,.00012,5,test,,0\n"
        "3,j,r,.24,.00006,6,test,,0\n")
rcr = "id,rp_pa_s_m3,rd_pa_s_m3,c_m3_pa\n2,3e7,1e8,1e-10\n3,1e8,2e8,1e-10\n"


def rows(file):
    with file.open() as stream:
        return list(csv.DictReader(stream))


def values(table, key):
    return [float(row[key]) for row in table]


def norm(x):
    return math.sqrt(math.fsum(abs(a)**2 for a in x))


def err(a,b):
    assert len(a)==len(b)
    return norm([x-y for x,y in zip(a,b)])/norm(b)


def run(name, edges, params, data, *opts, mode="pure", probe="1", fraction=".5",
        dt=.0005, flow=False, horizon=10, error=None):
    dest = tmp/name
    graph, loads, drive = tmp/"graph.csv", tmp/"loads.csv", tmp/"drive.csv"
    graph.write_text(header+edges)
    loads.write_text(params)
    drive.write_text(("t,q_m3_s\n" if flow else "t,pf_pa\n")+
                     "".join(f"{i*dt},{x}\n" for i,x in enumerate(data)))
    p = subprocess.run([exe,graph,"1",probe,fraction,str(horizon),dest,"--loads",loads,
                        "--resistance",mode,"--inflow" if flow else "--drive",drive,"--rho","1000",
                        *opts],text=True,capture_output=True)
    if error:
        assert p.returncode and error in p.stderr and not dest.exists(),p
    else:
        assert p.returncode==0,p.stderr
    return dest


def harmonic(out, key, n):
    field = values(rows(out/"response.csv")[-n:],key)
    return 2j*sum(v*cmath.exp(-2j*math.pi*5*j/n) for j,v in enumerate(field))/n


with tempfile.TemporaryDirectory() as folder:
    tmp = Path(folder)
    # Passive single tube, known response to a sinusoidal forward wave.
    # A single return from a pure resistor. No reinjection at the inlet.
    tau, w, z = .003, 2*math.pi*20, 5e7
    root = cmath.sqrt(1+1j*w*tau)
    h = cmath.exp(-.2j*w/(5*root))
    gamma = (2-root)/(2+root)
    target = (h, gamma*h**3, (h-gamma*h**3)/(z*root))
    errors = []
    for n in (500,1000):
        x = [math.sin(2*math.pi*5*j/n) for j in range(n)]
        out = run("wall"+str(n),tube,pure,x,"--wall-time",str(tau),"--beats","4","--reflections",dt=.25/n)
        estimate = [harmonic(out,key,n) for key in ("pf_pa","pb_pa","q_m3_s")]
        errors.append(max(abs(a/b-1) for a,b in zip(estimate,target)))
        parts = rows(out/"peripheral.csv")
        assert max(map(abs,values(parts,"repeated_pb_pa")))<1e-9
        assert max(map(abs,values(parts,"conduit_pb_pa")))<1e-9
    assert errors[1]<.007 and errors[1]<.35*errors[0],errors

    # Integer flight times propagate even a one-sample spike without
    # dispersion, including the return and its absolute reflection gain.
    spike = [0.,1.,-.25]+[0.]*118
    exact = run("flight",tube,pure,spike,"--shifted-cq",dt=.002)
    rsp = rows(exact/"response.csv")
    assert "Shifted BDF2" in (exact/"report.md").read_text()
    for field,delay,gain in [("pf_pa",20,1),("pb_pa",60,1/3)]:
        target = [0.]*delay+[gain*y for y in spike[:-delay]]
        assert err(values(rsp,field),target)<1e-11
    # The full vessel exceeds the observation window. The probe is inside.
    early = run("early",tube,pure,spike[:30],"--shifted-cq",dt=.002)
    for field in ("pf_pa","pb_pa"):
        assert max(abs(x-y) for x,y in zip(values(rows(early/"response.csv"),field),
                                            values(rsp,field)[:30]))<1e-11
    # A Voigt wall has zero delay even for a long vessel.
    alternate = run("voigt",tube,pure,x,"--wall-time",str(tau),"--beats","4",
                    "--shifted-cq",dt=.25/n)
    assert (alternate/"response.csv").read_bytes()==(out/"response.csv").read_bytes()

    # Two different RCRs and three different wall constants. Verify the
    # backward transfer weights at a non-root probe in a side branch.
    walls = tmp/"wall.csv"
    walls.write_text("id,wall_time_s\n1,.003\n2,.0025\n")
    opts = ["--wall-time",".001","--walls",walls,"--mu",".0035","--substeps","2"]
    pulse = [1e-6*math.sin(math.pi*j/100)**2 if j<100 else 0 for j in range(400)]
    out = run("fork",fork,rcr,pulse,*opts,"--reflections","--beats","3",
              flow=True,mode="explicit",probe="2",fraction=".38")
    full = rows(out/"response.csv")
    parts = rows(out/"peripheral.csv")
    history = rows(out/"history.csv")
    assert len(full)==len(history)==len(parts)==1200
    assert values(rows(out/"materials.csv"),"wall_time_s")==[.003,.0025,.001]
    by_site = {"2":[],"3":[]}
    for r in rows(out/"components.csv"):
        by_site[r["id"]].append(r)
    # At probe 2 only outlet 2 can generate a backward wave without
    # another peripheral reflection. The sibling only transmits forward.
    assert norm(values(by_site["3"],"pb_pa"))<1e-9
    assert norm(values(by_site["3"],"pf_pa"))>.01
    # A second solve with only the last pulse removed gives the actual
    # surviving history in the third beat, including all wave interactions.
    stopped = run("stop",fork,rcr,pulse*2+[0.]*400,*opts,flow=True,mode="explicit",
                  probe="2",fraction=".38")
    stop = rows(stopped/"response.csv")
    for key in ("pf_pa","pb_pa","p_pa","q_m3_s"):
        def combine(seq):
            return [sum(v) for v in zip(*seq)]
        peripheral = values(parts,"peripheral_"+key)
        assert err(combine([values(v,key) for v in by_site.values()]),peripheral)<1e-9
        assert err(combine([values(parts,p+key) for p in ("conduit_","single_","repeated_")]),
                   values(full,key))<1e-9
        assert err(values(history[-400:],"past_"+key),values(stop[-400:],key))<1e-8
        assert err(values(stop[:800],key),values(full[:800],key))<1e-9
    # A late pulse must not wrap back to the start of the record.
    late = run("late",tube,pure,[0.]*600+pulse,"--wall-time",".002",flow=True)
    output = values(rows(late/"response.csv"),"p_pa")
    assert max(map(abs,output[:600])) < 1e-9*max(map(abs,output))

    # Port continuity and last-outlet accounting in a mixed wall tree.
    walls.write_text("id,wall_time_s\n3,.002\n")
    mixed = {}
    for branch,position in (("1","1"),("2","0"),("3","0")):
        site = run("mixed"+branch,fork,rcr,pulse,"--mu",".004","--profile","womersley",
                   "--walls",walls,"--shifted-cq","--reflections","--substeps","3",
                   dt=.00071,flow=True,mode="explicit",probe=branch,fraction=position)
        mixed[branch] = rows(site/"response.csv")
        last = rows(site/"components.csv")
        for field in ("pf_pa","pb_pa","q_m3_s"):
            pieces = [values([r for r in last if r["id"]==i],field) for i in ("2","3")]
            peripheral = values(rows(site/"peripheral.csv"),"peripheral_"+field)
            assert err([a+b for a,b in zip(*pieces)],peripheral)<1e-8
    for branch in ("2","3"):
        assert err(values(mixed[branch],"p_pa"),values(mixed["1"],"p_pa"))<1e-10
    parent,left,right = (values(mixed[i],"q_m3_s") for i in ("1","2","3"))
    assert err([a+b for a,b in zip(left,right)],parent)<1e-10

    # Independent elastic time-domain solver, including last-outlet replay.
    common = [exe,example/"arteries.csv","1","27",".5",".5"]
    settings = ["--rho","1050","--resistance","total","--inflow",example/"pulse40ms.csv",
                "--substeps","4","--reflections"]
    for name,flag in [("delay","--rcr"),("cq","--loads")]:
        subprocess.run([*common,tmp/name,flag,example/"loads.csv",*settings],check=True)
    for table,fields in [("response",["pf_pa","pb_pa","q_m3_s"]),
                         ("peripheral",["conduit_p_pa","single_p_pa","repeated_p_pa"]),
                         ("components",["pf_pa","pb_pa","q_m3_s"])]:
        a,b = (rows(tmp/name/(table+".csv")) for name in ("cq","delay"))
        if table=="components":
            for group in (a,b):
                group.sort(key=lambda r:(r["id"],float(r["t"])))
        for key in fields:
            score = err(values(a,key),values(b,key))
            assert score<.005,(table,key,score)

    run("negative",tube,pure,pulse,"--wall-time","-.1",error="nonnegative")
    run("mu",tube,pure,pulse,"--mu","-.1",error="nonnegative")
    run("duration",tube,pure,pulse,"--beats","2",horizon=.2,error="short horizon")
    run("fraction",tube,pure,pulse,fraction="1.1",error="invalid probe")
    run("missing",tube,pure,pulse,"--walls",walls,error="wall segment")
    run("flags",tube,pure,pulse,"--paths",error="without path")
    run("ring",fork+"4,l,r,.12,.0001,5,test,,\n",pure,pulse,error="parent-first")
