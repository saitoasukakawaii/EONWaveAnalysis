"""Nonlinear storage, signed pulse/work sums and pressure datum invariance."""
import csv
import math
from pathlib import Path
import subprocess
import sys
import tempfile

wave = Path(sys.argv[1]).resolve()
tree = Path(__file__).resolve().parents[1]/"examples"/"tree.csv"
rho = 1060.
z = rho*5/.0004


def read(path):
    with path.open() as f:
        return list(csv.DictReader(f))


def write(path,header,rows):
    with path.open("w",newline="") as f:
        writer = csv.writer(f)
        writer.writerow(header.split())
        writer.writerows(rows)


def run(name,n=128,offset=0.,pd=10000.,error=None,*options):
    # Constant terminal flows remove the peripheral derivative source.
    t = [i/n for i in range(n)]
    drive = [6e-5*(1-math.cos(2*math.pi*u)) for u in t]
    base = 2000.+offset
    pref = pd+offset
    signals = [[u,10000.+offset+z*q,q,10000.+offset+.85*z*q,.45*q]
               for u,q in zip(t,drive)]
    matched = [[u,pref+z*q,q,pref+.8*z*q,.5*q] for u,q in zip(t,drive)]
    header = "t root_mid_p root_mid_q left_mid_p left_mid_q"
    write(d/"full",header,signals)
    write(d/"matched",header,matched)
    write(d/"term","t id rp rd c q zero_q zero_next_q",
          [[u,site,1e8,1.5e8,1e-9,0,0,0] for site in ("left","right") for u in t])
    proc = subprocess.run([wave,tree,d/"full",d/name,"--rho",str(rho),
                           "--elastic-reservoir",d/"term",str(pref),str(base),
                           "--matched",d/"matched",str(pref),*options],capture_output=True,text=True)
    if error:
        assert proc.returncode and error in proc.stderr and not (d/name).exists(),proc
        return
    assert not proc.returncode,proc
    storage = read(d/name/"storage.csv")
    assert len(storage)==2*n and not storage[-1]["reservoir_pa"] and not storage[0]["arrest_pa"]
    # Independent implicit solution for unforced decay:
    # C(Pout) log(p/p0) + slope*(p-p0) = -t/R, p=P-Pout.
    conduit = (.0004*.25+.0002*(.25+.375))/(rho*25)
    c = conduit+1.2e-9
    slope = conduit/(2*rho*25)
    rt = sum(r[1]-base for r in signals)/sum(drive)
    err = 0
    for i,r in enumerate(storage):
        v = float(r["history_pa"])-base
        h = float(r["history_compliance_m3_pa"])
        assert abs(h-(c+slope*(v+base-pref)))<1e-21
        assert abs(float(r["fixed_history_pa"])-base-8000.*math.exp(-i/n/(rt*c)))<1e-8
        err = max(err,abs((c+slope*(base-pref))*math.log(v/8000)+slope*(v-8000)+i/n/rt)/c)
    sources = ("outflow","older","previous","peripheral","cardiac","vascular")
    data = read(d/name/"source_waves.csv")
    summary = read(d/name/"source_summary.csv")
    assert len(data)==2*n and len(summary)==12
    for site in ("root","left"):
        rows = [r for r in data if r["id"]==site]
        totals = [r for r in summary if r["id"]==site]
        p = [float(r["p_pa"]) for r in rows]
        q = [float(r["q_m3_s"]) for r in rows]
        for r in rows:
            assert abs(float(r["outflow_pa"])-base)<1e-9
            assert abs(sum(float(r[k+"_pa"]) for k in sources)-float(r["p_pa"]))<1e-8
            assert abs(sum(float(r[k+"_q_m3_s"]) for k in sources)-float(r["q_m3_s"]))<1e-16
        assert abs(sum(float(r["pulse_pa"]) for r in totals)-(max(p)-min(p)))<1e-8
        assert abs(sum(float(r["work_j"]) for r in totals)-sum(x*y for x,y in zip(p,q))/n)<1e-12
        hi,lo = p.index(max(p)),p.index(min(p))
        for r in totals:
            field = r["source"]+"_pa"
            assert abs(float(r["pulse_pa"])-(float(rows[hi][field])-float(rows[lo][field])))<1e-8
            assert abs(float(r["work_j"])-sum(float(x[field])*y for x,y in zip(rows,q))/n)<1e-12
    return err,data


with tempfile.TemporaryDirectory() as tmp:
    d = Path(tmp)
    coarse,first = run("coarse")
    fine,_ = run("fine",256)
    assert 3.9<coarse/fine<4.1,(coarse,fine)
    _,shifted = run("shift",offset=3000.)
    for a,b in zip(first,shifted):
        for k in ("older_pa","previous_pa","peripheral_pa","cardiac_pa","vascular_pa"):
            assert abs(float(a[k])-float(b[k]))<1e-8
    run("collapse",pd=70000.,error="wall domain")
    run("conflict",128,0.,10000.,"choose one","--distributed",d/"term","1e-8","0")
    run("smooth",128,0.,10000.,"excludes","--smooth")
    run("history",128,0.,10000.,"excludes","--history","1","0")
