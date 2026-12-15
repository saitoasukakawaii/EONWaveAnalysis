"""Independent two-port, flux, timing and explicit Windkessel tests."""
import cmath
import csv
import math
from pathlib import Path
import subprocess
import sys
import tempfile

lesion, solver = map(Path,sys.argv[1:3])
rho, area, c = 1000., .0002, 5.
z = rho*c/area
n = 100


def rows(path):
    with path.open() as f:
        return list(csv.DictReader(f))


def value(row, name):
    return complex(float(row[name+"_re"]),float(row[name+"_im"]))


def close(x,y):
    assert abs(x-y)<1e-10*max(1.,abs(y)),(x,y)


def run(name, path, *opts, fail=False):
    out = d/name
    proc = subprocess.run([lesion,path,out,*opts],capture_output=True,text=True)
    if fail:
        assert proc.returncode and not out.exists(),proc
    else:
        assert not proc.returncode,proc.stderr
    return out


with tempfile.TemporaryDirectory() as tmp:
    d = Path(tmp)
    args = ["--rho","1000","--area",str(area),"--speed",str(c),"--source","test",
            "--symmetric","--timing-bound",".002"]
    path = d/"waves.csv"
    r,t = .2+.05j,.6-.15j
    for mode,back in [("loaded",.3j),("singular",1),("matched",0)]:
        with path.open("w") as f:
            print("t,prox_p,mid_p,dist_p,prox_q,mid_q,dist_q",file=f)
            for j in range(n):
                w = cmath.exp(2j*math.pi*j/n)*400
                fp,bp,fd,bd = [v.real for v in (w,w*(r+t*back),w*(t+r*back),w*back)]
                print(j/n,12000+fp+bp,11000,10000+fd+bd,
                      5e-5+(fp-bp)/z,5e-5,5e-5+(fd-bd)/z,sep=",",file=f)
        out = run(mode,path,*args,"--reference",path)
        bins = rows(out/"scattering.csv")
        close(value(bins[0],"loaded_r"),r+t*back)
        close(value(bins[0],"loaded_t"),t+r*back)
        close(float(bins[0]["channel_phase_bound_rad"]),.004*math.pi)
        if back==1:
            assert bins[0]["symmetric_r_re"]==bins[0]["condition"]==""
        else:
            close(value(bins[0],"symmetric_r"),r)
            close(value(bins[0],"symmetric_t"),t)
            close(float(bins[0]["passivity_gain"]),max(abs(r+t),abs(r-t)))
        assert not bins[1]["loaded_t_re"]
        result = rows(out/"summary.csv")[0]
        close(float(result["drop_pa"]),2000)
        close(float(result["loss_error"]),0)
        def flux(s,prefix):
            q = float(s[prefix+"_q"])
            return float(s[prefix+"_p"])*q+.5*rho*q**3/area**2
        close(float(result["loss_w"]),math.fsum(flux(s,"prox")-flux(s,"dist") for s in rows(path))/n)
    run("missing",path,"--symmetric",fail=True)
    run("bad",path,"--area","-1",fail=True)
    ref = d/"ref"
    ref.write_text(path.read_text().replace("0.01,","0.0101,",1))
    run("grid",path,"--reference",ref,fail=True)
    for p,scale in [(ref,1),(path,.9)]:
        p.write_text("t,prox_p,mid_p,dist_p\n"+"".join(f"{i},{scale*(100+i)},90,70\n" for i in range(3)))
    err = rows(run("rig",path,"--reference",ref)/"errors.csv")[0]
    for k in ["rms","max_abs","systolic","diastolic"]:
        close(float(err[k]),.1 if k in ("rms","max_abs") else -.1)
    # A uniform tube with a deliberately unmatched RCR. Compare input
    # impedance to the exact frequency-dependent transmission-line solution.
    g,loads,qfile = d/"g",d/"r",d/"q"
    g.write_text("id,from,to,length_m,area_m2,c_m_s,c_source,r_from,r_to\na,0,1,.25,.0002,5,test,,\n")
    loads.write_text("id,rp_pa_s_m3,rd_pa_s_m3,c_m3_pa\na,13000000,160000000,1e-9\n")
    qfile.write_text("t,q_m3_s\n"+"".join(f"{j/n},{1e-5*math.sin(2*math.pi*j/n)}\n" for j in range(n)))
    subprocess.run([solver,g,loads,qfile,d/"line","--rho","1000","--resistance","explicit","--bins","1"],check=True)
    harmonic = rows(d/"line"/"harmonics.csv")[2]
    load = 13.e6+160.e6/(1+2j*math.pi*.16)
    h = 1j*math.tan(2*math.pi*.25/c)
    close(value(harmonic,"zin"),z*(load+z*h)/(z+load*h))
