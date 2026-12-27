"""B1 transient propagation, comparing the two CQ rules to an independent time-domain solution."""
import argparse
from math import fsum, sqrt
from pathlib import Path
import subprocess
import tempfile

from single_pulse import area, inflow, length, profile, rho, simple_wave, solution, speed, z0
from validate_boileau37 import read, write


def peak(t, x):
    i = max(range(len(x)),key=x.__getitem__)
    if i == 0 or i == len(x)-1:
        raise ValueError("missing pulse")
    offset = .5*(x[i-1]-x[i+1])/(x[i-1]-2*x[i]+x[i+1])
    return t[i]+offset*(t[i+1]-t[i]), x[i]+.25*offset*(x[i+1]-x[i-1])


def score(t, x, ref):
    t1,p1 = peak(t,x)
    t0,p0 = peak(t,ref)
    diff = fsum((v-w)**2 for v,w in zip(x,ref))
    return dict(rel_l2_pct=100*sqrt(diff/fsum(v*v for v in ref)),
                peak_error_pct=100*(p1/p0-1),peak_dt_ms=1000*(t1-t0),
                peak_ref=p0,peak_time_ref_s=t0)


def compare(exe, temp, dest=None):
    tube, outlet, drive = (temp/name for name in ("tube.csv","outlet.csv","inlet.csv"))
    tube.write_text("id,from,to,length_m,area_m2,c_m_s,c_source,r_from,r_to\n"
                    f"tube,in,out,{length},{area},{speed},B1,0,0\n")
    outlet.write_text(f"id,r_pa_s_m3\ntube,{z0}\n")
    scores, waveforms = [], []
    for hz in ((500,1000,2000,4000) if dest else (500,1000)):
        t = [k/hz for k in range(17*hz//10+1)]
        write(drive,[dict(t=s,q_m3_s=inflow(s)) for s in t])
        for x in ((1.,5.,9.) if dest else (9.,)):
            for mu in (0.,.004):
                ref = list(zip(*(solution(s,x,mu) for s in t)))
                channels = []
                for method in ("bdf2","shifted"):
                    out = temp/f"{method}-{hz}-{x}-{mu}"
                    subprocess.run([exe,tube,"tube","tube",str(x/length),"1.7",out,
                                    "--loads",outlet,"--inflow",drive,"--resistance","pure",
                                    "--rho",str(rho),"--mu",str(mu),"--profile",str(profile),
                                    *(["--shifted-cq"] if method == "shifted" else [])],
                                   check=True,stdout=subprocess.DEVNULL)
                    data = read(out/"peripheral.csv")
                    if len(data) != len(t) or any(abs(float(r["t"])-s)>1.e-11 for r,s in zip(data,t)):
                        raise ValueError("B1 time grid changed")
                    for k,field in enumerate(("p_pa","q_m3_s")):
                        series = [float(r["conduit_"+field]) for r in data]
                        channels.append(series)
                        scores.append(dict(hz=hz,x_m=x,mu_pa_s=mu,method=method,field=field,
                                           **score(t,series,ref[k])))
                if dest and x == 9. and hz == 1000:
                    for i,s in enumerate(t):
                        if abs(s-x/speed-.05) <= .09:
                            waveforms.append(dict(mu_pa_s=mu,t=s,p_ref_pa=ref[0][i],p_bdf2_pa=channels[0][i],
                                                  p_shifted_pa=channels[2][i],q_ref_m3_s=ref[1][i],
                                                  q_bdf2_m3_s=channels[1][i],q_shifted_m3_s=channels[3][i]))
    if dest:
        write(dest/"scores.csv",scores)
        write(dest/"waveforms.csv",waveforms)
    return scores


def check(scores):
    for row in scores:
        error = row["rel_l2_pct"]
        if not 0 <= error < 120:
            raise AssertionError(row)
        if row["x_m"] == 9 and row["method"] == "shifted":
            if error > .09*(500/row["hz"])**2 or abs(row["peak_dt_ms"]) > .014*(500/row["hz"])**2:
                raise AssertionError(row)
    p,q = simple_wave(.05,0.)
    if abs(q-1e-6) > 1e-19 or not 20.61 < p < 20.63:
        raise AssertionError((p,q))
    # Independent high-order quadrature anchors for the viscous tail.
    for t,x,p,q in anchors:
        y,z = solution(t,x,.004)
        if abs(p-y)>2e-12 or abs(q-z)>1e-19:
            raise AssertionError((t,x,y,z))


# Direct integration of I0 and I1 using scipy.special and scipy.integrate.quad.
anchors = [(.05,0.,20.70535752935322,1.e-6),(.3,1.543,18.649675352505966,9.00715574966294e-7),
           (.857,5.,13.393075500378007,6.474911259570702e-7),
           (1.505,9.,10.164180368166548,4.913986957479216e-7),
           (1.512,9.,9.743446550149256,4.694765524140416e-7),
           (1.7,9.,.10564273866542366,1.151512358949816e-9),
           (1.7,1.,.11422945464447687,1.3390867275622448e-10)]


if __name__ == "__main__":
    cli = argparse.ArgumentParser(description=__doc__)
    cli.add_argument("tracker",type=Path)
    mode = cli.add_mutually_exclusive_group(required=True)
    mode.add_argument("--out",type=Path)
    mode.add_argument("--check",action="store_true")
    args = cli.parse_args()
    if args.out:
        args.out.mkdir(parents=True)
    with tempfile.TemporaryDirectory() as folder:
        rows = compare(args.tracker.resolve(),Path(folder),args.out)
        check(rows)
    print(f"B1 verified {len(rows)} pressure/flow metrics")
