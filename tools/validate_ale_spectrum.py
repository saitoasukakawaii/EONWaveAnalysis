"""Compare the moving-cut co-spectrum with direct physical-time sums at every harmonic."""
import argparse
import cmath
import math
from pathlib import Path
import subprocess
from tempfile import TemporaryDirectory

from ale_ledger import groups, prefixes, read, write
from audit_ale_power import audit

source = Path(__file__).resolve().parents[1]/"examples"/"ale"


def projection(series,phase,h):
    terms = [v*cmath.exp(-2j*math.pi*h*t/.8) for v,t in zip(series,phase)]
    return complex(math.fsum(x.real for x in terms),math.fsum(x.imag for x in terms))/len(terms)


def run(exe,prefix):
    records,faces,pressure = (source/(prefix+table+".csv") for table in ("steps","cuts","pressure"))
    with TemporaryDirectory() as temp:
        path = Path(temp)/"audit"
        subprocess.run([exe,"--opening-ledger",records,path,"--period",".8","--cuts",faces],check=True)
        power,bins = (groups(read(path/("opening_"+k+".csv"))) for k in ("power","spectrum"))
    steps,cuts = read(records),read(faces)
    reference = groups(audit(steps,cuts,read(pressure)))
    a,b = groups(steps),groups(cuts)
    if reference.keys()!=bins.keys() or reference.keys()!=power.keys():
        raise ValueError("incomplete spectrum")
    for key,rows in reference.items():
        ref, = rows
        work, = power[key]
        n = len(a[key])
        phase = [float(r["phase_s"]) for r in a[key]]
        p = [float(r["entry_pa"])-float(r["exit_pa"]) for r in b[key]]
        q = [.5*(float(r["entry_m3"])+float(r["exit_m3"]))/float(r["dt_s"]) for r in a[key]]
        if len(bins[key])!=n//2+1 or len(bins[key])!=int(work["bins"]):
            raise ValueError("missing harmonic")
        errors = []
        for h,row in enumerate(bins[key]):
            dp,flow = projection(p,phase,h),projection(q,phase,h)
            cross = (1 if h==0 or h*2==n else 2)*dp*flow.conjugate()
            def coefficient(name,unit):
                return complex(*(float(row[name+"_"+part+"_"+unit]) for part in ("re","im")))
            err = abs(complex(float(row["in_phase_w"]),float(row["quadrature_w"]))-cross)
            if not (int(row["harmonic"])==h and abs(float(row["hz"])-h/.8)<1.e-11 and
                    abs(coefficient("dp","pa")-dp)<1.e-11 and abs(coefficient("q","m3_s")-flow)<1.e-19 and
                    err<1.e-19):
                raise ValueError("coefficient or cross term mismatch")
            errors.append(err)
        def nw(col):
            return 1.e9*float(work[col+"_w"])
        ac = [1.e9*float(r["in_phase_w"]) for r in bins[key][1:]]
        if not (abs(nw("ac")-math.fsum(ac))<1.e-10 and abs(nw("spectral_error"))<1.e-10 and
                all(abs(nw(k)-ref[k+"_nw"])<1.e-10 for k in ("dc","ac","total","uniform","nonuniform"))):
            raise ValueError("discrete Parseval or cut-work mismatch")
        yield dict(family=key[0],case=key[1],opening=key[2],steps=n,direction=ref["direction"],
                   dc_nw=nw("dc"),h1_nw=ac[0],h2_nw=ac[1],higher_nw=math.fsum(ac[2:]),ac_nw=nw("ac"),
                   uniform_nw=nw("uniform"),nonuniform_nw=nw("nonuniform"),total_nw=nw("total"),
                   peak_cross_error_w=max(errors),parseval_error_w=float(work["spectral_error_w"]))


if __name__=="__main__":
    cli = argparse.ArgumentParser(description=__doc__)
    cli.add_argument("wave",type=Path)
    cli.add_argument("output",type=Path,nargs="?")
    cli.add_argument("--prefix", nargs="+", choices=prefixes, default=prefixes)
    args = cli.parse_args()
    table = [row for prefix in args.prefix for row in run(args.wave,prefix)]
    print(len(table),"cycles, peak error",max(r["peak_cross_error_w"] for r in table),"W")
    if args.output:
        write(args.output,table)
