"""Exact two-moment test for all constant blends of the side_true distal flows.

The calculation treats the archived decimals as rational observations.
It bounds only a periodic R, L, K closure of the uniform pressure work.
"""
import argparse
from fractions import Fraction as Q
from pathlib import Path

from ale_ledger import groups,read,write

source = Path(__file__).resolve().parents[1]/"examples"/"ale"


def test(steps,ports):
    if len(steps)!=len(ports) or any(r["step"]!=p["step"] or r["phase_s"]!=p["phase_s"]
                                    for r,p in zip(steps,ports)):
        raise ValueError("different step records")
    dt = [Q(r["dt_s"]) for r in steps]
    period = sum(dt)
    if abs(period-Q(".8"))>Q("1e-12") or min(dt)<=0:
        raise ValueError("expected one cycle")
    weights = [h/period for h in dt]
    p = [Q(r["entry_pa"])-Q(r["exit_pa"]) for r in ports]
    entry,exit_flow = ([10**6*Q(r[k+"_m3"])/Q(r["dt_s"]) for r in steps] for k in ("entry","exit"))
    delta = [a-b for a,b in zip(entry,exit_flow)]

    def mean(values):
        return sum(v*w for v,w in zip(values,weights))

    d = mean(p)
    work = mean(v*f for v,f in zip(p,exit_flow))
    slope = mean(v*f for v,f in zip(p,delta))
    if not (d<0 and min(mean(entry),mean(exit_flow),work,work+slope)>0):
        raise ValueError("this diagnostic assumes negative mean pressure and positive mean flow and work")
    # A common positive and negative sample rule out constant q for any blend.
    if not (any(min(a,b)>0 for a,b in zip(entry,exit_flow)) and
            any(max(a,b)<0 for a,b in zip(entry,exit_flow))):
        raise ValueError("expected bidirectional through-flow over all constant blends")

    def terms(t):
        q = [v+t*u for v,u in zip(exit_flow,delta)]
        second = mean(v*abs(v) for v in q)
        third = mean(abs(v)**3 for v in q)
        d2 = 2*mean(abs(v)*u for v,u in zip(q,delta))
        d3 = 3*mean(v*abs(v)*u for v,u in zip(q,delta))
        return mean(q),second,third,d2,d3

    def moment(t,offset=Q(0)):
        flow,second,third,d2,d3 = terms(t)
        power = work+t*slope+offset*flow
        f = power*second-(d+offset)*third
        fp = (slope+offset*mean(delta))*second+power*d2-(d+offset)*d3
        return f,fp

    def needed(t):
        # The added constant changes the observed work as well as the
        # mean. The denominator is cov(q, q*abs(q)), strictly positive.
        flow,second,third,_,_ = terms(t)
        cov = third-flow*second
        if cov<=0:
            raise ValueError("expected a varying flow")
        shift = max(Q(0),min(-d,moment(t)[0]/cov))
        if not (0<=shift<=-d and (d+shift==0 or moment(t,shift)[0]<=0)):
            raise ValueError("infeasible pressure offset")
        return shift

    # Piecewise cubic. On [a,b] the quadratic Bernstein coefficients
    # of F' are F'(a), 3(F(b)-F(a))/(b-a)-F'(a)-F'(b), F'(b).
    knots = sorted({Q(0),Q(1),*(-v/u for v,u in zip(exit_flow,delta) if u and 0 < -v/u < 1)})
    def bound(offset):
        values = [moment(t,offset) for t in knots]
        bounds = []
        for i,(a,b) in enumerate(zip(knots,knots[1:])):
            f,s = values[i]
            g,t = values[i+1]
            bounds.extend([s,3*(g-f)/(b-a)-s-t,t])
        if min(bounds)<=0:
            raise ValueError("the strict monotonicity certificate does not apply")
        return values,min(bounds)

    values,derivative = bound(Q(0))
    best = needed(Q(0))
    shifted,shift_derivative = bound(best)
    # For a smaller offset the shifted polynomial increases at every
    # blend. Since it is increasing in t at best and nonnegative at
    # the exit, no smaller offset can work if the original test failed.
    if best and shifted[0][0]<0:
        raise ValueError("no certificate of a minimal offset")
    lo,hi = "",""
    if values[0][0]>0:
        state="none"
    elif values[-1][0]<=0:
        state="all"
    else:
        state="partial"
        # Decimal-grid bracketing with exact endpoint signs.
        scale = 10**10
        first,last = 0,scale
        while last-first>1:
            j = (first+last)//2
            if moment(Q(j,scale))[0]<=0:
                first=j
            else:
                last=j
        lo,hi = first/scale,last/scale
    return dict(steps=len(steps),mean_drop_pa=float(d),pieces=len(knots)-1,
                derivative_min_bound=float(derivative),f_exit=float(values[0][0]),
                f_midpoint=float(moment(Q(1,2))[0]),f_entry=float(values[-1][0]),
                feasible=state,entry_weight_low=lo,entry_weight_high=hi,
                min_offset_pa=float(best),midpoint_offset_pa=float(needed(Q(1,2))),
                entry_offset_pa=float(needed(Q(1))),offset_derivative_min_bound=float(shift_derivative))


def run():
    samples = []
    for prefix in ("extra-","time-","local-"):
        histories,faces = (groups(read(source/(prefix+name+".csv"))) for name in ("steps","cuts"))
        for key,records in histories.items():
            if key[1:]==("side_true","distal"):
                samples.append(dict(family=key[0],case=key[1],opening=key[2],**test(records,faces[key])))
    families = {f"tbad-{axis}-{step}" for axis in ("yz","xyz") for step in ("check","time","80")}
    families.update(("tbad-local1","tbad-local2"))
    if (len(samples)!=len(families) or {r["family"] for r in samples}!=families or
            any(r["feasible"]!=("partial" if r["family"].startswith("tbad-xyz-") else "none")
                for r in samples)):
        raise ValueError("unexpected two-moment compatibility pattern")
    return samples


if __name__=="__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("output",type=Path,nargs="?")
    args = parser.parse_args()
    records = run()
    for row in records:
        print(row["family"],row["feasible"],row["entry_weight_low"],row["entry_weight_high"])
    if args.output:
        write(args.output,records)
