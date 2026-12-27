"""Check Womersley wave separation against an independent characteristic outlet."""
import argparse
import cmath
import csv
import hashlib
import math
from pathlib import Path
import subprocess
import tempfile

from validate_shear import count, fixture, period, project, read, simulate

rho, mu, length = 1060., .004, .16
loads = (0., .35)
gains = (1., .25, .0625, .015625)
cells = (21, 41, 81, 161, 321)
archive = project/"validation"


def cases():
    for rt in loads:
        for m in cells:
            for a in gains:
                for sign in (1,-1):
                    yield rt, m, sign*a


def write(path, data):
    with path.open("w",newline="") as stream:
        w = csv.DictWriter(stream, fieldnames=data[0], lineterminator="\n")
        w.writeheader()
        w.writerows(data)


def modes(rows):
    if len(rows)!=count or any(abs(float(r["t"])-j*period/count)>1.e-12 for j,r in enumerate(rows)):
        raise ValueError("unexpected native time grid")
    for h in (1,2):
        w = [cmath.rect(1/count, -2*math.pi*h*j/count) for j in range(count)]
        p,q = (sum(float(r[k])*v for r,v in zip(rows,w)) for k in ("tube_mid_p","tube_mid_q"))
        yield dict(h=h,p_re=p.real,p_im=p.imag,q_re=q.real,q_im=q.imag)


def regenerate(solver, inputs, dest):
    import yaml
    base = yaml.safe_load((inputs/"tube.yaml").read_text())
    segment, = base["network"]
    if (segment["L"]!=length or segment["outletType"]!="reflection" or segment["RT"]!=0 or
            segment["E"]!=600000 or segment["h0"]!=.0004 or segment["Pd"]!=0 or
            segment["inlet"]!="u" or base["solver"]["momentum_profile"]!="womersley"):
        raise ValueError("unexpected tube parameters")
    data = [tuple(map(float,r.split())) for r in (inputs/"velocity.txt").read_text().splitlines() if r.strip()]
    if len(data)!=65 or any(abs(t-period*j/64)>1.e-12 or abs(
            u-.26*math.sin(2*math.pi*j/64)-.09*math.sin(4*math.pi*j/64))>1.e-12 for j,(t,u) in enumerate(data)):
        raise ValueError("unexpected inlet")
    with (dest/"ac-boundary.sha256").open("w") as f:
        for p in (solver,inputs/"tube.yaml",inputs/"velocity.txt"):
            print(hashlib.sha256(p.read_bytes()).hexdigest(),p.name,file=f)
    result = []
    for index, (rt,m,amp) in enumerate(cases()):
        d = dest/f"native-{index:02}"
        config = d/"input"
        config.mkdir(parents=True)
        segment["RT"] = rt
        (config/"tube.yaml").write_text(yaml.safe_dump(base,sort_keys=False))
        (config/"velocity.txt").write_text("".join(f"{t:.3f} {amp*u:.17g}\n" for t,u in data))
        path = simulate(solver,config,d,m)
        for mode in modes(read(path)):
            result.append(dict(rt=rt,cells=m,scale=amp,**mode))
        print(index+1,"RT",rt,"cells",m,"scale",amp,flush=True)
    write(dest/"ac-boundary-input.csv",result)
    return result

def bessel(order,z):
    term = total = (z/2)**order
    for k in range(1,65):
        term *= -z*z/(4*k*(k+order))
        total += term
    return total


def reference(rt,h):
    # Direct ordinary Bessel functions, valid here at moderate arguments.
    # Neither the pressure/flow data nor their ratio enter this calculation.
    area = math.pi*.004**2
    c = math.sqrt(2*600000*.0004/(3*rho*.004))
    s = 2j*math.pi*h/period
    x = 1j*.004*cmath.sqrt(s*rho/mu)
    u = cmath.sqrt(1-2*bessel(1,x)/(x*bessel(0,x)))
    z0 = rho*c/area
    gamma, zc = s/(u*c), z0/u
    load = z0*(1+rt)/(1-rt)
    mid = (load-zc)/(load+zc)*cmath.exp(-gamma*length)
    return mid, zc, gamma, z0


def value(r,k):
    return complex(float(r[k+"_re"]),float(r[k+"_im"]))


def replay(wave, folder, p, q):
    # Two phasors suffice. Reconstruct a half-open beat in SI, then run
    # the public measurement CLI with no information about the load.
    folder.mkdir()
    data = []
    for j in range(16):
        w = cmath.rect(1.,2*math.pi*j/16)
        data.append(dict(t=period*j/16,tube_mid_p=2*(p[0]*w+p[1]*w*w).real,
                         tube_mid_q=2*(q[0]*w+q[1]*w*w).real))
    write(folder/"points.csv",data)
    out = folder/"ac"
    subprocess.run([wave,fixture/"tree.csv",folder/"points.csv",out,"--rho",str(rho),
                    "--profile","womersley","--separate-ac",str(mu),"--bins","2",
                    "--ac-load","tube",str(length/2)],
                   check=True,stdout=subprocess.DEVNULL)
    return read(out/"ac_modes.csv"),read(out/"ac_loads.csv")


def validate(wave, dest, solver=None, inputs=None, check=False):
    dest.mkdir(parents=True)
    raw = regenerate(solver.resolve(),inputs,dest) if solver else read(archive/"ac-boundary-input.csv")
    expected = [(rt,m,a,h) for rt,m,a in cases() for h in (1,2)]
    if [(float(r["rt"]),int(r["cells"]),float(r["scale"]),int(r["h"])) for r in raw]!=expected:
        raise ValueError("unexpected native cases")
    fields = {(rt,m,a,h): (value(row,"p"),value(row,"q")) for (rt,m,a,h),row in zip(expected,raw)}
    # The 41-cell base case must agree with the archived raw beat.
    for row in modes(read(fixture/"tube41.csv")):
        for k,x in zip(("p","q"),fields[0.,41,1.,row["h"]]):
            if abs(value(row,k)-x)>1.e-7*abs(x):
                raise ValueError("base case differs from the archived shear example")
    rows = []
    for rt,m,amp in cases():
        if amp<0:
            continue
        for kind in ("positive","odd"):
            signal = []
            for h in (1,2):
                pos, neg = fields[rt,m,amp,h], fields[rt,m,-amp,h]
                signal.append(pos if kind=="positive" else tuple(.5*(x-y) for x,y in zip(pos,neg)))
            p,q = zip(*signal)
            result,estimates = replay(wave,dest/("replay-"+str(len(rows))),p,q)
            if len(result)!=2 or len(estimates)!=2:
                raise ValueError("missing observation modes")
            for j,r in enumerate(result):
                h = j+1
                target,zc,gamma,z0 = reference(rt,h)
                observed = value(r,"reflection")
                if (int(r["h"])!=h or abs(value(r,"zc")/zc-1)>1.e-11 or
                        abs(observed-(p[j]-zc*q[j])/(p[j]+zc*q[j]))>1.e-11):
                    raise ValueError("wrong local characteristic impedance")
                end = observed*cmath.exp(gamma*length)
                load = zc*(1+end)/(1-end)
                estimate = estimates[j]
                inferred = value(estimate,"reference_reflection")
                if (int(estimate["h"])!=h or abs(value(estimate,"reflection")-end)>1.e-11 or
                        abs(value(estimate,"impedance")/load-1)>1.e-11 or
                        abs(inferred-(load-z0)/(load+z0))>1.e-11):
                    raise ValueError("load propagation is inconsistent with the local waves")
                rows.append(dict(rt=rt,cells=m,scale=amp,kind=kind,h=h,
                                 target_re=target.real,target_im=target.imag,target_abs=abs(target),
                                 measured_re=observed.real,measured_im=observed.imag,measured_abs=abs(observed),
                                 complex_error=abs(target-observed),inferred_rt_re=inferred.real,
                                 inferred_rt_im=inferred.imag,rt_error=abs(inferred-rt)))
    write(dest/"ac-boundary.csv",rows)
    for rt in loads:
        previous = [1.,1.]
        for m in cells:
            group = [r for r in rows if r["rt"]==rt and r["cells"]==m and r["kind"]=="odd" and r["scale"]==min(gains)]
            print("RT",rt,"cells",m,"complex errors",*(f'{r["complex_error"]:.6g}' for r in group))
            if not all(r["complex_error"] < p for r,p in zip(group,previous)):
                raise ValueError("small-amplitude grid refinement failed")
            previous = [r["complex_error"] for r in group]
        if max(r["rt_error"] for r in group) > 3.e-6:
            raise ValueError("small-signal load differs from prescribed value")
    if check:
        expected = read(archive/"ac-boundary.csv")
        if len(expected)!=len(rows):
            raise ValueError("missing reflection results")
        for record,ref in zip(rows,expected):
            for k,v in record.items():
                if (v!=ref[k] if isinstance(v,str) else not math.isclose(v,float(ref[k]),rel_tol=1.e-8,abs_tol=1.e-10)):
                    raise ValueError(f"inconsistent boundary field {k} for {record}")


if __name__=="__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("wave",type=Path)
    parser.add_argument("dest",type=Path,nargs="?")
    parser.add_argument("--solver",type=Path,help="regenerate the full tube simulations using HREATS-TFBLAB")
    parser.add_argument("--inputs",type=Path,default=project.parent/"EONCardio1D"/"input"/"womersley")
    parser.add_argument("--check",action="store_true")
    args = parser.parse_args()
    if args.dest:
        validate(args.wave.resolve(),args.dest,args.solver,args.inputs,args.check)
    else:
        with tempfile.TemporaryDirectory() as folder:
            validate(args.wave.resolve(),Path(folder)/"study",args.solver,args.inputs,args.check)
