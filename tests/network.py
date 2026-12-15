"""Independent harmonic reference using pressure/flow chain matrices."""
import cmath
import csv
import math
from pathlib import Path
import subprocess
import sys
import tempfile

exe = Path(sys.argv[1]).resolve()
examples = Path(__file__).resolve().parents[1]/"examples"
z = 13_250_000.
leaf_z = 2*z


def check(x, ref, tol=1e-10):
    if not abs(x-ref) <= tol * max(1, abs(ref)):
        raise AssertionError((x, ref))


def line(hz, delay, zc, load):
    # [P,Q]_prox = M [P,Q]_dist
    angle = math.tau*hz*delay
    a, b = math.cos(angle), 1j*math.sin(angle)
    return (a*load+b*zc)/(b*load/zc+a)


def reference(hz, delta=0):
    load = 1e7+8e7/(1+1j*math.tau*hz*.8)
    local = (load-leaf_z)/(load+leaf_z)+delta
    load = leaf_z*(1+local)/(1-local)
    left = line(hz, .05, leaf_z, load)
    fork = 1/(1/left+1/leaf_z)
    root = line(hz, .05, z, fork)
    return root, (root-z)/(root+z), local


def read(path):
    with path.open() as f:
        return list(csv.DictReader(f))


def c(row, name):
    return complex(float(row[name+"_re"]),float(row[name+"_im"]))


with tempfile.TemporaryDirectory() as d:
    tmp = Path(d)
    signal = tmp/"signal.csv"
    tree = examples/"rcr_tree.csv"
    rcr = ["--rcr","left","1e7","8e7","1e-8"]
    with signal.open("w", newline="") as f:
        w = csv.writer(f)
        w.writerow(["t","root_mid_p","root_mid_q"])
        for i in range(256):
            t = i/256
            q = 1e-4
            p = 10000
            for hz in (1, 5, 10):
                dq = 1e-5*cmath.exp(1j*math.tau*hz*t)
                q += dq.real
                p += (reference(hz)[0]*dq).real
            w.writerow([t,p,q])
    out = tmp/"result"
    subprocess.run([exe,tree,signal,out,"--bins","10",*rcr], check=True)
    sites = {(r["id"],float(r["hz"])):r for r in read(out/"network.csv")}
    reflections = read(out/"reflections.csv")
    assert len(reflections)==11 and len(sites)==44
    for r in reflections:
        hz = float(r["hz"])
        root, total, local = reference(hz)
        check(c(r,"total"),total)
        check(c(sites["root",hz],"z"),root)
        # Matched fork. Only the left load generates a first return.
        single = .5*local*cmath.exp(-1j*math.tau*hz*.2)
        check(c(r,"first"),single)
        check(c(r,"higher"),total-single)
        step = 1e-5
        finite = (reference(hz,step)[1]-reference(hz,-step)[1])/(2*step)
        check(c(sites["left",hz],"sensitivity"),finite,2e-9)
        # Reconstruct junction fluxes independently from distal P and Q.
        branch_sum = 0j
        for name,delay in (("left",.05),("right",.075)):
            row = sites[name,hz]
            p = c(row,"pressure_gain")
            q = p/c(row,"z")
            a,b = math.cos(math.tau*hz*delay),1j*math.sin(math.tau*hz*delay)
            check(a*p+b*leaf_z*q,c(sites["fork",hz],"pressure_gain"))
            branch_sum += b*p/leaf_z + a*q
        fork = sites["fork",hz]
        check(branch_sum*z,c(fork,"pressure_gain")*z/c(fork,"z"))
        observed = sites["root",hz]
        if hz in (1,5,10):
            check(float(observed["z_error_abs"])/z,0)
            check(float(observed["gamma_error_abs"]),0)
            check(float(observed["gamma_phase_error_rad"]),0)
        else:
            assert not observed["z_error_abs"] and not observed["gamma_error_abs"]
    for args in (["--network"],rcr+rcr,["--rcr","root","1","1","1"],
                 ["--rcr","missing","1","1","1"],["--rcr","left","0","1","-1"]):
        proc = subprocess.run([exe,tree,signal,tmp/"bad",*args],capture_output=True)
        assert proc.returncode and not (tmp/"bad").exists()
    subprocess.run([exe,examples/"tree.csv",signal,tmp/"fixed","--network"],check=True)
    check(c(read(tmp/"fixed"/"reflections.csv")[0],"total"),.2)
