"""Compare all six archived B1 pressure fields to the causal linearized solution."""
import argparse
from hashlib import sha256
from math import exp, fsum, sqrt
from pathlib import Path
from zipfile import ZipFile

from single_pulse import center, decay, height, simple_wave, solution, speed, z0
from validate_boileau37 import write

archive_sha256 = "da31f4730aa3236e6dd3a686cc92a9bc19887807122b7b31f73c0ae695a2f86e"
grids = {"DCG": 5000, "FEM": 4001, "FVM": 1000, "LCG": 2000, "McC": 3201, "STM": 10001}


def energy(x, p):
    # Independent element sides at repeated DG coordinates. The reference
    # is sampled on the original grid. Omit unobserved end intervals.
    return .5*fsum((b-a)*(u*u+v*v) for a,b,u,v in zip(x,x[1:],p,p[1:]))


def compare(archive):
    for method,n in grids.items():
        for family,mu in (("inviscid",0.),("viscous",.004)):
            with archive.open(f"Benchmark1_SinglePulseModel/NumData/{method}_{family}.txt") as f:
                data = [list(map(float,line.split())) for line in f if line.strip()]
            if len(data) != n or any(len(row) != 9 for row in data):
                raise ValueError("unexpected B1 data dimensions")
            x, *fields = zip(*data)
            if x[0] < 0 or x[-1] > 10 or any(b<a for a,b in zip(x,x[1:])):
                raise ValueError("unordered B1 coordinates")
            for j,field in enumerate(fields):
                t = (2*j+1)/10
                p = [1000*v for v in field]
                ref = [solution(t,r,mu)[0] for r in x]
                diff = [a-b for a,b in zip(p,ref)]
                peak = max(range(n),key=p.__getitem__)
                exact = max(range(n),key=ref.__getitem__)
                envelope = height*z0*exp(-decay(mu)*x[peak]/speed)
                nonlinear = ""
                if mu == 0:
                    wave = [simple_wave(t,r)[0] for r in x]
                    delta = [a-b for a,b in zip(p,wave)]
                    nonlinear = 100*sqrt(energy(x,delta)/energy(x,wave))
                yield dict(method=method,mu_pa_s=mu,samples=n,time_s=t,
                           rel_l2_pct=100*sqrt(energy(x,diff)/energy(x,ref)),
                           simple_wave_l2_pct=nonlinear,
                           peak_pa=p[peak],sampled_ref_peak_pa=ref[exact],
                           peak_error_pct=100*(p[peak]/ref[exact]-1),
                           peak_x_m=x[peak],sampled_ref_peak_x_m=x[exact],
                           peak_dx_mm=1000*(x[peak]-x[exact]),
                           kinematic_x_m=speed*(t-center),
                           envelope_at_peak_pa=envelope,vs_envelope_pct=100*(p[peak]/envelope-1))


if __name__ == "__main__":
    cli = argparse.ArgumentParser(description=__doc__)
    cli.add_argument("archive",type=Path)
    cli.add_argument("output",type=Path)
    args = cli.parse_args()
    if sha256(args.archive.read_bytes()).hexdigest() != archive_sha256:
        cli.error("expected Figshare v1 Benchmark1_SinglePulseModel.zip")
    with ZipFile(args.archive) as z:
        scores = list(compare(z))
    if len(scores) != 96 or not all(0 <= r["rel_l2_pct"] < 25 for r in scores):
        raise ValueError("check time, units and reference waveform")
    write(args.output,scores)
