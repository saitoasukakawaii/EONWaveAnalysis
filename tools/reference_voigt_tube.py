"""Run a fully nonlinear EONCardio1D tube for the Voigt frequency-domain audit."""
import argparse
import hashlib
import json
import os
from pathlib import Path
import subprocess
import tempfile

import numpy as np

from validate_graph9 import dump
from voigt_tube import (A0, ARCHIVE, C0, CAP, CYCLES, E, FIELDS, H, L, MODULUS, MU, PERIOD, PHI,
                        R, RD, RHO, RP, SITES, cases, grid_cases, params)


def cycle_steps(cells, ratio):
    # Fixed-time-step studies may use a nonintegral number of steps per cell.
    steps = round(cells*ratio)
    if steps <= 2*ARCHIVE or abs(steps-cells*ratio) > 1.e-8 or steps % 2:
        raise ValueError("expected an even, integral step count resolving the archive")
    return steps


def setup(key):
    boundary, cells, ratio, amplitude = key
    steps = cycle_steps(cells, ratio)
    tube = dict(label="tube", sn=1, tn=2, L=L, M=cells, R0=R, E=E, h0=H, Pd=0., Pinit=0.,
                wellBalancedArtery=True, reconstruction="mc", gamma_profile=2, inlet="Q",
                outletType="wk3", R1=RP, R2=RD, Cc=CAP, Pout=0., wk3_integration="exponential_mean",
                inlet_sampling="mean", outputIndex=SITES)
    tube["inlet file"] = "q.dat"
    if boundary != "elastic":
        tube.update(viscoelastic_model="kelvin_voigt", phi_visco=PHI, viscoelastic_boundary=boundary)
    control = dict(Period=PERIOD, cycles=CYCLES, outputCycles=CYCLES-2, nsteps=steps, Ccfl=.6,
                   OUTPUTNSTEP=1, wall_friction="quasi_steady", momentum_profile="plug",
                   output_cycle_end=True, output_precision="roundtrip")
    config = dict(project_name="voigt", outputDir="native", blood=dict(rho=RHO, mu=MU, sigma=.5),
                  network=[tube], solver=control, write_results=["P", "Q", "A", "U"])
    x = np.arange(2*steps+1)/(2*steps)
    q = A0*amplitude*(np.sin(2*np.pi*x)+.5*np.sin(8*np.pi*x))
    q[-1] = 0.
    return config, np.column_stack((PERIOD*x, q))


def read(folder, key):
    boundary, n, ratio, _ = key
    steps = cycle_steps(n, ratio)
    dt = PERIOD/steps
    samples = 2*steps
    count = len(SITES)
    fields = {}
    for name in "PQUA":
        data = np.loadtxt(folder/"native"/f"tube_{name}.dat").reshape(samples, count, 3)
        t = PERIOD*(CYCLES-2)+np.arange(1, samples+1)*dt
        if (not np.isfinite(data).all() or abs(data[:, :, 0]-t[:, None]).max() > 2.e-11
                or abs(data[:, :, 1]-L*np.array(SITES)).max() > 1.e-12):
            raise ValueError("expected all steps at the three physical midpoints")
        fields[name] = data[:, :, 2]
    pressure, flow, velocity, area = (fields[f] for f in "PQUA")
    if (area.min() <= 0 or np.max(abs(flow-area*velocity)) > 1.e-17 or
            np.max(abs(velocity)/(C0*(area/A0)**.25)) >= 1):
        raise ValueError("invalid area, flow, velocity or subcriticality")
    # Test the native output's backward difference, using the actual
    # preceding sample even at the seam. Also check positive wall work.
    tau = 0. if boundary == "elastic" else PHI/E
    p_elastic = 2*MODULUS*(np.sqrt(area/A0)-1)
    da = np.diff(area, axis=0)[-steps:]
    p_visc = MODULUS*tau*(da/dt)/np.sqrt(A0*area[-steps:])
    gap = abs(pressure[-steps:]-p_elastic[-steps:]-p_visc).max()
    if gap > 1.e-7:
        raise ValueError(f"unexpected native pressure {gap} Pa")
    heat = np.sum(da*p_visc, axis=0)
    work = np.sum(.5*da*(pressure[-steps:]+pressure[-steps-1:-1]), axis=0)
    if tau and (min(heat) <= 0 or min(work) <= 0):
        raise ValueError("unexpected dissipative wall work")
    values = np.stack((pressure, flow, area-A0))
    first, last = np.split(values, 2, axis=1)
    cycle = np.linalg.norm(last-first, axis=1)/np.linalg.norm(last, axis=1)
    if np.max(cycle) > 1.e-7:
        raise ValueError(f"periodic residual {np.max(cycle)}")
    # Shift (dt,...,T) to (0,...,T-dt) without fitting a time offset.
    spectrum = np.fft.rfft(np.roll(last, 1, axis=1), axis=1)/steps
    weights = np.full(spectrum.shape[1], 2.)
    weights[0] = weights[-1] = 1.
    power = np.abs(spectrum)**2*weights[None, :, None]
    if not np.allclose(power.sum(axis=1), np.mean(last**2, axis=1), atol=0, rtol=1.e-12):
        raise ValueError("inconsistent reference spectral energy")
    tail = np.sqrt(power[:, ARCHIVE+1:].sum(axis=1))
    quality, harmonics = [], []
    for j, f in enumerate(SITES):
        meta = dict(**params(key), x_m=L*f)
        quality.append(dict(**meta, wall_linf_pa=gap, max_abs_u_c=np.max(abs(velocity[:, j]) /
                            (C0*(area[:, j]/A0)**.25)), work_j_m=work[j], heat_j_m=heat[j],
                            **{name+"_cycle": cycle[k, j] for k, name in enumerate(FIELDS)},
                            **{name+"_tail_rms": tail[k, j] for k, name in enumerate(FIELDS)}))
        for h in range(ARCHIVE+1):
            row = dict(**meta, h=h)
            for name, z in zip(FIELDS, spectrum[:, h, j]):
                row[name+"_re"], row[name+"_im"] = z.real, z.imag
            harmonics.append(row)
    return quality, harmonics


def solve(exe, dest, key):
    with tempfile.TemporaryDirectory(dir=dest) as temp:
        work = Path(temp)
        cfg, inlet = setup(key)
        np.savetxt(work/"q.dat", inlet, fmt="%.17g")
        (work/"case.yaml").write_text(json.dumps(cfg, indent=2))
        result = subprocess.run([exe, "-i", "case.yaml"], cwd=work, text=True, capture_output=True,
                                env={**os.environ, "OMP_NUM_THREADS": "1", "OMP_DYNAMIC": "FALSE"})
        if result.returncode:
            raise RuntimeError(f"{key}\n{result.stdout[-2000:]}\n{result.stderr[-2000:]}")
        return read(work, key)


def run(exe, dest, grid=False):
    dest.mkdir(parents=True)
    digest = hashlib.sha256(exe.read_bytes()).hexdigest()
    quality, spectra = [], []
    for key in (grid_cases() if grid else cases()):
        q, y = solve(exe, dest, key)
        quality.extend(q)
        spectra.extend(y)
        print(*key, f"pressure cycle {max(v['p_cycle'] for v in q):.3g}", flush=True)
    if hashlib.sha256(exe.read_bytes()).hexdigest() != digest:
        raise RuntimeError("reference executable changed during computation")
    stem = "balance-grid" if grid else "voigt-tube"
    (dest/f"{stem}-source.sha256").write_text(f"{digest}  {exe.name}\n")
    dump(dest/f"{stem}-native.csv", spectra)
    dump(dest/f"{stem}-quality.csv", quality)


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("executable", type=Path, help="EONCardio1D HREATS-TFBLAB")
    parser.add_argument("dest", type=Path, help="new output directory")
    parser.add_argument("--grid", action="store_true", help="independent space and time refinement")
    args = parser.parse_args()
    run(args.executable.resolve(), args.dest, args.grid)
