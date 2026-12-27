"""Compare viscous laws and terminal matching at fixed geometry and drive."""
import csv
import math
from pathlib import Path
import subprocess
import sys
import tempfile

import silicone37

examples = Path(__file__).resolve().parents[1]/"examples"
rho = 1050.


def rows(path):
    with path.open() as stream:
        yield from csv.DictReader(stream)


def phasor(row, name):
    return complex(float(row[name+"_re"]), float(row[name+"_im"]))


def rms(seq):
    return math.sqrt(math.fsum(abs(y)**2 for y in seq)/len(seq))


def relative(x, y):
    if len(x) != len(y) or not y:
        raise ValueError("mismatched signals")
    return rms([a-b for a, b in zip(x, y)])/rms(y)


def network(solver, folder, graph, load, mode, drive, mu, bins, probe, outlets, walls=None):
    options = ["--walls", walls] if walls else []
    ref = None
    for profile in ("2", "9", "womersley"):
        out = folder/profile
        subprocess.run([solver, graph, load, drive, out, "--resistance", mode, "--rho", str(rho),
                        "--bins", str(bins), "--mu", str(mu), "--profile", profile, "--match-ac",
                        *options], check=True, stdout=subprocess.DEVNULL)
        z = [phasor(row, "zin") for row in rows(out/"harmonics.csv") if row["id"] == "root"]
        match = list(rows(out/"terminal_match.csv"))
        if len(z) != bins+1 or len(match) != bins*outlets:
            raise ValueError("missing harmonic or terminal")
        if ref is None:
            ref = z
        if profile == "womersley" and abs(z[0]/ref[0]-1) > 1e-12:
            raise ValueError("inconsistent Poiseuille limit")
        if profile != "2" and not relative(z[1:], ref[1:]) > 1e-3:
            raise ValueError("missing profile dependence at positive frequencies")
        for row in match:
            if not (phasor(row, "zc").real > 0 and abs(phasor(row, "fixed_reflection")) < 1):
                raise ValueError("nonpassive wave impedance")
        max_pb = max(abs(phasor(row, "matched_ac_pb_end")) for row in match)
        if not max_pb < 1e-9:
            raise ValueError("nonzero terminal backward wave")

        def trace(file):
            return [float(row[probe+"_mid_p"]) for row in rows(out/file)]

        full, fixed, ac = map(trace, ("full.csv", "matched.csv", "matched_ac.csv"))
        change = [a-b for a, b in zip(fixed, ac)]
        if abs(math.fsum(change)/len(change)) > 1e-9:
            raise ValueError("AC matching changed the mean")
        if not rms(change) > 1e-3:
            raise ValueError("expected nonzero reflection at fixed-resistance loads")
        summary = dict(network=folder.name, profile=profile, probe=probe, bins=bins, outlets=outlets,
                       dc_z_pa_s_m3=z[0].real, zin_ac_l2_vs_profile2=relative(z[1:], ref[1:]),
                       full_pp_pa=max(full)-min(full),
                       max_fixed_reflection=max(abs(phasor(r, "fixed_reflection")) for r in match),
                       max_matched_ac_pb_end_pa=max_pb, control_change_rms_pa=rms(change))
        print(folder.name, profile, "control RMS change (Pa)", rms(change))
        yield summary


def validate(solver, dest):
    dest.mkdir(parents=True)
    source = examples/"alastruey2009"
    drive = dest/"inflow55.csv"
    with drive.open("wb") as stream:
        subprocess.run([sys.executable, source/"inflow.py"], check=True, stdout=stream)
    summary = list(network(solver, dest/"tree55", source/"arteries.csv", source/"loads.csv",
                           "total", drive, .004, 120, "m27", 28))
    # Same 37-vessel Voigt materials and synthetic drive as validate_37.py.
    vessels = list(rows(examples/"alastruey2011"/"table2.csv"))
    grid, middle, loads = silicone37.mesh(dest, 9, vessels, rho)
    probe = "m"+next(k for k, v in middle.items() if v == "24")
    drive = dest/"inflow37.csv"
    with drive.open("w") as stream:
        print("t,q_m3_s", file=stream)
        for j in range(128):
            x = sum(math.cos(2*math.pi*k*j/128) for k in range(1, 21))
            print(j/128, (50+x)*1e-6, sep=",", file=stream)
    summary.extend(network(solver, dest/"silicone37", grid/"graph.csv", grid/"r.csv",
                           "pure", drive, .0025, 20, probe, len(loads), grid/"walls.csv"))
    with (dest/"summary.csv").open("w", newline="") as stream:
        writer = csv.DictWriter(stream, fieldnames=summary[0], lineterminator="\n")
        writer.writeheader()
        writer.writerows(summary)


if __name__ == "__main__":
    if len(sys.argv) == 3:
        validate(Path(sys.argv[1]), Path(sys.argv[2]))
    else:
        with tempfile.TemporaryDirectory() as tmp:
            validate(Path(sys.argv[1]), Path(tmp)/"networks")
