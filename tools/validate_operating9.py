"""Separate the effect of mean dilation from taper in the nine-vessel study."""
import argparse
import csv
import math
from pathlib import Path
import subprocess
import tempfile

from validate_graph9 import compare, drive, dump, fixture, period, project, rho, rows, speed, terminal


def mesh(folder, n, explicit=None):
    if n < 1 or not n % 2:
        raise ValueError("use an odd slice count for exact midpoints")
    folder.mkdir(parents=True)
    ends = {v["id"]: v for v in rows(fixture/"loads.csv")}
    if explicit is not None and explicit.keys() != ends.keys():
        raise ValueError("unexpected terminal set")
    radii = {v["id"]: v for v in rows(fixture/"radii.csv")}
    segments, loads, middle = [], [], {}
    for v in rows(fixture/"arteries.csv"):
        name = v["id"]
        start = v["from"]
        r0, r1 = (float(radii[name][key]) for key in ("r_in_m", "r_out_m"))
        for j in range(n):
            label = f"{name}_{j+1}"
            r = r0*(r1/r0)**((j+.5)/n)
            end = v["to"] if j+1 == n else label
            segments.append(dict(id=label, **{"from": start}, to=end, length_m=float(v["length_m"])/n,
                                 area_m2=math.pi*r*r, c_m_s=speed(r), c_source="Olufsen", r_from="", r_to=""))
            if j == n//2:
                middle[label] = name
            start = end
        if name in ends:
            loads.append(terminal(label, r1, ends[name]) if explicit is None
                         else dict(id=label, **explicit[name]))
    dump(folder/"segments.csv", segments)
    dump(folder/"loads.csv", loads)
    return middle


def run(exe, folder, middle, profile, factor, loaded):
    mode = "equilibrated" if loaded else "reference"
    name = f"{profile}-{factor}-{mode}"
    path = folder/(name+".csv")
    out = folder/name
    points = [dict(t=period*j/32, q_m3_s=factor*math.fsum(
        q if h == 0 else 2*q*math.cos(2*math.pi*j*h/32) for h, q in drive.items())) for j in range(32)]
    dump(path, points)
    extra = ["--mean-wall", "0"] if loaded else []
    subprocess.run([exe, folder/"segments.csv", folder/"loads.csv", path, out, "--bins", "7",
                    "--resistance", "explicit", "--rho", str(rho), "--mu", ".004", "--profile", profile,
                    *extra], check=True, stdout=subprocess.DEVNULL)
    data = {}
    with (out/"harmonics.csv").open() as file:
        for row in csv.DictReader(file):
            h = round(period*float(row["hz"]))
            if row["id"] in middle and h in drive:
                for k in ("p", "q"):
                    data[middle[row["id"]], k, h] = complex(float(row[k+"_mid_re"]),
                                                           float(row[k+"_mid_im"]))/factor
    if len(data) != 9*len(drive)*2:
        raise ValueError("incomplete midpoint data")
    return data


def ac_floor(group, field):
    # No LTI response to this input can reproduce the omitted harmonics.
    rest = math.fsum(float(r[field+"_rest_rms"])**2 for r in group)
    inside = math.fsum(2*float(r[field+str(h)+suffix])**2 for r in group
                       for h in (1, 3, 7) for suffix in ("_re", "_im"))
    return math.sqrt(rest/(inside+rest))


def validate(exe, dest, reference):
    native = [r for r in rows(reference) if float(r["dx_m"]) == .00075]
    results = []
    coarse = {}
    for n in (33, 129):
        folder = dest/str(n)
        middle = mesh(folder, n)
        for profile in ("9", "womersley"):
            baseline = run(exe, folder, middle, profile, 1., False)
            for factor in (.1, 1., 4.):
                group = [r for r in native if float(r["factor"]) == factor and r["profile"] == profile]
                if len(group) != 9 or {r["id"] for r in group} != set(middle.values()):
                    raise ValueError("missing or duplicate native midpoint")
                loaded = run(exe, folder, middle, profile, factor, True)
                floor = {field+"_ac_floor": ac_floor(group, field) for field in ("p", "q")}
                for mode, data in (("reference", baseline), ("equilibrated", loaded)):
                    errors = compare(data, group)
                    if not all(math.isfinite(x) for x in errors.values()) or any(
                            errors[k+"_ac_l2"] < floor[k+"_ac_floor"] for k in ("p", "q")):
                        raise ValueError("invalid waveform error")
                    key = profile, factor, mode
                    if n == 33:
                        coarse[key] = errors
                    elif max(abs(v-coarse[key][k]) for k, v in errors.items()) > 5e-6:
                        raise ValueError("insufficient spatial resolution")
                    if mode == "equilibrated" and max(errors.values()) > .0032:
                        raise ValueError("unexpected operating point error")
                    results.append(dict(pieces=n, profile=profile, factor=factor, geometry=mode, **errors, **floor))
                    if n == 129:
                        print(profile, factor, mode, *(round(100*v, 5) for v in errors.values()))
    dump(dest/"summary.csv", results)


if __name__ == "__main__":
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("periodic", type=Path)
    p.add_argument("output", type=Path, nargs="?")
    p.add_argument("--reference", type=Path, default=project/"validation"/"native9.csv")
    args = p.parse_args()
    if args.output:
        validate(args.periodic, args.output, args.reference)
    else:
        with tempfile.TemporaryDirectory() as tmp:
            validate(args.periodic, Path(tmp)/"comparison", args.reference)
