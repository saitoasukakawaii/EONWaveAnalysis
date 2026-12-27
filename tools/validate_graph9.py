"""Compare the frequency graph against balanced, nonlinear 1D tube midpoints."""
import argparse
import csv
import math
from pathlib import Path
import subprocess
import tempfile

project = Path(__file__).resolve().parents[1]
fixture = project/"tests"/"graph9"
rho, period = 1060., .8
drive = {0: 12.e-6, 1: -4.e-6, 3: -1.5e-6, 7: -.5e-6}


def rows(path):
    with path.open() as stream:
        return list(csv.DictReader(stream))


def dump(path, content):
    with path.open("w", newline="") as stream:
        writer = csv.DictWriter(stream, fieldnames=content[0], lineterminator="\n")
        writer.writeheader()
        writer.writerows(content)


def speed(r):
    # EONCardio1D Olufsen wall, linearized at zero transmural pressure.
    return math.sqrt((1.99925e6*math.exp(-2252.67*r)+86525.1)/(2*rho*(1-.5**2)))


def terminal(node, radius, load):
    total = float(load["r_pa_s_m3"])
    rp = min(.9*total, rho*speed(radius)/(math.pi*radius**2))
    return dict(id=node, rp_pa_s_m3=rp, rd_pa_s_m3=total-rp, c_m3_pa=load["c_m3_pa"])


def geometry(dest, shape, count):
    dest.mkdir(parents=True)
    if count < 2 or count % 2:
        raise ValueError("need an exact midpoint")
    ends = {r["id"]: r for r in rows(fixture/"loads.csv")}
    radii = {r["id"]: r for r in rows(fixture/"radii.csv")}
    segments, loads, sources = [], [], []
    for v in rows(fixture/"arteries.csv"):
        name = v["id"]
        r0, r1 = (float(radii[name][k]) for k in ("r_in_m", "r_out_m"))
        if name in ends:
            loads.append(terminal(v["to"], r1, ends[name]))
        # Same terminal impedances in all comparisons.
        def section(f):
            if shape == "projection":
                return float(v["area_m2"]), float(v["c_m_s"])
            if shape == "cylinder":
                r = math.sqrt((r1*r1-r0*r0)/(2*math.log(r1/r0))) if r0 != r1 else r0
            elif shape == "taper":
                r = r0*(r1/r0)**f
            else:
                raise ValueError("unknown geometry")
            return math.pi*r*r, speed(r)

        start = v["from"]
        for j in range(count):
            end = v["to"] if j+1 == count else f"{name}_{j+1}"
            a, c = section(j/count)
            b, d = section((j+1)/count)
            segments.append(dict(id=f"{name}_{j+1}", **{"from": start}, to=end,
                                 length_m=float(v["length_m"])/count, area_in_m2=a,
                                 c_in_m_s=c, area_out_m2=b, c_out_m_s=d, slices=128//count,
                                 wall_time_s=0., geometry="exponential_radius"))
            start = end
    for h, q in drive.items():
        sources.append(dict(hz=h/period, node="1", q_re=q, q_im=0.))
    dump(dest/"segments.csv", segments)
    dump(dest/"loads.csv", loads)
    dump(dest/"sources.csv", sources)


def solution(exe, folder, profile, count):
    out = folder/profile
    subprocess.run([exe, folder/"segments.csv", folder/"loads.csv", folder/"sources.csv", out,
                    "--rho", str(rho), "--mu", ".004", "--profile", profile],
                   check=True, stdout=subprocess.DEVNULL)
    for b in rows(out/"balance.csv"):
        if not (float(b["scaled_residual"]) < 1e-12 and float(b["max_imbalance_m3_s"]) < 1e-15
                and abs(float(b["residual_w"])) < 1e-10*float(b["input_w"])):
            raise ValueError("graph conservation failure")
    data = {}
    for file, label, field, key in [("nodes.csv", "node", "p", "p"),
                                    ("segments.csv", "id", "q_end", "q")]:
        for row in rows(out/file):
            name, _, j = row[label].rpartition("_")
            if not name or j != str(count//2):
                continue
            h = round(period*float(row["hz"]))
            data[name, key, h] = complex(float(row[field+"_re"]), float(row[field+"_im"]))
    if len(data) != 9*2*len(drive):
        raise ValueError("missing graph midpoint")
    return data


def compare(data, group):
    # Half-open uniform last beat. Real signals have two copies of each
    # positive-frequency energy. All other harmonics are absent in the graph.
    metrics = {}
    for field in ("p", "q"):
        totals = [0., 0., 0., 0.]
        for row in group:
            factor = float(row["factor"])
            values = {0: float(row[field+"0"])}
            for h in (1, 3, 7):
                key = field+str(h)
                values[h] = complex(float(row[key+"_re"]), float(row[key+"_im"]))
            rest = float(row[field+"_rest_rms"])**2
            ac_error = ac_energy = rest
            for h in (1, 3, 7):
                ac_error += 2*abs(factor*data[row["id"], field, h]-values[h])**2
                ac_energy += 2*abs(values[h])**2
            dc_error = abs(factor*data[row["id"], field, 0]-values[0])**2
            for i, x in enumerate([ac_error+dc_error, ac_energy+values[0]**2, ac_error, ac_energy]):
                totals[i] += x
        metrics[field+"_l2"] = math.sqrt(totals[0]/totals[1])
        metrics[field+"_ac_l2"] = math.sqrt(totals[2]/totals[3])
    return metrics


def validate(exe, dest, reference):
    native = rows(reference)
    names = {v["id"] for v in rows(fixture/"arteries.csv")}
    if len(native) != 162 or len(names) != 9:
        raise ValueError("expected 18 native cases with nine midpoints")
    output = []
    rough = {}
    for shape, count in (("projection", 2), ("cylinder", 2), ("taper", 8), ("taper", 16)):
        folder = dest/(shape+str(count))
        geometry(folder, shape, count)
        for profile in ("9", "womersley"):
            data = solution(exe, folder, profile, count)
            for dx in (.003, .0015, .00075):
                for factor in (.1, 1., 4.):
                    group = [r for r in native if r["profile"] == profile and float(r["dx_m"]) == dx
                             and float(r["factor"]) == factor]
                    if len(group) != 9 or {r["id"] for r in group} != names:
                        raise ValueError("missing or duplicate native midpoint")
                    drift = max(max(float(r["p_drift"]), float(r["q_drift"])) for r in group)
                    errors = compare(data, group)
                    if not drift < 1e-4 or not all(map(math.isfinite, errors.values())):
                        raise ValueError("nonperiodic or invalid result")
                    if shape == "taper":
                        key = (profile, dx, factor)
                        if count == 8:
                            rough[key] = errors
                        elif any(abs(value-rough[key][k]) > 1e-5 for k, value in errors.items()):
                            raise ValueError("insufficient wave speed interpolation accuracy")
                        if factor == .1 and dx == .00075 and max(errors.values()) > .003:
                            raise ValueError("unexpected small-signal mismatch")
                    output.append(dict(geometry=shape, parts=count, profile=profile, factor=factor,
                                       dx_m=dx, cells=sum(int(r["cells"]) for r in group),
                                       max_drift=drift, **errors))
                    if shape == "taper" and count == 16 and dx == .00075:
                        print(profile, factor, errors)
    dump(dest/"summary.csv", output)


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("graph", type=Path)
    parser.add_argument("output", type=Path, nargs="?")
    parser.add_argument("--reference", type=Path, default=project/"validation"/"native9.csv")
    args = parser.parse_args()
    if args.output:
        validate(args.graph, args.output, args.reference)
    else:
        with tempfile.TemporaryDirectory() as tmp:
            validate(args.graph, Path(tmp)/"comparison", args.reference)
