"""Compare the elastic B2, B3 and B4 trees to the six 1D schemes and archived 3D solution."""
import argparse
import math
from pathlib import Path
import subprocess
from tempfile import TemporaryDirectory

from import_elastic import fields, first, methods, offset, samples, stations
from validate_boileau37 import read, rms, write

fixture = Path(__file__).resolve().parents[1]/"examples"/"boileau2015"/"elastic"
rho, mu = 1060., .004
diastole = {2: 10933., 3: 9466.6666666667, 4: 9466.6666666667}
profile = {2: "2", 3: "9", 4: "9"}
# Length (m), radius (m), thickness (m), Young's modulus (Pa), from
# Boileau et al. Tables III, V and VII. B4 has two identical iliacs.
geometry = {2: {"cca": (.126, .003, .0003, 700000.)},
            3: {"uta": (.24137, .012, .0012, 400000.)},
            4: {"aorta": (.086, .0086, .001032, 500000.),
                "left": (.085, .006, .00072, 700000.), "right": (.085, .006, .00072, 700000.)}}
rcr = {2: (2.4875e8, 1.8697e9, 1.7529e-10),
       3: (1.1752e7, 1.1167e8, 1.0163e-8), 4: (6.8123e7, 3.1013e9, 3.6664e-10)}


def input_wave(b):
    terms = read(fixture/f"b{b}-inlet.csv")
    n = samples[b]
    if [int(t["h"]) for t in terms] != list(range({2: 27, 3: 41, 4: 23}[b])):
        raise ValueError("invalid Fourier drive")
    mean = float(terms[0]["coefficient_ml_s"])
    coeff = [(int(t["h"]), float(t["coefficient_ml_s"]), float(t["phase_rad"])) for t in terms[1:]]
    q = [1.e-6*(mean+math.fsum(a*math.sin(math.tau*h*i/n+p) for h, a, p in coeff)) for i in range(n)]
    return q, len(terms)-1


def measurements(b, raw=False):
    traces = {}
    for site in stations[b]:
        rows = read(fixture/f"b{b}-{site}.csv")
        n = samples[b]
        if [int(r["local_ms"]) for r in rows] != list(range(n)):
            raise ValueError("invalid local clock")
        for method in ("3D", *methods):
            start = first[b]+(offset[b] if method == "3D" and not raw else 0)
            for field in fields[:3 if b == 4 else 4]:
                # Re-index by original prescribed inlet phase. Never extrapolate.
                values = [float(rows[(j-start) % n][method+"_"+field]) for j in range(n)]
                if not all(map(math.isfinite, values)):
                    raise ValueError("nonfinite author data")
                traces[method, site, field] = values
    return traces


def prepare(folder, b, count):
    if count <= 0 or count % 2 == 0:
        raise ValueError("expected odd number of cells")
    q, high = input_wave(b)
    write(folder/"drive.csv", [dict(t=i*.001, q_m3_s=v) for i, v in enumerate(q)])
    segments, outlets, selection = [], [], []
    for name, (length, radius, wall, young) in geometry[b].items():
        z = math.sqrt(2*young*wall/(3*rho*radius))
        for i in range(count):
            key = f"{name}{i}"
            start = "aorta" if name in ("left", "right") else "root"
            left = start if i == 0 else f"v{name}{i-1}"
            right = name if i == count-1 else f"v{name}{i}"
            segments.append({"id": key, "from": left, "to": right, "length_m": length/count,
                             "area_m2": math.pi*radius**2, "c_m_s": z, "c_source": f"B{b}",
                             "r_from": "", "r_to": ""})
            if i in (0, count//2, count-1):
                selection.append(dict(id=key))
        if name != "aorta":
            rp, rd, c = rcr[b]
            outlets.append(dict(id=key, rp_pa_s_m3=rp, rd_pa_s_m3=rd, c_m3_pa=c))
    write(folder/"tree.csv", segments)
    write(folder/"outlets.csv", outlets)
    write(folder/"sites.csv", selection)
    return q, high


def predict(folder, b, count, q, model):
    prefix = {"second": "second_order_", "third": "third_order_", "balance": "balance_"}.get(model, "")
    mid = read(folder/(prefix[:-1]+".csv" if prefix else "full.csv"))
    ends = {}
    for row in read(folder/(prefix+"ends.csv")):
        ends.setdefault(row["id"], []).append(row)
    if any(len(rows) != len(q) or any(abs(float(r["t"])-.001*i) > 1.e-12 for i, r in enumerate(rows))
           for rows in [mid, *ends.values()]):
        raise ValueError("invalid output clock")
    key = next(iter(geometry[b]))
    inlet = ends[key+"0"]
    if max(abs(float(row["q_start_m3_s"])-v) for row, v in zip(inlet, q)) > 1.e-15:
        raise ValueError("inlet mismatch")
    end = ends[key+str(count-1)]
    residual = {}
    if b == 4:
        left, right = ends["left0"], ends["right0"]
        pressure = "total" if prefix else "p"
        residual["max_flow_error_m3_s"] = max(abs(float(a["q_end_m3_s"])-float(l["q_start_m3_s"])-
                                                 float(r["q_start_m3_s"])) for a, l, r in zip(end, left, right))
        residual["max_pressure_error_pa"] = max(abs(float(a[pressure+"_end_pa"])-float(v[pressure+"_start_pa"]))
                                                for a, l, r in zip(end, left, right) for v in (l, r))
        residual["peak_static_jump_pa"] = max(abs(float(a["p_end_pa"])-float(l["p_start_pa"]))
                                              for a, l in zip(end, left))
        if residual["max_flow_error_m3_s"] > 1.e-15 or residual["max_pressure_error_pa"] > 1.e-8:
            raise ValueError("junction mismatch")
    predictions = {}
    for site in stations[b]:
        name = "left" if site == "IliacMid" else key
        radius = geometry[b][name][1]
        if site == "Junction":
            # The author's junction is the downstream end of the parent.
            p, flow, area = ([float(row[v]) for row in end] for v in ("p_end_pa", "q_end_m3_s", "area_end_m2"))
        else:
            prefix = f"m{name}{count//2}_mid_"
            p, flow, area = ([float(row[prefix+v]) for row in mid] for v in ("p", "q", "area"))
        predictions[site, "p_kpa"] = [v*.001 for v in p]
        predictions[site, "q_ml_s"] = [v*1.e6 for v in flow]
        predictions[site, "dr_mm"] = [1.e3*(math.sqrt(v/math.pi)-radius) for v in area]
        if b != 4:
            predictions[site, "dp_kpa"] = [.001*(float(a["p_start_pa"])-float(d["p_end_pa"]))
                                            for a, d in zip(inlet, end)]
    return predictions, residual


def solve(exe, folder, b, count, mode, factor=2):
    folder.mkdir(parents=True)
    q, high = prepare(folder, b, count)
    options = [] if mode == "fixed" else ["--mean-wall", str(diastole[b])]
    if mode == "mean":
        options.append("--second-order")
    elif mode == "cubic":
        options.append("--third-order")
    elif mode == "balance":
        options += ["--third-order", "--harmonic-balance", "--drive-bins", str(high),
                    "--balance-tol", "1e-11", "--balance-shift", ".06", "--balance-iterations", "240"]
    out = folder/"out"
    subprocess.run([exe, folder/"tree.csv", folder/"outlets.csv", folder/"drive.csv", out,
                    "--resistance", "explicit", "--sites", folder/"sites.csv", "--rho", str(rho),
                    "--mu", str(mu), "--profile", "womersley" if mode == "wom" else profile[b],
                    "--ends", "--area", "--bins", str(factor*high), *options], check=True, stdout=subprocess.DEVNULL)
    labels = {"mean": ["mean", "second"], "cubic": ["mean", "second", "third"],
              "balance": ["mean", "second", "third", "balance"]}
    for label in labels.get(mode, [mode]):
        data, residual = predict(out, b, count, q, label)
        yield label, data, residual


def evaluate(b, a, ref, site, field, model, target, count):
    if len(a) != samples[b] or len(ref) != samples[b]:
        raise ValueError("invalid comparison clock")
    scale = max(ref)
    diff = [v-u for v, u in zip(a, ref)]
    relative = [e/(u if field == "p_kpa" else scale) for e, u in zip(diff, ref)]
    avg = math.fsum(diff)/len(diff)
    mean = math.fsum(ref)/len(ref)
    return dict(benchmark=b, site=site, field=field, model=model, reference=target, slices=count,
                rms_pct=100*rms(relative), max_pct=100*max(map(abs, relative)), bias=avg, rmse=rms(diff),
                ac_l2_pct=100*rms([v-avg for v in diff])/rms([v-mean for v in ref]),
                reference_min=min(ref), reference_max=max(ref), model_min=min(a), model_max=max(a))


def run(exe, dest, quick):
    scores, authors, junctions, checks = [], [], [], []
    for b in (2, 3, 4):
        refs, raw = measurements(b), measurements(b, True)
        channels = [(site, f) for site in stations[b] for f in fields[:3 if b == 4 else 4]]
        for method in methods:
            for site, f in channels:
                data = refs[method, site, f]
                authors.append(evaluate(b, data, refs["3D", site, f], site, f, method, "3D", 0))
                if b != 4:
                    authors.append(evaluate(b, data, raw["3D", site, f], site, f, method, "3D_raw", 0))
        previous = {}
        for n in ((1, 9) if quick else (1, 3, 9, 27)):
            for rule in ("fixed", "mean", "wom"):
                for mode, pred, residual in solve(exe, dest/f"b{b}-{rule}-{n}", b, n, rule):
                    if residual:
                        junctions.append(dict(model=mode, slices=n, **residual))
                    for site, f in channels:
                        data = pred[site, f]
                        for target in ("3D", *methods) if n == 27 else ("3D", "FVM"):
                            row = evaluate(b, data, refs[target, site, f], site, f, mode, target, n)
                            scores.append(row)
                            if n == 9 and target == "3D":
                                checks.append(row)
                        if mode in previous:
                            coarse, coarse_data = previous[mode]
                            scores.append(evaluate(b, coarse_data[site, f], data, site, f, mode, f"grid{n}", coarse))
                    previous[mode] = n, pred
            if not quick and n == 27:
                for site in stations[b]:
                    records = [dict(t=i*.001) for i in range(samples[b])]
                    for s, f in channels:
                        if site != s:
                            continue
                        data = {k: refs[k, s, f] for k in ("3D", *methods)}
                        data.update({k: v[s, f] for k, (_, v) in previous.items()})
                        for k, samples_k in data.items():
                            for row, v in zip(records, samples_k):
                                row[k+"_"+f] = v
                    write(dest/f"b{b}-{site}.csv", records)
    write(dest/"scores.csv", scores)
    write(dest/"authors.csv", authors)
    write(dest/"junctions.csv", junctions)
    if quick:
        archived = read(fixture.parents[2]/"validation"/"elastic-scores.csv")
        expected = [r for r in archived if r["slices"] == "9" and r["reference"] == "3D"]
        if len(checks) != len(expected) or len(expected) != 68:
            raise ValueError("incomplete comparisons")
        for row, record in zip(checks, expected):
            if (any(str(row[k]) != record[k] for k in ("benchmark", "site", "field", "model")) or
                    any(abs(row[k]-float(record[k])) > 1.e-6 for k in ("rms_pct", "max_pct", "ac_l2_pct"))):
                raise ValueError("changed elastic replay")
    print(len(scores), "comparisons,", len(authors), "archived controls")


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("periodic", type=Path)
    group = parser.add_mutually_exclusive_group(required=True)
    group.add_argument("--check", action="store_true")
    group.add_argument("--out", type=Path)
    args = parser.parse_args()
    if args.check:
        with TemporaryDirectory() as temp:
            run(args.periodic, Path(temp), True)
    else:
        args.out.mkdir(parents=True)
        run(args.periodic, args.out, False)
