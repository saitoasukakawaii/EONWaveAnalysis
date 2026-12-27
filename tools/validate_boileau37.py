"""Score uncalibrated periodic solutions on the B5 silicone measurements."""
import argparse
import cmath
import csv
import math
from pathlib import Path
import subprocess
import tempfile

import silicone37

examples = Path(__file__).resolve().parents[1]/"examples"
period, rho, mu, pout, young = .827, 1050., .0025, 432.6, 1.2e6
samples, bins = 128, 20
# Published FVM pressure and flow RMS percentages from Boileau et al.
# (2015), Table X, identified by artery. Re-score the archived FVM as
# a check on the clock, units and comparison metric, never as ground truth.
table_x = {"10": (1.87, 12.11), "17": (2.44, 25.43), "11": (3.12, 14.24),
           "29": (3.75, 24.19), "14": (2.74, 12.70), "34": (3.30, 10.22),
           "7": (2.49, 11.62), "20": (2.33, 9.22)}


def read(path):
    with path.open() as f:
        return list(csv.DictReader(f))


def write(path, data):
    with path.open("w", newline="") as f:
        writer = csv.DictWriter(f, fieldnames=data[0], lineterminator="\n")
        writer.writeheader()
        writer.writerows(data)


def drive(inputs, dest):
    terms = read(inputs/"drive.csv")
    if [int(r["h"]) for r in terms] != list(range(bins+1)):
        raise ValueError("missing drive harmonics")
    q = []
    for i in range(samples):
        x = 2*math.pi*i/samples
        value = float(terms[0]["coefficient_l_min"])+math.fsum(
            float(r["coefficient_l_min"])*math.sin(int(r["h"])*x+float(r["phase_rad"])) for r in terms[1:])
        q.append(dict(t=period*i/samples, q_m3_s=value/60000))
    write(dest/"inflow.csv", q)
    return math.fsum(r["q_m3_s"] for r in q)/samples


def measured(inputs):
    sites, data, fvm = (read(inputs/(key+".csv")) for key in ("sites", "measured", "fvm"))
    if (len(sites) != 8 or len({s["id"] for s in sites}) != 8 or len(data) != 6556 or
            len(fvm) != 827 or any(abs(float(r["phase_s"])-i*.001) > 1e-12 for i, r in enumerate(fvm))):
        raise ValueError("invalid B5 measurements or FVM phase grid")
    signals = {}
    for site in sites:
        segment, name = site["id"], site["site"]
        local = [r for r in data if r["id"] == segment]
        t = [float(r["local_s"]) for r in local]
        if len(t) != int(site["samples"]) or t[0] != 0 or any(a >= b for a, b in zip(t, t[1:])):
            raise ValueError("invalid sampling times for "+name)
        # The archive declares a separate tini for each experimental site.
        # Retain every author sample, even for incomplete or overlong cycles.
        phase = [(x+float(site["tini_s"])) % period for x in t]
        for field, unit in (("p", "p_kpa"), ("q", "q_ml_s")):
            ref = [float(r[unit]) for r in local]
            table = [float(r[unit+"_"+segment]) for r in fvm]
            def interpolate(x):
                j = int(x)
                return table[j % 827]+(x-j)*(table[(j+1) % 827]-table[j % 827])
            signals[segment, name, field] = (phase, ref, [interpolate(x*1000) for x in phase])
    return signals


def rms(v):
    return math.sqrt(math.fsum(x*x for x in v)/len(v))


def metrics(field, predicted, reference):
    # Boileau et al., 2015, Sec. 3.8. Instantaneous P and peak Q.
    if len(predicted) != len(reference):
        raise ValueError("mismatched phase samples")
    peak, n = max(reference), len(reference)
    mean = math.fsum(reference)/n
    diff = [a-b for a, b in zip(predicted, reference)]
    bias = math.fsum(diff)/n
    relative = [e/(y if field == "p" else peak) for e, y in zip(diff, reference)]
    result = dict(rms_pct=100*rms(relative), max_pct=100*max(map(abs, relative)), bias=bias,
                  rmse=rms(diff), ac_l2_pct=100*rms([e-bias for e in diff])/rms([x-mean for x in reference]),
                  measured_min=min(reference), measured_max=peak,
                  predicted_min=min(predicted), predicted_max=max(predicted))
    if not all(math.isfinite(x) for x in result.values()):
        raise ValueError("invalid comparison")
    return result


def run(exe, dest, folder, middle, outlets, profile, wall, loaded, q0):
    out = folder/(profile+"-"+wall+("-mean" if loaded else ""))
    options = ["--walls", folder/"walls.csv"] if wall == "voigt" else []
    if loaded:
        options += ["--mean-wall", "0"]
    subprocess.run([exe, folder/"graph.csv", folder/"r.csv", dest/"inflow.csv", out, "--mu", str(mu),
                    "--rho", str(rho), "--profile", profile, "--bins", str(bins),
                    "--resistance", "pure", "--pout", str(pout), *options],
                   check=True, stdout=subprocess.DEVNULL)
    if loaded:
        check = read(out/"equilibrium.csv")
        if len(check) != 37*int(folder.name) or any(
                float(r["max_relative_residual"]) > 1e-11 or not 1 < float(r["radius_ratio"]) < 1.4
                for r in check):
            raise ValueError("invalid mean-wall equilibrium")
    signals = {}
    drained = 0.
    with (out/"harmonics.csv").open() as stream:
        for r in csv.DictReader(stream):
            site = r["id"]
            if site in outlets and float(r["hz"]) == 0:
                drained += float(r["q_end_re"])
            if site not in middle:
                continue
            for key, scale in (("p", .001), ("q", 1.e6)):
                terms = signals.setdefault((middle[site], key), [])
                if abs(float(r["hz"])*period-len(terms)) > 1e-10:
                    raise ValueError("misaligned harmonic grid")
                terms.append(scale*complex(float(r[key+"_mid_re"]), float(r[key+"_mid_im"])))
    if abs(drained-q0) > 1e-13 or len(signals) != 74 or any(len(v) != bins+1 for v in signals.values()):
        raise ValueError("flow imbalance or incomplete measurement locations")
    return signals


def synthesize(coefficients, phase):
    # Interpolate the analytic periodic solution directly, never fill missing measurements.
    return [coefficients[0].real+2*math.fsum((v*cmath.exp(2j*math.pi*h*t/period)).real
            for h, v in enumerate(coefficients[1:], 1)) for t in phase]


def geometry():
    # Table IX fixes E. Recompute wave speeds without rounding them to two decimals.
    vessels = read(examples/"alastruey2011"/"table2.csv")
    for v in vessels:
        for side in ("in", "out"):
            v["c_"+side+"_m_s"] = math.sqrt(2*young*float(v["h_mm"])/(3*rho*float(v["r_"+side+"_mm"])))
    return vessels


def validate(exe, dest, inputs, check=False):
    dest.mkdir(parents=True)
    measurements = measured(inputs)
    q0 = drive(inputs, dest)
    if abs(q0-3.1199/60000) > 1e-15:
        raise ValueError("incorrect inlet unit conversion")
    vessels = geometry()
    scores, traces, reference, sensitivity = [], {}, [], {}
    for (i, name, field), (phase, ref, fvm) in measurements.items():
        scores.append(dict(id=i, site=name, field=field, samples=len(phase), model="author_fvm", slices=0,
                           **metrics(field, fvm, ref)))
        published = table_x[i][field == "q"]
        delta = scores[-1]["rms_pct"]-published
        reference.append(dict(id=i, site=name, field=field, table_x_pct=published,
                              rescored_pct=scores[-1]["rms_pct"], difference_pp=delta))
        if abs(delta) > .32:
            raise ValueError("check phase, units and scoring against Table X at "+name)
        for j, t in enumerate(phase):
            traces[i, field, j] = dict(id=i, site=name, field=field, phase_s=t, measured=ref[j], author_fvm=fvm[j])
    for n in (9, 27):
        # Even cylindrical segments have a DC pressure gradient. Subdivide
        # them too when verifying convergence of the operating geometry.
        folder, middle, outlets = silicone37.mesh(dest, n, vessels, rho, split_all=True)
        for profile in ("9", "2", "womersley"):
            for wall, loaded in (("elastic", False), ("voigt", False), ("elastic", True), ("voigt", True)):
                model = ("mean_" if loaded else "")+wall+"_"+profile
                signals = run(exe, dest, folder, middle, outlets, profile, wall, loaded, q0)
                for (i, name, field), (phase, ref, _) in measurements.items():
                    predicted = synthesize(signals[i, field], phase)
                    scores.append(dict(id=i, site=name, field=field, samples=len(phase), model=model,
                                       slices=n, **metrics(field, predicted, ref)))
                    if n == 27:
                        for j, x in enumerate(predicted):
                            traces[i, field, j][model] = x
                        if wall == "voigt" and loaded:
                            # Perturb the supplied clock by known, common shifts.
                            # Never select a shift by minimizing the reference error.
                            for shift in (-5, -1, 0, 1, 5):
                                sample = synthesize(signals[i, field], [t+shift*.001 for t in phase]) if shift else predicted
                                error = metrics(field, sample, ref)["rms_pct"]
                                sensitivity.setdefault((model, field, shift), []).append(error)
        for wall in ("elastic", "voigt"):
            # Same Poiseuille resistance in both cases. Separate the DC
            # geometry control from the pulsatile impedance comparison.
            def operating(profile):
                return read(folder/(profile+"-"+wall+"-mean")/"operating.csv")
            for a, b in zip(operating("2"), operating("womersley")):
                if a["id"] != b["id"] or any(not math.isclose(float(a[k]), float(b[k]), rel_tol=1.e-11)
                                              for k in ("area_m2", "c_m_s")):
                    raise ValueError("DC-matched geometries disagree")
    write(dest/"reference.csv", reference)
    write(dest/"scores.csv", scores)
    write(dest/"traces.csv", list(traces.values()))
    write(dest/"timing.csv", [dict(model=model, field=field, offset_ms=shift,
                                   mean_rms_pct=math.fsum(v)/len(v), max_rms_pct=max(v))
                              for (model, field, shift), v in sensitivity.items()])
    summary = []
    for model in dict.fromkeys(s["model"] for s in scores):
        for field in ("p", "q"):
            group = [s for s in scores if s["field"] == field and s["model"] == model and s["slices"] != 9]
            coarse = [s for s in scores if s["field"] == field and s["model"] == model and s["slices"] == 9]
            if len(group) != 8 or (model != "author_fvm" and len(coarse) != 8):
                raise ValueError("missing comparison")
            worst = max(group, key=lambda r: r["rms_pct"])
            mean = math.fsum(s["rms_pct"] for s in group)/len(group)
            change = max((abs(r["rms_pct"]-s["rms_pct"]) for r, s in zip(coarse, group)), default=0.)
            if change > (.015 if field == "p" else .09):
                raise ValueError("check mesh sensitivity at "+model)
            summary.append(dict(model=model, field=field, mean_rms_pct=mean,
                                mean_ac_l2_pct=math.fsum(s["ac_l2_pct"] for s in group)/len(group),
                                worst_site=worst["site"],
                                worst_rms_pct=worst["rms_pct"], max_grid_change_pp=change if coarse else ""))
            print(model, field, "mean RMS %", mean, "worst", worst["site"], worst["rms_pct"], "grid pp", change)
    write(dest/"summary.csv", summary)
    if check:
        # A numerical regression check, separate from the experimental errors.
        expected = read(examples.parent/"validation"/"boileau37.csv")
        if len(scores) != len(expected):
            raise ValueError("incomplete B5 regression data")
        for row, ref in zip(scores, expected):
            if any(str(row[k]) != ref[k] for k in ("id", "site", "field", "samples", "model", "slices")):
                raise ValueError("unexpected B5 case")
            for k in ("rms_pct", "max_pct", "rmse", "bias", "ac_l2_pct", "measured_min", "measured_max",
                      "predicted_min", "predicted_max"):
                if not math.isclose(row[k], float(ref[k]), abs_tol=1e-7, rel_tol=1e-7):
                    raise ValueError(f"B5 regression {k} at {row['site']}, {row['model']}, {row['field']}")


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("solver", type=Path)
    parser.add_argument("output", type=Path, nargs="?")
    parser.add_argument("--inputs", type=Path, default=examples/"boileau2015")
    parser.add_argument("--check", action="store_true", help="check every score against the archived run")
    args = parser.parse_args()
    if args.output:
        validate(args.solver, args.output, args.inputs, args.check)
    else:
        with tempfile.TemporaryDirectory() as tmp:
            validate(args.solver, Path(tmp)/"comparison", args.inputs, args.check)
