"""Compare periodic tree waveforms to a 68-beat, tapered nonlinear native calculation."""
import argparse
import cmath
import math
from pathlib import Path
import subprocess
import tempfile

from validate_graph9 import dump, fixture, project, rho, rows
from validate_operating9 import mesh

samples, max_bin = 1024, 96
fields = {"p": "pa", "q": "m3_s", "a": "m2"}
archive = project/"validation"


def wave(spectrum):
    if len(spectrum) != max_bin+1 or spectrum[0].imag != 0:
        raise ValueError("unexpected band or non-real DC")
    base = [cmath.exp(2j*math.pi*j/samples) for j in range(samples)]
    return [spectrum[0].real+2*math.fsum((z*base[(h*j) % samples]).real
                                       for h, z in enumerate(spectrum) if h)
            for j in range(samples)]


def reference(source, tau=4.16879205842971):
    return decode(rows(source/"jcj9-loads.csv"), rows(source/"jcj9-drive.csv"),
                  rows(source/"jcj9-native.csv"), rows(source/"jcj9-tail.csv"), tau)


def decode(loads, inlet, data, tail, tau):
    keys = ("rp_pa_s_m3", "rd_pa_s_m3", "c_m3_pa")
    explicit = {r["id"]: {k: float(r[k]) for k in keys} for r in loads}
    if len(loads) != 5 or len(explicit) != 5 or any(
            not math.isclose(o["rd_pa_s_m3"]*o["c_m3_pa"], tau, rel_tol=1e-12)
            for o in explicit.values()):
        raise ValueError("archived RCR mismatch")
    names = [v["id"] for v in rows(fixture/"arteries.csv")]
    if ([(r["id"], int(r["h"])) for r in data] != [(s, h) for s in names for h in range(max_bin+1)]
            or [r["id"] for r in tail] != names or [int(r["h"]) for r in inlet] != list(range(max_bin+1))):
        raise ValueError("missing, shuffled or duplicate harmonics")

    def synth(records, f):
        return wave([complex(float(r[f+"_re"]), float(r[f+"_im"])) for r in records])

    ref = {}
    for record in tail:
        name = record["id"]
        z = [r for r in data if r["id"] == name]
        for f, unit in fields.items():
            rms = float(record[f+"_rms_"+unit])
            if not 0 <= rms < math.inf:
                raise ValueError("invalid residual")
            ref[name, f] = synth(z, f), rms
    return explicit, synth(inlet, "q"), ref


def energy(values, target):
    """Mean squared errors, retaining all unresolved reference frequencies."""
    y, rms = target
    diff = [a-b for a, b in zip(values, y)]
    def ms(x, dc):
        return math.fsum((v-dc)**2 for v in x)/samples+rms*rms
    return (ms(diff, 0), ms(y, 0), ms(diff, math.fsum(diff)/samples), ms(y, math.fsum(y)/samples))


def relative(parts):
    result = {}
    for f in fields:
        e, r, e_ac, r_ac = (math.fsum(t) for t in zip(*(z for (_, k), z in parts.items() if k == f)))
        result[f] = math.sqrt(e/r)
        result[f+"_ac"] = math.sqrt(e_ac/r_ac)
    return result


def assess(file, mid, ref, drive, label):
    data = rows(file)
    if (len(data) != samples or any(float(r["t"]) != j/samples for j, r in enumerate(data))
            or abs(math.fsum(float(r["root_mid_q"]) for r in data)-math.fsum(drive)) > 1e-13):
        raise ValueError("unexpected sampling or inflow")
    terms = {}
    sites = []
    for key, name in mid.items():
        site = dict(**label, id=name)
        for f in fields:
            col = "m"+key+"_mid_"+("area" if f == "a" else f)
            y = [float(r[col]) for r in data]
            if not all(math.isfinite(x) for x in y) or (f == "a" and min(y) <= 0):
                raise ValueError("invalid numerical prediction")
            terms[name, f] = energy(y, ref[name, f])
            if f == "q":
                site["native_fraction"] = math.fsum(ref[name, f][0])/math.fsum(drive)
                site["model_fraction"] = math.fsum(y)/math.fsum(drive)
        site.update(relative({k: terms[k] for k in terms if k[0] == name}))
        sites.append(site)
    p = [float(r["root_mid_p"]) for r in data]
    return dict(**label, **relative(terms), inlet_min_pa=min(p), inlet_max_pa=max(p)), sites

def validate(exe, dest, source):
    explicit, drive, ref = reference(source)
    dest.mkdir(parents=True, exist_ok=True)
    dump(dest/"inflow.csv", [dict(t=j/samples, q_m3_s=x) for j, x in enumerate(drive)])
    results, sites = [], []
    for n in (1, 9, 33, 129):
        folder = dest/str(n)
        mid = mesh(folder, n, explicit)
        dump(folder/"sites.csv", [dict(id=s) for s in mid])
        for h in ((16, 32, 64, 96) if n == 129 else (96,)):
            for loaded in ([False, True] if n == 129 and h == 96 else [True]):
                out = folder/(str(h) if loaded else "reference")
                extra = ["--mean-wall", "7332.71", "--third-order"] if loaded else []
                subprocess.run([exe, folder/"segments.csv", folder/"loads.csv", dest/"inflow.csv",
                                out, "--sites", folder/"sites.csv", "--area", "--resistance",
                                "explicit", "--rho", str(rho), "--mu", ".004", "--profile", "9",
                                "--bins", str(h), *extra], check=True, stdout=subprocess.DEVNULL)
                cases = ({"mean": "full.csv", "quadratic": "second_order.csv", "cubic": "third_order.csv"}
                         if loaded else {"reference": "full.csv"})
                for mode, file in cases.items():
                    summary, stations = assess(out/file, mid, ref, drive, dict(n=n, h=h, model=mode))
                    results.append(summary)
                    if n == 129 and h == 96:
                        sites.extend(stations)
    dump(dest/"jcj9.csv", results)
    dump(dest/"jcj9-sites.csv", sites)


def check(dest):
    for filename in ("jcj9.csv", "jcj9-sites.csv"):
        found, expected = rows(dest/filename), rows(archive/filename)
        if len(found) != len(expected):
            raise ValueError(filename+" length")
        for record, ref in zip(found, expected):
            if record.keys() != ref.keys():
                raise ValueError(filename+" columns")
            for k in ref:
                if ref[k] != record[k] and (k in ("id", "model", "n", "h") or not math.isclose(
                        float(ref[k]), float(record[k]), abs_tol=2e-11, rel_tol=2e-9)):
                    raise ValueError(f"{filename}: {k} {record[k]} vs {ref[k]}")


def main():
    ap = argparse.ArgumentParser(description=__doc__)
    ap.add_argument("exe", type=Path)
    ap.add_argument("dest", nargs="?", type=Path)
    ap.add_argument("--reference", type=Path, default=archive)
    ap.add_argument("--check", action="store_true")
    args = ap.parse_args()
    if not args.dest and not args.check:
        ap.error("specify an output directory or --check")
    with tempfile.TemporaryDirectory() as tmp:
        dest = args.dest or Path(tmp)
        validate(args.exe.resolve(), dest, args.reference)
        if args.check:
            check(dest)


if __name__ == "__main__":
    main()
