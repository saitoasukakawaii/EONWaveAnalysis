"""Match a two-lumen graph to the prescribed excitation of the synthetic moving meshes."""
import argparse
import cmath
import math
from pathlib import Path
import subprocess
from tempfile import TemporaryDirectory

from ale_ledger import groups, read, summarize, write


source = Path(__file__).resolve().parents[1]/"examples"/"ale"
period = .8
knots = (0., .54, 1., .70, .25, -.08, .02, .03, .04, .02)
amplitude = 1.5928888888888886e-6
rho, mu, nu, thickness, area = 1060., .0035, .4, .002, 60.e-6
main = {"reference": "tbad-yz", "small_proximal": "tbad-centered", "small_distal": "tbad-centered",
        "sealed_proximal": "tbad-yz", "stiff_flap": "tbad-yz", "true_branch": "tbad-yz",
        "side_true": "tbad-branch", "side_false": "tbad-branch"}


def drive(phase):
    i, f = divmod(phase/period*len(knots), 1.)
    j = int(i)
    return amplitude*((1.-f)*knots[j % len(knots)]+f*knots[(j+1) % len(knots)])


def sinc(x):
    return math.sin(x)/x if x else 1.


def coefficient(h, steps=0):
    if steps:
        # Use exactly the imposed endpoint values. The time-stepped
        # solution includes aliases of the continuous forcing spectrum.
        series = sum(drive(j*period/steps)*cmath.exp(-2j*math.pi*h*j/steps)
                     for j in range(steps))/steps
        return complex(series.real) if not h or 2*h == steps else series
    # Periodic, piecewise linear drive. Transform the nodal hat functions
    # analytically to avoid aliasing a sampled triangular pulse.
    if h and h % len(knots) == 0:
        return 0j
    theta = math.pi*h/len(knots)
    return (amplitude*sinc(theta)**2/len(knots) *
            sum(q*cmath.exp(-2j*theta*j) for j, q in enumerate(knots)))


def signal(values, phase, window=0., steps=0):
    # Average over [phase-window, phase] or evaluate at the endpoint.
    if not steps:
        return values[0].real+2*math.fsum(
            (v*cmath.exp(2j*math.pi*h*(phase-.5*window)/period)).real*sinc(math.pi*h*window/period)
            for h, v in values.items() if h)
    # On a stepped grid use the exact right-endpoint sum on this
    # interval. A single real Nyquist bin has no conjugate partner.
    j, count = phase*steps/period, window*steps/period
    if max(abs(j-round(j)), abs(count-round(count))) > 1.e-9:
        raise ValueError("unmatched native time grid")
    j, count = round(j), max(1, round(count))
    center = j-.5*(count-1)
    return values[0].real+math.fsum(
        (v*cmath.exp(2j*math.pi*h*center/steps)).real*(1 if 2*h == steps else 2)
        *sinc(math.pi*h*count/steps)/sinc(math.pi*h/steps) for h, v in values.items() if h)


def opening_law(name, key, correction="tube"):
    """Equal-area circular bore plus optional isolated-aperture end effects."""
    a = 8.e-6 if name == "small_"+key else 32.e-6
    radius = math.sqrt(a/math.pi)
    sampson, extra = {"tube": (False, 0.), "sampson": (True, 0.),
                      "mass_short": (False, math.pi/2), "mass_long": (False, 16/(3*math.pi)),
                      "both_short": (True, math.pi/2), "both_long": (True, 16/(3*math.pi))}[correction]
    resistance = 8*math.pi*mu*thickness/a**2
    if sampson:
        resistance += 3*mu/radius**3
    return a, resistance, rho*(thickness+extra*radius)/a


def prepare(folder, name, high, cd, steps, rectangular, correction):
    segments, loads, links, holes = [], [], [], []
    branch = name in ("side_true", "side_false")
    weight = .8 if name == "true_branch" else .65

    def segment(a, b, length, section):
        c = math.sqrt(6.e5*thickness/(2*rho*math.sqrt(section/math.pi)*(1-nu**2)))
        segments.append({"id": "seg"+b, "from": a, "to": b, "length_m": length, "area_m2": section,
                         "c_m_s": c, "c_source": "equal_area", "r_from": "", "r_to": ""})
        if rectangular:
            segments[-1]["rectangular_aspect"] = 10./6. if section == area else 6./4.

    def load(node, fraction):
        loads.append(dict(id=node, rp_pa_s_m3=1.2e7/fraction, rd_pa_s_m3=1.2e8/fraction,
                          c_m3_pa=1.e-9*fraction))

    def cross(key, i, r, l, c):
        links.append({"id": key, "from": "T"+str(i), "to": "F"+str(i),
                      "r_pa_s_m3": r, "l_pa_s2_m3": l, "c_m3_pa": c})

    for side, fraction in (("T", weight), ("F", 1.-weight-(.15 if branch else 0.))):
        for j in range(26):
            segment(side+str(j), side+str(j+1), .002, area)
        load(side+"26", fraction)
    if branch:
        segment("T13" if name == "side_true" else "F13", "side", .008, 24.e-6)
        load("side", .15)
    flap = 6.e5 if name == "stiff_flap" else 1.8e5
    strip = (1-nu**2)*.01**5/(60*flap*thickness**3)
    for j in range(1, 26):
        cross("wall"+str(j), j, 0., 0., .002*strip)
    for key, j in (("proximal", 8), ("distal", 18)):
        if name == "sealed_"+key:
            continue
        a, r, l = opening_law(name, key, correction)
        cross(key, j, r, l, 0.)
        if cd:
            holes.append(dict(id=key, area_m2=a, cd=cd))
    for file, table in (("segments", segments), ("links", links), ("loads", loads), ("orifices", holes)):
        if table:
            write(folder/(file+".csv"), table)
    inputs = {h: coefficient(h, steps) for h in range(high+1)}
    if steps and max(abs(signal(inputs, j*period/steps, steps=steps)-drive(j*period/steps))
                     for j in range(steps)) > 1.e-16:
        raise ValueError("aliased drive failed to reconstruct")
    write(folder/"sources.csv", [dict(hz=h/period, node="T0", q_re=v.real, q_im=v.imag)
                                 for h, v in inputs.items()])


def predictions(exe, folder, name, high, profile, cd, rule, steps, correction):
    prepare(folder, name, high, cd, steps, profile == "rectangular", correction)
    out = folder/"solve"
    args = [exe, folder/"segments.csv", folder/"loads.csv", folder/"sources.csv", out,
            "--links", folder/"links.csv", "--period", str(period), "--samples", str(steps or 512),
            "--mu", str(mu), "--rho", str(rho), "--profile", "2" if profile == "rectangular" else profile]
    if steps:
        args.extend(["--time-symbol", rule])
    elif cd:
        args.extend(["--harmonics", str(high)])
    if cd:
        args.extend(["--orifices", folder/"orifices.csv"])
    subprocess.run(args, check=True, stdout=subprocess.DEVNULL)
    balance = read(out/"balance.csv")
    for r in balance:
        if not (float(r["max_imbalance_m3_s"]) < 1.e-15 and abs(float(r["residual_w"])) < 1.e-13):
            raise ValueError("inconsistent graph balance")

    def spectra(table, label, quantity):
        result = {}
        for row in read(out/(table+".csv")):
            key, h = row[label], round(period*float(row["hz"]))
            result.setdefault(key, {})[h] = complex(float(row[quantity+"_re"]), float(row[quantity+"_im"]))
        if any(v.keys() != set(range(high+1)) for v in result.values()):
            raise ValueError("unexpected harmonic output")
        return result

    p = spectra("nodes", "node", "p")
    q = spectra("links", "id", "exchange")
    volumes = {(v["kind"], v["id"]): v for v in read(out/"volumes.csv")}
    loss = read(out/"orifices.csv") if cd else []
    terminal = float(volumes["terminal", "F26"]["net_m3"])
    leaving = terminal
    if name == "side_false":
        leaving += float(volumes["terminal", "side"]["net_m3"])
    if abs(period*sum(v[0].real for v in q.values())-leaving) > 1.e-16:
        raise ValueError("false lumen balance failed")
    if name == "sealed_proximal" and "proximal" in q:
        raise ValueError("unexpected sealed communication")
    step = read(out/"step_power.csv") if steps else []
    work = {key: 1.e6*math.fsum(float(r[key+"_w"]) for r in balance)
            for key in ("input", "link", "terminal", "segment")}
    work.update({key: 1.e6*math.fsum(float(r[key+"_w"]) for r in step)
                 for key in ("link_step", "terminal_step")})
    work["quadratic"] = 1.e6*math.fsum(float(r["mean_quadratic_w"]) for r in loss)
    if work["link"]+1.e-10 < work["link_step"]+work["quadratic"]:
        raise ValueError("non-passive link after step correction")
    return p, q, volumes, terminal, max((float(r["omitted_rms_pa"]) for r in loss), default=0.), work


def rms(values):
    return math.sqrt(math.fsum(v*v for v in values)/len(values))


def compare(exe, folder, name, high, profile, cd, sections, registry, rule="continuous", steps=0,
            correction="tube"):
    p, q, volumes, terminal, omitted, work = predictions(exe, folder, name, high, profile, cd, rule, steps, correction)
    errors, peak = [], 0.
    for j in range(2, 26, 2):
        dp = {h: v-p["F"+str(j)][h] for h, v in p["T"+str(j)].items()}
        for row in sections:
            t = float(row["phase_s"])
            if abs(drive(t)-float(row["inlet_m3_s"])) > 1.e-16:
                raise ValueError("native input differs from the graph excitation")
            value = signal(dp, t, steps=steps)
            peak = max(peak, abs(value))
            errors.append(value-float(row[f"dp_{2*j-2}mm_pa"]))
    rows = []
    for key in ("proximal", "distal"):
        if key not in q:
            continue
        family = sections[0]["family"]
        data = registry[family, name, key]
        ledger = summarize(data)
        if len(data) != len(sections) or any(a["step"] != b["step"] for a, b in zip(data, sections)):
            raise ValueError("unpaired time steps")
        v = volumes["exchange", key]
        record = dict(family=family, case=name, opening=key, profile=profile, cd=cd, harmonics=high,
                      rule=rule, graph_steps=steps, native_steps=len(sections),
                      graph_net_ml=1.e6*float(v["net_m3"]), graph_forward_ml=1.e6*float(v["forward_m3"]),
                      graph_reverse_ml=1.e6*float(v["reverse_m3"]),
                      split_bound_ml=1.e6*float(v["split_bound_m3"]),
                      entry_net_ml=1.e6*ledger["entry_net_m3"], exit_net_ml=1.e6*ledger["exit_net_m3"],
                      direction_3d=ledger["direction"], direction_graph=v["direction"],
                      dp_rms_error_pa=rms(errors), dp_peak_pa=peak, omitted_pa=omitted,
                      graph_false_end_ml=1.e6*terminal,
                      native_false_end_ml=1.e6*math.fsum(float(a["dt_s"])*float(b["false_end_m3_s"])
                                                       for a, b in zip(data, sections)))
        for side in ("entry", "exit"):
            for mode in ("end", "mean"):
                error = []
                for r in data:
                    t, dt = float(r["phase_s"]), float(r["dt_s"])
                    y = signal(q[key], t, dt if mode == "mean" else 0., steps)
                    error.append((y-float(r[side+"_m3"])/dt)*1.e6)
                record[f"{side}_{mode}_rms_ml_s"] = rms(error)
        record.update({key+"_uw": value for key, value in work.items()})
        rows.append(record)
    return rows


def run(exe, dest, check=False):
    registry = groups(read(source/"steps.csv"))
    pressure = read(source/"pressure.csv")
    cases = ("reference", "true_branch", "sealed_proximal") if check else main
    settings = [(79, "2", 0.), (79, "2", .76)]
    if not check:
        settings += [(79, "2", .6), (79, "2", 1.), (79, "womersley", 0.), (79, "womersley", .76),
                     (39, "2", .76), (159, "2", .76),
                     (79, "rectangular", 0.), (79, "rectangular", .76)]
    rows = []
    for case in cases:
        sections = [r for r in pressure if r["case"] == case and r["family"] == main[case]]
        if len(sections) != 20:
            raise ValueError("expected 20 accepted samples")
        for high, profile, cd in settings:
            with TemporaryDirectory() as tmp:
                rows.extend(compare(exe, Path(tmp), case, high, profile, cd, sections, registry))
        schemes = [(20, "be", "2", .76), (20, "be", "rectangular", .76)]
        if not check:
            schemes += [(n, method, profile, .76) for method in ("be", "bdf2")
                        for profile in ("2", "womersley", "rectangular") for n in (20, 40, 80, 160)
                        if (n, method, profile, .76) not in schemes]
            schemes += [(20, "be", profile, 0.) for profile in ("2", "womersley", "rectangular")]
        for n, method, profile, cd in schemes:
            with TemporaryDirectory() as tmp:
                rows.extend(compare(exe, Path(tmp), case, n//2, profile, cd, sections, registry, method, n))
        print(case, "complete", flush=True)
    base = {r["case"]: r for r in rows if r["cd"] == 0. and r["profile"] == "2"
            and r["opening"] == "distal" and not r["graph_steps"]}
    for name, expected in (("reference", -.020959927513331374), ("true_branch", -.06283519624388145),
                           ("sealed_proximal", .11242582038654712)):
        if abs(base[name]["graph_net_ml"]-expected) > 1.e-10:
            raise ValueError("legacy throughflow mismatch")
    if base["true_branch"]["direction_3d"] != "unresolved":
        raise ValueError("the two faces disagree on direction")
    for row in rows:
        if row["graph_steps"] == row["native_steps"]:
            if row["entry_mean_rms_ml_s"] != row["entry_end_rms_ml_s"] or row["omitted_pa"] != 0.:
                raise ValueError("matched-step quadrature failed")
    write(dest, rows)


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("graph", type=Path)
    parser.add_argument("output", type=Path, nargs="?")
    args = parser.parse_args()
    if args.output:
        run(args.graph, args.output)
    else:
        with TemporaryDirectory() as tmp:
            run(args.graph, Path(tmp)/"summary.csv", True)
