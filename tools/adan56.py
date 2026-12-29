"""ADAN56 model under the assumptions of Boileau et al. (2015), section 4.6."""
import cmath
import csv
import math
from pathlib import Path
import subprocess

from import_adan56 import methods, names, sites, write

fixture = Path(__file__).resolve().parents[1]/"examples"/"adan56"
rho, mu, young, pd = 1040., .004, 225000., 10000.
samples = 1000
fields = (("p", "kpa", .001), ("q", "ml_s", 1.e6))


def read(path):
    with path.open() as f:
        return list(csv.DictReader(f))


def speed(radius):
    # h/R from Eq. (17), with exponents converted from cm^-1 to m^-1.
    ratio = .2802*math.exp(-505.3*radius)+.1324*math.exp(-11.14*radius)
    return math.sqrt(2*young*ratio/(3*rho))


def geometry():
    mesh = read(fixture/"mesh.csv")
    loads = read(fixture/"loads.csv")
    keyed = {r["id"]: r for r in mesh}
    if (len(mesh) != 77 or len(loads) != 31 or tuple(keyed[k]["name"] for k in sites) != names or
            {r["end"] for r in mesh}-{r["start"] for r in mesh} != {r["node"] for r in loads} or
            any(keyed[r["id"]]["end"] != r["node"] for r in loads)):
        raise ValueError("invalid ADAN56 tree")
    return mesh, loads


def resistance(mesh, loads):
    # Exact DC resistance of a Poiseuille cone for a linearly varying radius.
    # The symmetric polynomial also works at equal radii.
    conductance = {r["node"]: 1/(float(r["rp_pa_s_m3"])+float(r["rd_pa_s_m3"])) for r in loads}
    for row in reversed(mesh):
        a, b = float(row["radius_in_m"]), float(row["radius_out_m"])
        tube = 8*mu*float(row["length_m"])*(a*a+a*b+b*b)/(3*math.pi*(a*b)**3)
        parent = row["start"]
        conductance[parent] = conductance.get(parent, 0.)+1/(tube+1/conductance[row["end"]])
    return 1/conductance["0"]


def prepare(folder, mesh, loads, slices, shape):
    if slices < 1 or slices % 2 == 0 or shape not in ("linear", "exponential"):
        raise ValueError("use an odd number of slices with a known radial law")
    vessels, ends = [], {}
    for row in mesh:
        a, b = float(row["radius_in_m"]), float(row["radius_out_m"])
        key, start = row["id"], row["start"]
        for i in range(slices):
            x = (i+.5)/slices
            radius = a+(b-a)*x if shape == "linear" else a*(b/a)**x
            label = key if i == slices//2 else f"{key}_{i}"
            end = row["end"] if i == slices-1 else f"v{key}_{i}"
            vessels.append({"id": label, "from": start, "to": end, "length_m": float(row["length_m"])/slices,
                            "area_m2": math.pi*radius**2, "c_m_s": speed(radius), "c_source": "B6",
                            "r_from": "", "r_to": ""})
            start = end
        ends[key] = label
    write(folder/"tree.csv", vessels)
    write(folder/"rcr.csv", [dict(id=ends[r["id"]], rp_pa_s_m3=r["rp_pa_s_m3"],
                                  rd_pa_s_m3=r["rd_pa_s_m3"], c_m3_pa=r["c_m3_pa"]) for r in loads])
    write(folder/"selection.csv", [dict(id=key) for key in sites])


def drive():
    knots = [(float(r["t"]), float(r["q_m3_s"])) for r in read(fixture/"drive.csv")]
    if (len(knots) != 22 or knots[0][0] != 0 or knots[-1][0] != 1 or knots[0][1] != knots[-1][1]
            or any(a[0] >= b[0] for a, b in zip(knots, knots[1:]))):
        raise ValueError("invalid drive")
    return knots


def coefficients(knots, bins):
    """Integrate the periodic piecewise-linear drive through its slope jumps."""
    edges = list(zip(knots, knots[1:]))
    T = knots[-1][0]
    slopes = [(b-a)/(t-s) for (s, a), (t, b) in edges]
    result = [complex(math.fsum((t-s)*(a+b) for (s, a), (t, b) in edges)/(2*T))]
    for h in range(1, bins+1):
        omega = math.tau*h/T
        total = sum((v-slopes[i-1])*cmath.exp(-1j*omega*knots[i][0]) for i, v in enumerate(slopes))
        result.append(-total/(omega*omega*T))
    return result


def signal(knots, count, bins=None, sigma=0.):
    if bins is not None:
        spectrum = coefficients(knots, bins)
        if sigma:
            spectrum = [v*math.exp(-.5*(math.tau*h*sigma/knots[-1][0])**2)
                        for h, v in enumerate(spectrum)]
        return [spectrum[0].real+2*math.fsum((v*cmath.exp(1j*math.tau*h*i/count)).real
                for h, v in enumerate(spectrum[1:], 1)) for i in range(count)]
    result, j = [], 0
    for i in range(count):
        t = knots[-1][0]*i/count
        while t > knots[j+1][0]:
            j += 1
        (s, a), (u, b) = knots[j:j+2]
        result.append(a+(b-a)*(t-s)/(u-s))
    return result


def reference(method):
    if method not in methods:
        raise ValueError("unknown reference method")
    table = read(fixture/(method+".csv"))
    if len(table) != samples or any(abs(float(r["t"])-i/samples) > 1.e-12 for i, r in enumerate(table)):
        raise ValueError("wrong phase grid")
    return {(key, f): [float(r[f"{key}_{unit}"]) for r in table] for key in sites for f, unit, _ in fields}


def solve(exe, folder, slices, bins, loaded, profile="2", shape="linear", sampled=False, second=False,
          third=False, drive_bins=None, sigma=0., balance_shift=None, balance_tail=False):
    folder.mkdir(parents=True)
    mesh, loads = geometry()
    prepare(folder, mesh, loads, slices, shape)
    if drive_bins is None:
        drive_bins = bins
    if not 0 <= drive_bins <= bins or sigma < 0 or (sampled and (sigma or drive_bins != bins)):
        raise ValueError("inconsistent inlet bandwidth")
    q = signal(drive(), samples, None if sampled else drive_bins, sigma)
    supplied = q if drive_bins == bins else signal(drive(), samples, bins, sigma)
    write(folder/"flow.csv", [dict(t=i/samples, q_m3_s=v) for i, v in enumerate(supplied)])
    out = folder/"out"
    options = ["--mean-wall", str(pd)] if loaded else []
    if drive_bins < bins:
        options.extend(["--drive-bins", str(drive_bins)])
    if third:
        options.append("--third-order")
    elif second:
        options.append("--second-order")
    if balance_shift is not None:
        options.extend(["--harmonic-balance", "--balance-shift", str(balance_shift),
                        "--balance-iterations", "480"])
    if balance_tail:
        options.append("--balance-tail")
    subprocess.run([exe, folder/"tree.csv", folder/"rcr.csv", folder/"flow.csv", out, "--bins", str(bins),
                    "--resistance", "explicit", "--sites", folder/"selection.csv", "--profile", profile,
                    "--rho", str(rho), "--mu", str(mu), *options], check=True, stdout=subprocess.DEVNULL)
    if loaded:
        wall = read(out/"equilibrium.csv")
        if len(wall) != len(mesh)*slices or any(float(r["max_relative_residual"]) > 1.e-11 for r in wall):
            raise ValueError("mean wall did not converge")
    if drive_bins < bins:
        filtered = read(out/"drive.csv")
        if len(filtered) != samples or max(abs(float(r["q_drive_m3_s"])-v)
                                          for r, v in zip(filtered, q)) > 1e-15:
            raise ValueError("projected inflow differs from directly integrated input")
    param, = read(out/"parameters.csv")
    if not math.isclose(float(param["mean_q_m3_s"]), math.fsum(q)/samples, rel_tol=1.e-12):
        raise ValueError("invalid volume at inlet")

    def values(name):
        table = read(out/name)
        if (len(table) != samples or len(table[0]) != 2*(len(sites)+1)+1 or
                any(abs(float(r["t"])-i/samples) > 1.e-12 for i, r in enumerate(table))):
            raise ValueError("unexpected solved grid")
        if not sampled and max(abs(float(r["root_mid_q"])-v) for r, v in zip(table, q)) > 1.e-14:
            raise ValueError("band-limited inlet replay failed")
        return {(k, f): [scale*float(r[f"m{k}_mid_{f}"]) for r in table]
                for k in sites for f, _, scale in fields}

    if third or balance_shift is not None:
        solutions = {"mean": values("full.csv")}
        if second or third:
            solutions["second"] = values("second_order.csv")
        if third:
            solutions["third"] = values("third_order.csv")
        if balance_shift is not None:
            solutions["balance"] = values("balance.csv")
        return solutions
    return (values("full.csv"), float(param["mean_root_pa"])/float(param["mean_q_m3_s"]),
            values("second_order.csv") if second else None)
