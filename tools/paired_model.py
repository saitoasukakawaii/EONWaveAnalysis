"""Fixed two-lumen graph family and half-open pressure and flow responses."""
import csv
import cmath
from dataclasses import dataclass
from functools import lru_cache
import math
import subprocess

import paired_case as c


def read(path):
    with path.open() as file:
        return list(csv.DictReader(file))


def write(path, rows):
    with path.open("w", newline="") as file:
        stream = csv.DictWriter(file, fieldnames=rows[0], lineterminator="\n")
        stream.writeheader()
        stream.writerows(rows)


@dataclass(frozen=True)
class Candidate:
    site: str
    resistance: float
    compliance: float
    orifice: bool = False

    def label(self):
        loss = "_orifice" if self.orifice else ""
        return f"{self.site}_r{self.resistance:g}_c{self.compliance:g}{loss}"

    def position_mm(self):
        if self.site == "absent":
            return None
        if self.site.startswith("x"):
            return float(self.site[1:])
        return c.position(int(self.site))*1000


def candidates(include_orifices=False):
    for nonlinear in ([False, True] if include_orifices else [False]):
        for cf in c.compliance_factors:
            yield Candidate("absent", 0., cf, nonlinear)
            for site in c.distal_sites:
                for rf in c.resistance_factors:
                    yield Candidate(str(site), rf, cf, nonlinear)


def prepare(directory, refinement):
    directory.mkdir(parents=True)
    sections = []
    n = c.cells*refinement
    dx = c.length/n
    for side in ("T", "F"):
        for i in range(n+1):
            a = side+("in" if i == 0 else str(i-1))
            b = side+("out" if i == n else str(i))
            sections.append(dict(id=side+"s"+str(i), **{"from": a}, to=b,
                                 length_m=dx/2 if i in (0, n) else dx,
                                 area_m2=c.area[side], c_m_s=math.sqrt(c.beta[side]/(2*c.rho)),
                                 c_source="sqrt", r_from="", r_to=""))
    write(directory/"segments.csv", sections)
    write(directory/"loads.csv", [dict(id="Tout", rp_pa_s_m3=c.rp, rd_pa_s_m3=c.rd, c_m3_pa=c.cap)])
    write(directory/"sources.csv", [dict(hz=h/c.period, node="Tin", q_re=v, q_im=0.) for h, v in c.drive.items()])


def links(candidate, refinement):
    n = c.cells*refinement
    result = []

    def link(name, j, resistance, compliance):
        result.append(dict(id=name, **{"from": "T"+str(j)}, to="F"+str(j),
                           r_pa_s_m3=resistance, l_pa_s2_m3=0., c_m3_pa=compliance))

    # Mechanical coupling is a volume per pressure in each control volume.
    for j in range(n):
        link("wall"+str(j), j, 0., c.flap*candidate.compliance*c.length/n)
    link("entry", c.cell(c.entry, refinement), c.entry_r, 0.)
    if candidate.site != "absent":
        j = candidate.position_mm()*n/(1000*c.length)-.5
        if abs(j-round(j)) > 1.e-9 or not 0 <= j < n:
            raise ValueError("the opening must coincide with a model node")
        link("distal", round(j), c.distal_r*candidate.resistance, 0.)
    return result


@dataclass
class Response:
    waves: dict
    volumes: dict
    spectra: dict


# Include generated harmonics even when the corresponding drive is zero.
@lru_cache(maxsize=None)
def basis(h):
    if h < 0 or 2*h >= c.samples:
        raise ValueError("invalid output harmonic")
    return [complex(math.cos(2*math.pi*h*j/c.samples), math.sin(2*math.pi*h*j/c.samples))
            for j in range(c.samples)]


def wave(terms):
    parts = [(v*(2 if h else 1), basis(h)) for h, v in sorted(terms.items())]
    return [math.fsum((v*b[j]).real for v, b in parts)
            for j in range(c.samples)]


def face_terms(key, refinement, harmonics, p, a, b):
    """Exact midpoint of a uniform vessel section, between two flap links."""
    field, loc = key.split("@")
    side, j = field[-1], int(loc)*refinement
    dx = c.length/(c.cells*refinement)
    radius_term = 2*math.pi*(c.profile+2)*c.viscosity/(c.rho*c.area[side])
    speed_sq = c.beta[side]/(2*c.rho)
    values = {}
    for h in harmonics:
        s = 2j*math.pi*h/c.period
        gamma = cmath.sqrt(s*(s+radius_term)/speed_sq)
        if field[0] == "p":
            total = p[side+str(j-1), h]+p[side+str(j), h]
        else:
            total = a[side+"s"+str(j), h]+b[side+"s"+str(j), h]
        values[h] = total/(2*cmath.cosh(.5*dx*gamma))
    return values


def read_solution(folder, refinement, extra=(), spectra_only=False):
    def coefficients(file, label, field):
        result = {}
        for r in read(folder/file):
            h = c.period*float(r["hz"])
            if abs(h-round(h)) > 1e-10:
                raise ValueError("nonharmonic output")
            index = (r[label], round(h))
            if index in result:
                raise ValueError("duplicate graph measurement")
            result[index] = complex(float(r[field+"_re"]), float(r[field+"_im"]))
        return result
    p = coefficients("nodes.csv", "node", "p")
    a = coefficients("segments.csv", "id", "q_start")
    b = coefficients("segments.csv", "id", "q_end")
    harmonics = sorted({h for _, h in p})
    if not c.drive.keys() <= set(harmonics):
        raise ValueError("missing source harmonics")
    spectra = {}
    for key in (*c.channels, *extra):
        if "@" in key:
            spectra[key] = face_terms(key, refinement, harmonics, p, a, b)
            continue
        field, site = key.split("_")
        side = site[0]
        j = c.cell(int(site[1:]), refinement)
        if field == "p":
            terms = {h: p[side+str(j), h] for h in harmonics}
        else:
            # Half of the distributed flap compliance lies to either side
            # of the measurement. Sensor sites exclude both openings.
            terms = {h: .5*(b[side+"s"+str(j), h]+a[side+"s"+str(j+1), h]) for h in harmonics}
        spectra[key] = terms
    waves = {} if spectra_only else {k: wave(terms) for k, terms in spectra.items()}
    volumes = {}
    for r in read(folder/"volumes.csv"):
        if r["kind"] != "exchange":
            continue
        if r["id"].startswith("wall"):
            if r["direction"] != "closed" or float(r["forward_m3"])+float(r["reverse_m3"]) != 0:
                raise ValueError("flap movement counted as exchange")
            continue
        for direction in ("forward", "reverse", "net"):
            volumes[r["id"]+"_"+direction+"_m3"] = float(r[direction+"_m3"])
    if abs(volumes["entry_net_m3"]+volumes.get("distal_net_m3", 0)) > 1e-15:
        raise ValueError("false lumen cycle imbalance")
    for r in read(folder/"balance.csv"):
        if not (float(r["max_imbalance_m3_s"]) < 1e-15 and abs(float(r["residual_w"])) < 1e-12):
            raise ValueError("harmonic conservation error")
    return Response(waves, volumes, spectra)


def solve(exe, directory, candidate, refinement, high=15, extra=()):
    folder = directory/candidate.label()
    folder.mkdir()
    write(folder/"links.csv", links(candidate, refinement))
    out = folder/"solve"
    options = []
    if candidate.orifice:
        holes = [dict(id="entry", area_m2=2.5e-5, cd=.76)]
        if candidate.site != "absent":
            holes.append(dict(id="distal", area_m2=1.8e-5, cd=.76))
        write(folder/"orifices.csv", holes)
        options = ["--orifices", folder/"orifices.csv", "--harmonics", str(high)]
    subprocess.run([exe, directory/"segments.csv", directory/"loads.csv", directory/"sources.csv", out,
                    "--links", folder/"links.csv", "--rho", str(c.rho), "--mu", str(c.viscosity),
                    "--profile", str(c.profile), "--period", str(c.period), "--samples", str(c.samples), *options],
                   stdout=subprocess.DEVNULL, check=True)
    return read_solution(out, refinement, extra)


def sweep(exe, dest, refinement=1, include_orifices=False, high=15, extra=()):
    prepare(dest, refinement)
    return {k: solve(exe, dest, k, refinement, high, extra) for k in candidates(include_orifices)}
