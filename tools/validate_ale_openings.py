"""Separate local closure checks from predictions of a pressure-coupled graph."""
import argparse
import math
from pathlib import Path
from tempfile import TemporaryDirectory

from validate_ale_graph import (compare, groups, main, mu, opening_law, period, read,
                                rho, rms, source, write)

corrections = ("tube", "sampson", "mass_short", "mass_long", "both_short", "both_long")


def local(case, opening, correction, cd, sections, data, cuts):
    """Apply a pressure law directly to either measured flow. No graph fit."""
    a, r, l = opening_law(case, opening, correction)
    k = .5*rho/(a*cd)**2 if cd else 0.
    dt = period/len(data)
    if (len(data) != len(sections) or len(cuts) != len(data) or
            any(abs(float(x["dt_s"])-dt) > 1.e-12 for x in data)):
        raise ValueError("the local time difference requires uniform, matched steps")
    z = 14 if opening == "proximal" else 34
    if any(r["step"] != v["step"] or r["phase_s"] != v["phase_s"] or
           abs(1.e3*float(v["entry_ref_z_m"])-z) > 1.e-8 for r,v in zip(data,cuts)):
        raise ValueError("unmatched opening center or phase")
    field = f"dp_{z}mm_pa"
    dp = [float(row[field]) for row in sections]
    aperture = [float(row["entry_pa"])-float(row["exit_pa"]) for row in cuts]
    result = dict(area_mm2=a*1.e6, resistance_pa_s_m3=r, inertance_pa_s2_m3=l,
                  station_dp_mean_pa=math.fsum(dp)/len(dp), station_dp_rms_pa=rms(dp),
                  aperture_dp_mean_pa=math.fsum(aperture)/len(aperture), aperture_dp_rms_pa=rms(aperture))
    for face in ("entry", "exit"):
        q = [float(row[face+"_m3"])/dt for row in data]
        model = [v*(r+k*abs(v))+l*(v-q[j-1])/dt for j, v in enumerate(q)]
        result.update({face+"_re_peak": max(map(abs, q))*rho*2*math.sqrt(a/math.pi)/(a*mu),
                       face+"_model_mean_pa": math.fsum(model)/len(q),
                       face+"_model_power_uw": 1.e6*math.fsum(p*v for p, v in zip(model, q))/len(q)})
        for target,values in (("station",dp),("aperture",aperture)):
            prefix = face+"_"+target
            result[prefix+"_rms_pa"] = rms([x-y for x,y in zip(model,values)])
            result[prefix+"_power_uw"] = 1.e6*math.fsum(p*v for p,v in zip(values,q))/len(q)
    return result


def study(exe, registry, pressure, cuts, cases, profiles, variants, coefficients=(0., .76)):
    for case, family in cases:
        sections = [x for x in pressure if x["family"] == family and x["case"] == case]
        n = len(sections)
        if not n or n % 10:
            raise ValueError("missing matched steps")
        for correction in variants:
            for cd in coefficients:
                for profile in profiles:
                    with TemporaryDirectory() as temp:
                        rows = compare(exe, Path(temp), case, n//2, profile, cd, sections,
                                       registry, "be", n, correction)
                    for row in rows:
                        key = row["opening"]
                        stats = local(case, key, correction, cd, sections, registry[family, case, key],
                                      cuts[family,case,key])
                        yield {**row, "correction": correction, **stats}
        print(family, case, n, "steps", flush=True)


def run(exe, output, check=False):
    pressure = read(source/"pressure.csv")
    registry = groups(read(source/"steps.csv"))
    cuts = groups(read(source/"cuts.csv"))
    if check:
        results = list(study(exe, registry, pressure, cuts, [("reference", main["reference"])],
                             ["rectangular"], ["tube", "sampson", "both_short", "both_long"], [.76]))
        near = {r["correction"]: r for r in results if r["opening"] == "proximal"}
        assert len(results) == 8 and len(near) == 4
        assert abs(near["tube"]["entry_station_rms_pa"]-.423) < .001
        assert abs(near["both_short"]["entry_station_rms_pa"]-.150) < .001
        assert abs(near["tube"]["entry_aperture_rms_pa"]-.18564) < 1.e-5
        assert abs(near["both_short"]["entry_aperture_rms_pa"]-.13414) < 1.e-5
        assert abs(near["both_short"]["entry_model_mean_pa"]-near["sampson"]["entry_model_mean_pa"]) < 1.e-12
        assert near["both_long"]["inertance_pa_s2_m3"] > near["both_short"]["inertance_pa_s2_m3"]
        assert near["sampson"]["resistance_pa_s_m3"] > near["tube"]["resistance_pa_s_m3"]
        return
    rows = list(study(exe, registry, pressure, cuts, main.items(), ("2", "womersley", "rectangular"), corrections))
    write(output, rows)


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("graph", type=Path)
    parser.add_argument("output", type=Path, nargs="?")
    args = parser.parse_args()
    run(args.graph, args.output, args.output is None)
