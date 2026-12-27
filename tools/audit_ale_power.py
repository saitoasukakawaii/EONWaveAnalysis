"""Compare port and lumen pressures, relative work and beat drift without changing either flux."""
import argparse
import math
from pathlib import Path

from ale_ledger import groups, read, summarize, write


def interpolate(row, z):
    # Stations at 2, 6, ..., 46 mm. Archived shifted openings lie
    # halfway between two cuts and are kept separate from centered ones.
    i, w = divmod((z-2)/4., 1.)
    lo = 2+4*int(i)
    value = float(row[f"dp_{lo}mm_pa"])
    return value if not w else (1-w)*value+w*float(row[f"dp_{lo+4}mm_pa"])


def audit(steps, cuts, pressure):
    histories, ports = groups(steps), groups(cuts)
    sections = {(r["family"], r["case"], int(r["step"])): r for r in pressure}
    if len(sections) != len(pressure) or not histories or histories.keys() != ports.keys():
        raise ValueError("unmatched port and station records")
    if set(sections) != {(r["family"], r["case"], int(r["step"])) for r in steps}:
        raise ValueError("unmatched pressure phase or case")
    results = []
    for identity, data in histories.items():
        fam, name, key = identity
        ledger = summarize(data)
        faces = ports[identity]
        if len(data) != len(faces):
            raise ValueError("missing cut records")
        y, z = [round(1.e3*float(faces[0]["entry_ref_"+axis+"_m"]), 8) for axis in ("y", "z")]
        if not (2 <= z <= 46 and 0 < y < 12):
            raise ValueError("cut center outside the synthetic geometry")
        rows = []
        for step, port in zip(data, faces):
            record = sections[fam, name, int(step["step"])]
            if port["step"] != step["step"] or not (port["phase_s"] == step["phase_s"] == record["phase_s"]):
                raise ValueError("misaligned pressure and transport phases")
            if any(not math.isfinite(float(value)) for col, value in port.items()
                   if col not in {"family", "case", "opening"}):
                raise ValueError("invalid moving-cut observation")
            if (not 0 <= float(port["pressure_error_pa"]) < 1.e-9 or
                    not 0 <= float(port["area_error_m2"]) < 1.e-15):
                raise ValueError("pressure or area independent check failed")
            for side in ("entry", "exit"):
                if (float(port[side+"_area_m2"]) <= 0 or
                        abs(1.e3*float(port[side+"_ref_y_m"])-y) > 1.e-7 or
                        abs(1.e3*float(port[side+"_ref_z_m"])-z) > 1.e-7):
                    raise ValueError("inconsistent cut geometry")
            dt = float(step["dt_s"])
            station = interpolate(record, z)
            if not math.isfinite(station):
                raise ValueError("invalid station pressure")
            dp = float(port["entry_pa"])-float(port["exit_pa"])
            e, x = float(step["entry_m3"])/dt, float(step["exit_m3"])/dt
            q = .5*(e+x)
            correction = float(port["entry_nonuniform_w"])-float(port["exit_nonuniform_w"])
            rows.append(dict(dt=dt, dp=dp, station=station, q=q, dp2=dp*dp, error2=(station-dp)**2,
                             station_power=station*q, uniform=dp*q, correction=correction, entry=dp*e, exit=dp*x))
        duration = math.fsum(v["dt"] for v in rows)

        def avg(k):
            return math.fsum(r["dt"]*r[k] for r in rows)/duration

        # At each step use the midpoint of both area-averaged cut
        # pressures as a common gauge. This removes the arbitrary
        # common pressure times the instantaneous imbalance.
        dc = avg("dp")*avg("q")
        uniform = avg("uniform")
        cov = avg("correction")
        values = dict(family=fam, case=name, opening=key, ref_y_mm=y, ref_z_mm=z,
                      steps=len(rows), direction=ledger["direction"],
                      entry_net_ml=ledger["entry_net_m3"]*1.e6, exit_net_ml=ledger["exit_net_m3"]*1.e6,
                      station_mean_pa=avg("station"), aperture_mean_pa=avg("dp"),
                      aperture_rms_pa=math.sqrt(avg("dp2")), station_aperture_rms_pa=math.sqrt(avg("error2")),
                      station_power_nw=avg("station_power")*1.e9, dc_nw=dc*1.e9, ac_nw=(uniform-dc)*1.e9,
                      uniform_nw=uniform*1.e9, nonuniform_nw=cov*1.e9, total_nw=(uniform+cov)*1.e9,
                      entry_uniform_nw=avg("entry")*1.e9, exit_uniform_nw=avg("exit")*1.e9,
                      max_pressure_check_pa=max(float(r["pressure_error_pa"]) for r in faces),
                      max_area_check_m2=max(float(r["area_error_m2"]) for r in faces))
        for when in ("prior", "last"):
            for col, unit in [("m3_s", "flow"), ("pa", "pressure")]:
                values[f"{when}_peak_{unit}_change_{col}"] = max(
                    abs(float(r[f"{side}_{when}_change_{col}"])) for r in faces for side in ("entry", "exit"))
            values[f"{when}_net_change_ml"] = 1.e6*max(
                abs(math.fsum(float(r["dt_s"])*float(c[f"{s}_{when}_change_m3_s"]) for r, c in zip(data, faces)))
                for s in ("entry", "exit"))
        results.append(values)
    return results


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("source", type=Path)
    parser.add_argument("output", type=Path)
    parser.add_argument("--prefix", default="")
    args = parser.parse_args()
    write(args.output, audit(*(read(args.source/(args.prefix+table+".csv"))
                               for table in ("steps", "cuts", "pressure"))))
