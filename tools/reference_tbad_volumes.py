"""Reintegrate the last accepted BE cycle of EONSim dissection VTUs. No EONMesh imports."""
import argparse
import csv
from hashlib import sha256
import json
from pathlib import Path
from xml.etree import ElementTree as ET

import numpy as np

from moving_volume import MovingVolume
from ale_ledger import write


def field(path, cells, digest):
    raw = path.read_bytes()
    digest.update(sha256(raw).digest())
    piece = ET.fromstring(raw).find("./UnstructuredGrid/Piece")
    if piece is None:
        raise ValueError("expected one VTU piece")
    size = int(piece.get("NumberOfPoints"))

    def get(kind, name=None, dtype=float):
        query = "./"+kind+"/DataArray"+(f"[@Name='{name}']" if name else "")
        tab = piece.find(query)
        if tab is None or tab.get("format") != "ascii":
            raise ValueError("expected ASCII VTU array "+str(name))
        return np.fromstring(tab.text, sep=" ", dtype=dtype)

    if (int(piece.get("NumberOfCells")) != len(cells) or
            not np.array_equal(get("Cells", "connectivity", int).reshape(-1, 4), cells) or
            not np.all(get("Cells", "types", int) == 10) or
            not np.array_equal(get("Cells", "offsets", int), 4*np.arange(1, len(cells)+1))):
        raise ValueError("expected the same Tet4 cells as the volume map")
    points = get("Points").reshape(size, 3)
    velocity = get("PointData", "velocity").reshape(size, 3)
    ref = points-get("PointData", "mesh_displacement").reshape(size, 3)
    pressure = get("PointData", "pressure").reshape(size)
    return points, velocity, ref, pressure


def registry(path, config):
    raw = path.read_bytes()
    if sha256(raw).hexdigest() != config["sha256"]["vascular.map"]:
        raise ValueError("vascular map checksum mismatch")
    tagged, volumes = {}, []
    for line in raw.decode("ascii").splitlines():
        kind, *ids, tag = line.split()
        if len(ids) != 4 or kind not in ("V", "S"):
            raise ValueError("unexpected mapping row")
        index = tuple(int(k)-1 for k in ids)
        if kind == "V":
            volumes.append((*index, int(tag)))
        else:
            tagged.setdefault(int(tag), []).append(index)
    table = np.array(volumes, dtype=int)
    return table[:, :4], table[:, 4], tagged


def clock(case, period):
    text = (case/"tbad.log").read_text().splitlines()
    if not text or text[-1] != "status=success":
        raise ValueError("incomplete calculation")
    steps = []
    for line in text:
        if line.startswith("fsi_step="):
            fields = dict(p.split("=", 1) for p in line.split() if "=" in p)
            time, dt = float(fields["time"]), float(fields["accepted_dt"])
            last = steps[-1][0] if steps else 0.
            if not (int(fields["fsi_step"]) == len(steps)+1 and int(fields["time_order"]) == 1 and
                    dt > 0 and abs(time-last-dt) < 1e-12 and abs(time-float(fields["evaluation_time"])) < 1e-12):
                raise ValueError("expected consecutive accepted BE steps")
            steps.append((time, dt))
    end = steps[-1][0]
    first = next(i for i, (t, _) in enumerate(steps, 1) if abs(t-(end-period)) < 1e-12)
    return steps, first


def process(case, period, energy=None, weak=None, momentum=None):
    config = json.loads((case/"dissection.json").read_text())
    if (config["schema"] != "eonmesh.dissection-sections.v1" or config["units"] != "SI" or
            config["tear_positive"] != "true_to_false"):
        raise ValueError("unexpected section convention")
    steps, first = clock(case, period)
    cells, labels, sections = registry(case/"vascular.map", config)
    digest = sha256()
    old, previous, ref, _ = field(case/f"tbad_step{first}.vtu", cells, digest)
    parts = {}
    for name, spec in config["tears"].items():
        if spec["status"] == "absent":
            continue
        if spec["status"] != "open":
            raise ValueError("unknown opening state")
        v = MovingVolume(ref, cells, labels, spec["region"], config["true_region"], config["false_region"])
        for key, number in [("entry", spec["true_side"]), ("exit", spec["false_side"])]:
            v.verify_tag(key, sections[number])
        parts[name] = v
    registered = {config["true_region"], config["false_region"]}
    registered.update(config["tears"][name]["region"] for name in parts)
    if registered != set(labels):
        raise ValueError("unaccounted regions in the volume map")
    if energy is not None:
        from moving_energy import MovingEnergy
        fluid = json.loads((case/"experiment.json").read_text())["fsi"]
        budgets = {k: MovingEnergy(v, cells, fluid["density"], fluid["viscosity"]) for k, v in parts.items()}
    if weak is not None:
        from moving_weak import WeakBalance
        experiment = json.loads((case/"experiment.json").read_text())
        fluid = experiment["fsi"]
        if (fluid.get("stabilization_model") not in ("svfsi_vms","regular_tet") or experiment["time"]["scheme"]!="be" or
                any(k in fluid for k in ("stabilization_tau","stabilization_time_scale","svfsi_time_integration"))):
            raise ValueError("expected BE svfsi_vms or regular_tet with default stabilization time")
        form = fluid["stabilization_model"]
        if (case/"relabel.json").is_file():
            tag = json.loads((case/"relabel.json").read_text())["stabilization"]
            if tag=="symmetric_vms" and form=="svfsi_vms":
                form = tag
            elif tag!=form:
                raise ValueError("inconsistent permutation and stabilization labels")
        patches = {k: WeakBalance(v, cells, labels, config["tears"][k]["region"],
                                  fluid["density"], fluid["viscosity"],form)
                   for k,v in parts.items()}
        if momentum is not None:
            from moving_momentum import AxialTests
            axial = {k: AxialTests(patch,ref) for k,patch in patches.items()}
    # Use the recorded fluxes solely to check the independent integral.
    with (case/"tbad_sections.csv").open() as stream:
        native = {}
        for r in csv.DictReader(stream):
            key = int(r["step"]), int(r["section"])
            if key in native:
                raise ValueError("duplicate native output")
            native[key] = r
    rows, pressure, cuts = [], [], []
    # Two consecutive beat comparisons at the actual opening. Store
    # their stepwise differences so small beat drift remains visible
    # even when a node has a much larger absolute pressure.
    samples = len(steps)-first
    if first < 2*samples:
        raise ValueError("need at least three complete beats for the check")
    for j in range(first, len(steps)):
        for back in (1, 2):
            t, dt = steps[j-back*samples]
            if abs(steps[j][0]-t-back*period) > 1.e-10 or abs(steps[j][1]-dt) > 1.e-12:
                raise ValueError("time grid differs between beats")
    for step, (t, dt) in enumerate(steps[first:], first+1):
        new, velocity, origin, p = field(case/f"tbad_step{step}.vtu", cells, digest)
        if np.max(abs(origin-ref)) > 1.e-12:
            raise ValueError("mesh motion is inconsistent with the coordinates")
        phase = t-steps[first-1][0]
        def recorded(tag, key):
            r = native[step, tag]
            if abs(float(r["time_s"])-t) > 1.e-12 or not np.isfinite(float(r[key])):
                raise ValueError("invalid section measurement")
            return float(r[key])
        profile = dict(family=case.parents[1].name, case=case.parent.name, step=step, phase_s=phase,
                       inlet_m3_s=-recorded(1, "Q_relative_BE_m3_s"),
                       false_end_m3_s=recorded(4, "Q_relative_BE_m3_s"))
        for pair in config["station_pairs"]:
            a = recorded(pair["true_section"], "mean_pressure_Pa")
            b = recorded(pair["false_section"], "mean_pressure_Pa")
            profile[f"dp_{pair['z_mm']:g}mm_pa"] = a-b
        pressure.append(profile)
        for name, volume in parts.items():
            r = volume.step(old, new, velocity, dt)
            if energy is not None:
                work = budgets[name].budget(old, new, previous, velocity, p, dt)
                energy.append(dict(family=case.parents[1].name, case=case.parent.name, opening=name, step=step,
                                   phase_s=phase, dt_s=dt, **work))
            if weak is not None:
                terms = []
                residuals = patches[name].budget(old, new, previous, velocity, p, dt,
                                                 axial=axial[name] if momentum is not None else None,terms=terms)
                stamp = dict(family=case.parents[1].name,case=case.parent.name,opening=name,step=step,
                             phase_s=phase,dt_s=dt)
                weak.append(dict(**stamp,**residuals))
                if momentum is not None:
                    momentum.extend(dict(**stamp,**term) for term in terms)
            observed = volume.cut_pressures(old, new, velocity, p, dt)
            spec = config["tears"][name]
            worst, area_error, pressure_error = 0., 0., 0.
            for cut, number in [("entry", spec["true_side"]), ("exit", spec["false_side"])]:
                obs = native[step, number]
                observed[cut+"_ref_y_m"] = float(native[0, number]["centroid_y_m"])
                observed[cut+"_ref_z_m"] = float(native[0, number]["centroid_z_m"])
                for back in (0, 1):
                    j = step-back*samples
                    for column, suffix in (("Q_relative_BE_m3_s", "_m3_s"), ("mean_pressure_Pa", "_pa")):
                        diff = float(native[j, number][column])-float(native[j-samples, number][column])
                        observed[cut+("_last_change" if not back else "_prior_change")+suffix] = diff
                area_error = max(area_error, abs(observed[cut+"_area_m2"]-recorded(number, "area_m2")))
                pressure_error = max(pressure_error, abs(observed[cut+"_pa"]-recorded(number, "mean_pressure_Pa")))
                if area_error > 1.e-15 or pressure_error > 1.e-9:
                    raise ValueError("native aperture area or pressure mismatch")
                if abs(float(obs["time_s"])-t) > 1.e-12:
                    raise ValueError("native time mismatch")
                for key, measured, factor in [("_m3", "Q_relative_BE_m3_s", dt),
                                               ("_spatial_m3", "Q_spatial_m3_s", dt),
                                               ("_swept_m3", "swept_volume_m3", 1.)]:
                    difference = r[cut+key]-factor*float(obs[measured])
                    if not abs(difference) < 1.e-16:
                        raise ValueError("native section mismatch "+measured)
                    worst = max(worst, abs(difference))
            rows.append(dict(family=case.parents[1].name, case=case.parent.name, opening=name,
                             cells=len(volume.tets), step=step, phase_s=phase, dt_s=dt,
                             entry_interior=volume.interior_nodes("entry"),
                             exit_interior=volume.interior_nodes("exit"),
                             **r, section_error_m3=worst))
            cuts.append(dict(family=case.parents[1].name, case=case.parent.name, opening=name, step=step, phase_s=phase,
                             **observed, area_error_m2=area_error, pressure_error_pa=pressure_error))
        old, previous = new, velocity
    record = json.loads((case/"anatomy.eoncase").read_text())["record"]
    provenance = dict(family=case.parents[1].name, case=case.parent.name, first=first, last=len(steps),
                      map_sha256=config["sha256"]["vascular.map"], frame_hashes_sha256=digest.hexdigest(),
                      solver_sha256=record["solver_revision"].removeprefix("local sha256 "),
                      input_sha256=sha256((case/"experiment.json").read_bytes()).hexdigest(),
                      sections_sha256=sha256((case/"tbad_sections.csv").read_bytes()).hexdigest())
    print(provenance["family"], provenance["case"], len(rows), "opening steps", flush=True)
    return rows, provenance, pressure, cuts


def run(cases, period, dest, with_energy=False, with_weak=False, with_momentum=False):
    if not (period > 0 and np.isfinite(period)):
        raise ValueError("expected a finite positive period")
    rows, sources, pressures, cuts = [], [], [], []
    energy = [] if with_energy or with_weak or with_momentum else None
    weak = [] if with_weak or with_momentum else None
    momentum = [] if with_momentum else None
    for case in cases:
        record, source, pressure, cut = process(case.resolve(), period, energy, weak, momentum)
        rows.extend(record)
        sources.append(source)
        pressures.extend(pressure)
        cuts.extend(cut)
    dest.mkdir(parents=True)
    write(dest/"steps.csv", rows)
    write(dest/"sources.csv", sources)
    write(dest/"pressure.csv", pressures)
    write(dest/"cuts.csv", cuts)
    if energy is not None:
        write(dest/"energy.csv", energy)
    if weak is not None:
        write(dest/"weak.csv", weak)
    if momentum:
        write(dest/"momentum.csv",momentum)


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("output", type=Path)
    parser.add_argument("cases", type=Path, nargs="+", help="directories containing dissection.json")
    parser.add_argument("--period", default=.8, type=float)
    parser.add_argument("--energy", action="store_true", help="include a moving-volume work-energy audit")
    parser.add_argument("--weak", action="store_true", help="include energy and weak residuals for BE svfsi_vms or regular_tet")
    parser.add_argument("--momentum",action="store_true",help="include --weak and axial tests at resolved openings")
    args = parser.parse_args()
    run(args.cases, args.period, args.output, args.energy, args.weak,args.momentum)
