"""Check the saved work-energy identities step by step and summarize them in nW."""
import argparse
import math
from pathlib import Path

from ale_ledger import groups, read, summarize, write
from audit_ale_power import audit


def report(steps, cuts, pressure, energy):
    data, power, faces = groups(steps), groups(energy), groups(cuts)
    if data.keys() != power.keys():
        raise ValueError("missing control-volume energy")
    cuts_power = {(r["family"], r["case"], r["opening"]): r["total_nw"] for r in audit(steps, cuts, pressure)}
    results = []
    for identity, history in data.items():
        group = power[identity]
        if len(group) != len(history):
            raise ValueError("incomplete energy series")
        ledger = summarize(history)
        prior = None
        for step, row, cut in zip(history, group, faces[identity]):
            if any(row[k] != step[k] for k in ("step", "phase_s", "dt_s")):
                raise ValueError("unmatched time integration")
            r = {k: float(x) for k, x in row.items() if k.endswith(("_j", "_w"))}
            if (not all(map(math.isfinite, r.values())) or
                    min(r["kinetic_before_j"], r["kinetic_after_j"], r["be_w"], r["viscous_w"]) < 0):
                raise ValueError("invalid energy data")
            if prior is not None and abs(prior-r["kinetic_before_j"]) > 1.e-21:
                raise ValueError("discontinuous kinetic energy")
            prior = r["kinetic_after_j"]
            dt = float(row["dt_s"])
            storage = (prior-r["kinetic_before_j"])/dt
            p = float(cut["entry_pa"])-float(cut["exit_pa"])
            q = .5*(float(step["entry_m3"])+float(step["exit_m3"]))/dt
            work = p*q+float(cut["entry_nonuniform_w"])-float(cut["exit_nonuniform_w"])
            residual = (storage+r["be_w"]+r["geometry_w"]+r["advective_w"]-r["div_kinetic_w"]-
                        r["relative_cut_w"]-r["relative_wall_w"]-r["mesh_pressure_w"]-r["div_pressure_w"]+
                        r["viscous_w"]-r["traction_cut_w"]-r["traction_wall_w"])
            if max(abs(work-r["relative_cut_w"]), abs(storage-r["storage_w"]), abs(residual-r["imbalance_w"]),
                   abs(r["inertia_check_w"]), abs(r["pressure_check_w"])) > 1.e-17:
                raise ValueError("energy identity failed")

        def avg(k, absolute=False):
            transform = abs if absolute else float
            return math.fsum(transform(float(r[k]))*float(r["dt_s"]) for r in group)/.8

        fields = {k[:-2]+"_nw": 1.e9*avg(k) for k in group[0] if k.endswith("_w") and "check" not in k}
        if abs(fields["relative_cut_nw"]-cuts_power[identity]) > 1.e-8:
            raise ValueError("independent cut pressure work mismatch")
        f, name, key = identity
        results.append(dict(family=f, case=name, opening=key, steps=len(history), direction=ledger["direction"],
                            **fields, outside_imbalance_nw=fields["imbalance_nw"]-fields["traction_jump_nw"],
                            mean_abs_imbalance_nw=1.e9*avg("imbalance_w", True),
                            peak_identity_error_w=max(abs(float(r[k])) for r in group
                                                      for k in ("inertia_check_w", "pressure_check_w")),
                            average_work_error_nw=abs(fields["relative_cut_nw"]-cuts_power[identity])))
    return results


def run(folder, prefix):
    return report(*(read(folder/(prefix+name+".csv")) for name in ("steps", "cuts", "pressure", "energy")))


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("folder", type=Path)
    parser.add_argument("output", type=Path)
    parser.add_argument("--prefix", default="")
    args = parser.parse_args()
    write(args.output, run(args.folder, args.prefix))
