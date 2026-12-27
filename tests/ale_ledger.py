"""Reconcile individual opening ledgers without the original 3D solver."""
from pathlib import Path
import sys

root = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(root/"tools"))
from ale_ledger import calculate, groups, read, summarize
from audit_ale_power import audit
from audit_ale_energy import report
from audit_ale_weak import compare
from audit_ale_momentum import report as axial

records = read(root/"examples"/"ale"/"steps.csv")
assert len(records) == 760
results = calculate(records)
assert len(results) == 35
base = {(r["family"], r["case"], r["opening"]): r for r in results}
for row in results:
    for k in ("max_gcl_m3", "max_div_check_m3", "max_section_check_m3"):
        assert row[k] < 1.e-20
    assert row["max_wall_relative_m_s"] < 1.e-12
    assert row["abs_geometry_m3"] < 1.e-12
    for key in ("entry", "exit"):
        assert abs(row[key+"_forward_m3"]-row[key+"_reverse_m3"]-row[key+"_net_m3"]) < 1.e-20
    if row["case"] == "sealed_proximal":
        assert row["opening"] == "distal"
    if not row["entry_interior"]:
        assert not row["exit_interior"] and row["max_relative_m_s"] < 1e-12
        assert row["direction"] == "unresolved"
r = base["tbad-yz", "true_branch", "distal"]
assert r["entry_net_m3"] > 0 > r["exit_net_m3"] and r["direction"] == "unresolved"
assert r["split_entry_low_m3"] < 0 < r["split_entry_high_m3"]
assert base["tbad-yz", "reference", "distal"]["direction"] == "forward"
assert sum(r["direction"] == "unresolved" for r in results) == 5
assert sum(r["direction"] == "unresolved" for r in calculate(records, relative=.01)) == 5
cuts = read(root/"examples"/"ale"/"cuts.csv")
stations = read(root/"examples"/"ale"/"pressure.csv")
energy = audit(records, cuts, stations)
assert len(energy) == 35
for row in energy:
    assert abs(row["uniform_nw"]-row["dc_nw"]-row["ac_nw"]) < 1.e-12
    assert abs(row["uniform_nw"]-.5*(row["entry_uniform_nw"]+row["exit_uniform_nw"])) < 1.e-12
    assert abs(row["total_nw"]-row["uniform_nw"]-row["nonuniform_nw"]) < 1.e-12
    assert row["last_net_change_ml"] < 5.e-5
    assert row["max_pressure_check_pa"] < 1.e-11
    assert row["max_area_check_m2"] < 1.e-18
    if row["case"] == "side_true" and row["opening"] == "distal":
        assert row["station_mean_pa"] < 0 and row["aperture_mean_pa"] < 0
        assert row["direction"] == "forward" and row["dc_nw"] < 0
        assert abs(row["total_nw"]-4.7019) < .001
for modified in (cuts[:-1], cuts[::-1], [dict(cuts[0], entry_pa="nan"), *cuts[1:]]):
    try:
        audit(records, modified, stations)
    except ValueError:
        continue
    raise ValueError("accepted an invalid cut history")
budget = read(root/"examples"/"ale"/"energy.csv")
energy_rows = report(records, cuts, stations, budget)
assert len(energy_rows) == len(results)
for row in energy_rows:
    assert row["peak_identity_error_w"] < 1.e-18
    assert row["average_work_error_nw"] < 1.e-10
    if row["case"] == "side_true" and row["opening"] == "distal":
        assert abs(row["be_nw"]-1.2575) < 1.e-4
        assert abs(row["viscous_nw"]-2.1512) < 1.e-4
        assert abs(row["imbalance_nw"]+3.3383) < 1.e-4
for bad_field in ("storage_w", "viscous_w", "dt_s", "kinetic_after_j", "relative_cut_w", "imbalance_w"):
    try:
        report(records, cuts, stations, [dict(budget[0], **{bad_field: "-1."}), *budget[1:]])
    except ValueError:
        continue
    raise ValueError("accepted invalid energy or time")
weak = read(root/"examples"/"ale"/"weak.csv")
summary = compare(records,budget,weak)
assert len(summary)==35
for row in summary:
    for side in ("entry","exit"):
        assert abs(row[side+"_raw_ml"]+row[side+"_divergence_ml"]+
                   row[side+"_subscale_ml"]-row[side+"_weak_ml"])<1.e-12
    if row["cut_support"]=="rim_only":
        assert row["free_nodes"]==0 and row["entry_weak_ml"]>.01
        assert abs(row["entry_raw_ml"])<1.e-12 and row["raw_direction"]=="unresolved"
    if row["family"]=="tbad-yz" and row["case"]=="true_branch" and row["opening"]=="distal":
        assert row["entry_raw_ml"]>0>row["exit_raw_ml"]
        assert abs(row["entry_weak_ml"]+.002455)<1.e-6
    if row["case"]=="side_true" and row["opening"]=="distal":
        assert abs(row["stabilization_nw"]-1.1023)<1.e-4
        assert abs(row["traction_change_nw"]+2.236)<1.e-4
        assert row["peak_coarse_momentum_n"]>1.e5*row["peak_momentum_n"]
assert sum(r["cut_support"]=="rim_only" for r in summary)==2
forces = read(root/"examples"/"ale"/"momentum.csv")
trial = axial(records,cuts,forces)
assert len(trial)==66
for r in trial:
    assert r["peak_residual_pa"]<1.e-6
    if r["case"]=="side_true" and r["opening"]=="distal":
        assert r["aperture_pa"]<r["driving_pa"]<0 and min(r["entry_net_ml"],r["exit_net_ml"])>0
        assert r["transport_pa"]<0 and r["stabilization_pa"]<0<r["viscous_pa"]
for bad in ("aperture_pa","driving_pa","transport_pa","gap_m","test_area_m2","weight"):
    try:
        axial(records,cuts,[dict(forces[0],**{bad:"-1"}),*forces[1:]])
    except ValueError:
        continue
    raise ValueError("invalid momentum decomposition")
for bad_field in ("entry_outer_m3","entry_inner_m3","stabilization_w","weak_cut_w",
                  "free_residual_w","mass_residual_m3","max_continuity_m3_s","phase_s"):
    try:
        compare(records,budget,[dict(weak[0],**{bad_field:"1."}),*weak[1:]])
    except ValueError:
        continue
    raise ValueError("accepted inconsistent weak moments")
sample = next(iter(groups(records).values()))
bad = [dict(r) for r in sample]
bad[-1]["wall_m3"] = .01
for data in (sample[1:], sample[:-1], [*sample, sample[-1]], bad, sample[::-1],
             [dict(sample[0],entry_interior="-1"),*sample[1:]]):
    try:
        summarize(data)
    except ValueError:
        continue
    raise ValueError("accepted a damaged trajectory")
for absolute, relative in [(-1., 0.), (0., 2.), (0., float("nan"))]:
    try:
        summarize(sample, absolute=absolute, relative=relative)
    except ValueError:
        continue
    raise ValueError("accepted invalid tolerances")
