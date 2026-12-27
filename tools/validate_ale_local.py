"""Measure the effect of refining only the fluid at one selected opening."""
import argparse
import json
import math
from pathlib import Path

from ale_ledger import calculate,groups,read,write
from audit_ale_energy import report
from audit_ale_momentum import report as axial
from audit_ale_power import audit
from audit_ale_weak import compare
from validate_ale_refinement import index,source

targets = {"true_branch":"distal","side_true":"distal","reference":"distal",
           "small_proximal":"proximal","small_distal":"distal"}


def base(name):
    return "tbad-small" if name.startswith("small_") else "tbad-yz-check"


def extract(root,out):
    # Additional native dependencies are needed only for re-integration.
    from eonmesh.anatomical_case import verify_manifest,sha256
    from eonmesh.quality import analyze
    from reference_tbad_volumes import registry,run
    from reference_ale_projection import project
    import numpy as np
    import meshio

    def load(folder,filename):
        return json.loads((folder/filename).read_text())

    paths,checks = [],[]
    for name,hole in targets.items():
        parent = root/base(name)/name/"case"
        config,old = verify_manifest(parent/"anatomy.eoncase")
        old_model = load(parent,config.name)
        prior = meshio.read(parent/"mesh/fluid.msh")
        def boundary(mesh):
            faces = mesh.get_cells_type("triangle")
            tags = mesh.get_cell_data("gmsh:physical","triangle")
            return sorted((tuple(sorted(f)),tag) for f,tag in zip(faces,tags))

        ref_vol = None
        for level in range(3):
            folder = root/f"tbad-local{level}"/name/"case" if level else parent
            if level or base(name)=="tbad-small":
                paths.append(folder)
            cfg,meta = verify_manifest(folder/"anatomy.eoncase")
            model = load(folder,cfg.name)
            mesh = meshio.read(folder/"mesh/fluid.msh")
            data = load(folder,"dissection.json")
            t,l,_ = registry(folder/"vascular.map",data)
            if (not np.array_equal(t,mesh.get_cells_type("tetra")) or
                    not np.array_equal(mesh.points[:len(prior.points)],prior.points) or
                    boundary(mesh)!=boundary(prior)):
                raise ValueError("case geometry or boundary changed")
            region = data["tears"][hole]["region"]
            qa = analyze(mesh.points,t,np.ones(len(t),dtype=int))
            vol = np.bincount(l,weights=qa.volumes)
            if not level:
                ref_vol = vol
            delta = len(t)-len(prior.get_cells_type("tetra"))
            for group in model["fsi"]["young_groups"]:
                group["cells"] = [v-delta for v in group["cells"]]
            if (model!=old_model or meta["record"]["solver_revision"]!=old["record"]["solver_revision"] or
                    any(meta["files"][k]!=old["files"][k] for k in ("nodal.dat","tissue_regions.txt","mesh/solid.msh")) or
                    not np.allclose(vol,ref_vol,atol=0,rtol=1.e-12)):
                raise ValueError("changed material, solver, volume or input conditions")
            parent_hash = sha256(parent/"anatomy.eoncase")
            if level:
                record = load(folder,"refinement.json")
                if (record["parent_sha256"]!=parent_hash or record["opening"]!=hole or
                        len(record["levels"])!=level or record["fluid_cell_increment"]!=delta):
                    raise ValueError("unmatched local refinement")
            checks.append(dict(family=folder.parents[1].name,case=name,target=hole,level=level,
                           fluid_cells=len(t),target_cells=int(sum(l==region)),min_quality=qa.mean_ratio.min(),
                           target_volume_mm3=vol[region]*1.e9,peak_region_change_m3=max(abs(vol-ref_vol)),
                           parent_sha256=parent_hash,manifest_sha256=sha256(folder/"anatomy.eoncase"),
                           map_sha256=sha256(folder/"vascular.map"),inlet_sha256=sha256(folder/"nodal.dat"),
                           solid_sha256=sha256(folder/"mesh/solid.msh")))
    run(paths,.8,out,with_momentum=True)
    write(out/"checks.csv",checks)
    write(out/"projection.csv",project(read(out/"steps.csv"),root))


def validate(folder):
    def tables(name):
        original = [r for r in read(folder/("extra-"+name+".csv")) if r["family"]=="tbad-yz-check" and
                    r["case"] in targets and base(r["case"])=="tbad-yz-check"]
        return original+read(folder/("local-"+name+".csv"))

    checks = index(read(folder/"local-checks.csv"),("family","case"))
    sources = index(tables("sources"),("family","case"))
    expected = {(fam,name) for name in targets for fam in (base(name),"tbad-local1","tbad-local2")}
    if (checks.keys()!=expected or sources.keys()!=expected or
            len({s["solver_sha256"] for s in sources.values()})!=1):
        raise ValueError("unpaired local refinements")
    archive = index(read(folder/"sources.csv"),("family","case"))
    for name in targets:
        if base(name)=="tbad-small":
            a,b = archive["tbad-centered",name],sources[base(name),name]
            if any(a[k]!=b[k] for k in ("map_sha256","input_sha256","frame_hashes_sha256","sections_sha256")):
                raise ValueError("unmatched centered small-hole replay")

    steps,ports,pressure,energy,weak,moments,proj = (tables(k) for k in
           ("steps","cuts","pressure","energy","weak","momentum","projection"))
    periodic = groups(steps)
    direct = index(calculate(steps))
    power = index(audit(steps,ports,pressure))
    work = index(report(steps,ports,pressure,energy))
    forms = index(compare(steps,energy,weak))
    projected = index(proj)
    forces = index(axial(steps,ports,moments),("family","case","opening","weight"))
    wanted = {(*k,side) for k in expected for side in ("proximal","distal")}
    if any(wanted!=v.keys() for v in (periodic,direct,power,work,forms,projected)) or len(forces)!=2*len(wanted):
        raise ValueError("missing opening")
    output = []
    for name,hole in targets.items():
        prior = checks[base(name),name]
        previous_count = 0
        for level,fam in enumerate((base(name),"tbad-local1","tbad-local2")):
            item,src = checks[fam,name],sources[fam,name]
            if (int(item["level"])!=level or item["target"]!=hole or
                    not int(item["fluid_cells"])>previous_count or
                    item["map_sha256"]!=src["map_sha256"] or src["first"]!="80" or src["last"]!="100" or
                    item["parent_sha256"]!=prior["manifest_sha256"] or
                    not 0.20<=float(item["min_quality"])<=1. or
                    not 0<=float(item["peak_region_change_m3"])<1.e-17 or
                    not abs(float(item["target_volume_mm3"])-(16 if name.startswith("small_") else 64))<1.e-8 or
                    any(item[k]!=prior[k] for k in ("solid_sha256","inlet_sha256"))):
                raise ValueError("changed mesh or inlet beyond the intended perturbation")
            previous_count = int(item["fluid_cells"])
            for other in ("proximal","distal"):
                k = fam,name,other
                d,p,f,w,a,z = direct[k],power[k],forms[k],work[k],forces[k+("flat",)],projected[k]
                n = int(periodic[k][0]["cells"])
                if (n!=(int(item["target_cells"]) if other==hole else 96) or d["steps"]!=20 or
                        p["ref_y_mm"]!=7 or p["ref_z_mm"]!=(14 if other=="proximal" else 34) or
                        not 0<=float(z["max_raw_difference_ml"])<1.e-13 or
                        any(not abs(p[side+"_net_ml"]-float(z["raw_"+side+"_ml"]))<1.e-12
                            for side in ("entry","exit"))):
                    raise ValueError("inconsistent cut or time series")
                limit = 1.e6*d["threshold_m3"]
                margin = 1.e6*d["margin_m3"]-p["last_net_change_ml"]
                shift = max(abs(p[s+"_net_ml"]-power[base(name),name,other][s+"_net_ml"]) for s in ("entry","exit"))
                output.append(dict(case=name,target=hole,opening=other,level=level,fluid_cells=previous_count,
                              cells=n,min_quality=float(item["min_quality"]),entry_nodes=d["entry_interior"],
                              exit_nodes=d["exit_interior"],entry_ml=p["entry_net_ml"],exit_ml=p["exit_net_ml"],
                              limit_ml=limit,drift_ml=p["last_net_change_ml"],margin_ml=margin,
                              direction=d["direction"] if margin>0 else "unresolved",max_shift_ml=shift,
                              weak_entry_ml=f["entry_weak_ml"],weak_exit_ml=f["exit_weak_ml"],
                              projected_entry_ml=float(z["projected_entry_ml"]),
                              projected_exit_ml=float(z["projected_exit_ml"]),aperture_pa=p["aperture_mean_pa"],
                              driving_pa=a["driving_pa"],sampling_pa=a["sampling_pa"],transport_pa=a["transport_pa"],
                              viscous_pa=a["viscous_pa"],stabilization_pa=a["stabilization_pa"],
                              total_nw=p["total_nw"],viscous_nw=w["viscous_nw"],stabilization_nw=f["stabilization_nw"]))
    if any(not math.isfinite(v) for row in output for v in row.values() if isinstance(v,float)):
        raise ValueError("nonfinite local comparison")
    return output


if __name__=="__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("output",type=Path,nargs="?")
    parser.add_argument("--native",type=Path,help="regenerate inputs from solver trajectories")
    args = parser.parse_args()
    if args.native:
        if not args.output:
            parser.error("supply a fresh output directory for native extraction")
        extract(args.native.resolve(),args.output)
    else:
        table = validate(source)
        print(len(table),"local cycles with fixed port and wall meshes")
        if args.output:
            write(args.output,table)
