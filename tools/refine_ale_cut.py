"""Optional conforming fluid-only refinement of a synthetic EONSim opening.

Run in the parent workspace with PYTHONPATH=scripts. No solver is launched.
The original wall, solid mesh, port triangles and nodal inlet stay fixed.
"""
import argparse
from itertools import combinations
from pathlib import Path
import shutil

import meshio
import numpy as np

from dissection_case import ROOT, REGISTRY, nodal, read, save, sha256, verify_manifest, write_manifest
from eonmesh.bundle import build, check
from eonmesh.dissection_sections import write_sections
from eonmesh.quality import analyze
from eonmesh.refine import refine
from eonmesh.topology import audit_bundle
from reference_tbad_volumes import registry


def split(x,t,labels,region,levels,floor):
    # Material interfaces between fluid subregions are cuts, not walls.
    # Respect the exterior of the entire fluid mesh. Track the original
    # parent of every descendant, including those in the adjacent lumens.
    parent = np.arange(len(t))
    fluid = np.full(len(t),10,dtype=np.int32)
    stats = []
    for level in range(levels):
        candidates = {e for cell in t[labels[parent]==region].tolist()
                      for e in combinations(sorted(cell),2)}
        before = len(x)
        while candidates:
            def rank(incidence):
                edges = candidates.intersection(incidence)
                return sorted(edges,key=lambda e:(-float(np.linalg.norm(x[e[0]]-x[e[1]])),e))
            q,cells,mat,history = refine(x,t,fluid,np.flatnonzero(labels[parent]==region),
                                          {"min_quality":floor},rank_edges=rank,check_before_reserving=True)
            if not history:
                break
            repeats = np.ones(len(t),dtype=int)
            for item in history:
                candidates.remove(tuple(item["edge"]))
                repeats[item["cells"]] += 1
            if repeats.max()!=2 or len(cells)!=repeats.sum():
                raise ValueError("unexpected split layout")
            x,t,fluid,parent = q,cells,mat,np.repeat(parent,repeats)
        if len(x)==before:
            raise ValueError("no eligible interior edge")
        info = analyze(x,t,fluid)
        stats.append(dict(level=level+1,added_nodes=len(x)-before,fluid_cells=len(t),
                          open_cells=int(np.sum(labels[parent]==region)),min_quality=float(info.mean_ratio.min())))
    return x,t,parent,stats


def mesh(source,target,hole,levels,floor):
    data = read(source/"dissection.json")
    old,tags,sections = registry(source/"vascular.map",data)
    region = data["tears"][hole]["region"]
    with np.load(source/"mesh.npz",allow_pickle=False) as full:
        table = dict(full)
    points,cells,labels = (table[k] for k in ("points","cells","anatomy"))
    is_fluid = np.isin(labels,[1,2,5])
    nodes,index = np.unique(cells[is_fluid],return_inverse=True)
    if not np.array_equal(index.reshape(-1,4),old) or not np.array_equal(
            labels[is_fluid],np.where(tags>=2,5,tags+1)):
        raise ValueError("lost the fluid order or material correspondence")
    x,t,parent,stats = split(points[nodes],old,tags,region,levels,floor)
    # Each original tetrahedron is covered exactly once by its children.
    initial = analyze(points[nodes],old,np.ones(len(old),dtype=int))
    actual = analyze(x,t,np.ones(len(t),dtype=int))
    child_volume = np.bincount(parent,weights=actual.volumes)
    if (not np.allclose(child_volume,initial.volumes,atol=0.,rtol=1.e-12) or
            not np.array_equal(x[:len(nodes)],points[nodes])):
        raise ValueError("cell volume or reference coordinate changed")
    old_count = len(points)
    table["points"] = np.vstack((points,x[len(nodes):]))
    global_ids = np.r_[nodes,np.arange(old_count,len(table["points"]))]
    reps = np.ones(len(cells),dtype=int)
    reps[is_fluid] = np.bincount(parent)
    next_fluid = np.repeat(is_fluid,reps)
    table["cells"] = np.repeat(cells,reps,axis=0)
    table["cells"][next_fluid] = global_ids[t]
    table["anatomy"] = np.repeat(labels,reps)
    materials = table["anatomy"].copy()
    materials[next_fluid] = np.where(tags[parent]>=2,98+tags[parent],tags[parent]+1)
    np.savez_compressed(target/"mesh.npz",**table)
    shutil.copyfile(source/"mesh"/"recipe.json",target/"recipe.json")
    dest = target/"mesh"
    quality = build(target/"recipe.json",dest)
    if check(dest)!=quality or not audit_bundle(dest)["strict_pass"]:
        raise ValueError("mesh verification failed")
    write_sections(target,materials,["proximal","distal"],REGISTRY)
    for name in ("mesh/solid.msh","tissue_regions.txt"):
        if sha256(source/name)!=sha256(target/name):
            raise ValueError("changed solid or material data")
    a,b = (meshio.read(p/"mesh/fluid.msh") for p in (source,target))
    def boundary(m):
        return sorted((tuple(sorted(f)),i) for f,i in zip(m.get_cells_type("triangle"),
                      m.get_cell_data("gmsh:physical","triangle")))
    if (not np.array_equal(a.points,b.points[:len(a.points)]) or boundary(a)!=boundary(b) or
            not np.array_equal(t,b.get_cells_type("tetra"))):
        raise ValueError("the fluid boundary or element order changed")
    stations(target,data,t,tags[parent],x,sections)
    return stats,len(t)-len(old)


def stations(target,data,t,labels,x,prior):
    """Reconstruct the 12 original z stations in mm, excluding the side arm."""
    spec = read(target/"dissection.json")
    if spec["tears"]!=data["tears"] or spec["port_groups"]!=data["port_groups"]:
        raise ValueError("different section registry")
    for k,value in data["section_areas_m2"].items():
        if abs(spec["section_areas_m2"][k]-value)>1.e-16:
            raise ValueError("changed reference cut area")
    pairs = data["station_pairs"]
    if len(pairs)!=12:
        raise ValueError("unexpected station set")
    with (target/"vascular.map").open("a") as stream:
        for pair in pairs:
            z = pair["z_mm"]
            face = abs(x[t,2]-z)<1.e-10
            upper = np.max(x[t,2],axis=1)<=z+1.e-10
            for j,k in enumerate(("true_section","false_section")):
                code = pair[k]
                if code not in prior:
                    raise ValueError("unknown station")
                area = 0.
                use = (labels==j)&upper&(face.sum(axis=1)==3)
                for cell,mask in zip(t[use],face[use]):
                    ids = cell[mask]
                    if 1 < x[ids,0].mean() < 15:
                        a,b,c = x[ids]
                        area += .5*np.linalg.norm(np.cross(b-a,c-a))
                        print("S",*(ids+1),cell[~mask][0]+1,code,file=stream)
                if abs(area-60.)>1.e-9:
                    raise ValueError("unexpected station area")
    spec["station_pairs"] = pairs
    spec["sha256"]["vascular.map"] = sha256(target/"vascular.map")
    save(target/"dissection.json",spec)


def prepare(source,target,hole,levels,floor=.20):
    config,manifest = verify_manifest(source/"anatomy.eoncase")
    record = manifest["record"]
    model = read(config)
    if (not record["source"].startswith("synthetic TBAD ") or config.name!="experiment.json" or
            record["solver_revision"]!="local sha256 "+sha256(ROOT/"build/sim/eonsim") or
            model["time"]["scheme"]!="be" or model["fsi"]["stabilization_model"]!="svfsi_vms" or
            not 1<=levels<=2):
        raise ValueError("expected original synthetic BE/VMS case on the same solver")
    target.mkdir(parents=True)
    stats,delta = mesh(source,target,hole,levels,floor)
    flow,registration = nodal(target,2,1)
    if (registration!=record["registration"] or flow!=model["fsi"]["inlet"]["flow_rate"] or
            sha256(source/"nodal.dat")!=sha256(target/"nodal.dat")):
        raise ValueError("changed inlet waveform or registration")
    for group in model["fsi"]["young_groups"]:
        group["cells"] = [k+delta for k in group["cells"]]
    save(target/"experiment.json",model)
    save(target/"refinement.json",dict(parent_sha256=sha256(source/"anatomy.eoncase"),
         opening=hole,levels=stats,min_allowed=floor,fluid_cell_increment=delta))
    record["source"] += f" fluid refinement of {hole}, level {levels}"
    record["associated_files"].extend(["refinement.json","recipe.json"])
    verify_manifest(write_manifest(target/"experiment.json",record))
    print(target,stats,flush=True)


if __name__=="__main__":
    cli = argparse.ArgumentParser(description=__doc__)
    cli.add_argument("source",type=Path)
    cli.add_argument("dest",type=Path)
    cli.add_argument("hole",choices=REGISTRY)
    cli.add_argument("levels",type=int,choices=(1,2))
    args = cli.parse_args()
    prepare(args.source,args.dest,args.hole,args.levels)
