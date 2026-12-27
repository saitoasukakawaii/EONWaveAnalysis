"""Prepare fresh synthetic test cases differing only in local Tet4 order or stabilization."""
import argparse
import json
from pathlib import Path
import shutil

# Optional native experiment, requires the EONMesh checkout on PYTHONPATH.
from eonmesh.anatomical_case import sha256, verify_manifest, write_manifest

# All are even. The cycle keeps the fourth vertex unchanged.
orders = {"original": (0,1,2,3), "cycle": (1,2,0,3),
          "v0": (3,2,1,0), "v1": (2,3,0,1), "v2": (1,0,3,2)}


def write(file,data):
    with file.open("x") as stream:
        json.dump(data,stream,indent=2,sort_keys=True,allow_nan=False)
        stream.write("\n")


def reorder(mesh,volume,dest,order):
    """Keep point identities, surface orientations, cell indices and labels unchanged."""
    rows = mesh.read_text().splitlines()
    start = rows.index("$Elements")+2
    if rows[1]!="2.2 0 8" or rows[start+int(rows[start-1])]!="$EndElements":
        raise ValueError("expected ASCII Gmsh 2.2")
    before = []
    for j in range(start,start+int(rows[start-1])):
        data = rows[j].split()
        if data[1]!="4":
            continue
        if len(data)!=7+int(data[2]):
            raise ValueError("unexpected Tet4 row")
        ids = data[-4:]
        before.append(ids)
        rows[j] = " ".join(data[:-4]+[ids[i] for i in order])
    mapped, i = [],0
    for row in volume.read_text().splitlines():
        data = row.split()
        if data[0]=="V":
            if data[1:5]!=before[i]:
                raise ValueError("map has different Tet4 connectivity")
            row = " ".join(["V",*(data[k+1] for k in order),data[5]])
            i += 1
        elif data[0]!="S":
            raise ValueError("unrecognized section registry")
        mapped.append(row)
    if not before or i!=len(before):
        raise ValueError("incomplete volume registry")
    (dest/"mesh/fluid.msh").write_text("\n".join(rows)+"\n")
    (dest/"vascular.map").write_text("\n".join(mapped)+"\n")
    return i


def prepare(source,dest,key,regular=False,symmetric=None):
    cfg,manifest = verify_manifest(source/"anatomy.eoncase")
    model = json.loads(cfg.read_text())
    record = manifest["record"]
    if (not record["source"].startswith("synthetic TBAD ") or model["time"]["scheme"]!="be" or
            model["fsi"]["stabilization_model"]!="svfsi_vms" or cfg.name!="experiment.json"):
        raise ValueError("expected a synthetic BE dissection case")
    if symmetric is not None:
        if regular or not symmetric.is_file():
            raise ValueError("expected a separate symmetric VMS executable")
        digest = sha256(symmetric)
        if record["solver_revision"]=="local sha256 "+digest:
            raise ValueError("unexpected reuse of the original solver")
        record["solver_revision"] = "local sha256 "+digest
    (dest/"mesh").mkdir(parents=True)
    for name in ("mesh/solid.msh","nodal.dat","mesh.npz","registration.json","velocity.npz","tissue_regions.txt"):
        shutil.copyfile(source/name,dest/name)
    # mesh.npz preserves the pre-export labels in the original voxel space.
    n = reorder(source/"mesh/fluid.msh",source/"vascular.map",dest,orders[key])
    spec = json.loads((source/"dissection.json").read_text())
    for name in ("mesh/fluid.msh","vascular.map"):
        spec["sha256"][name] = sha256(dest/name)
    if any(sha256(dest/name)!=digest for name,digest in spec["sha256"].items()):
        raise ValueError("inconsistent associated file")
    write(dest/"dissection.json",spec)
    if regular:
        model["fsi"]["stabilization_model"] = "regular_tet"
        write(dest/cfg.name,model)
    else:
        shutil.copyfile(cfg,dest/cfg.name)
    form = "symmetric_vms" if symmetric else model["fsi"]["stabilization_model"]
    write(dest/"relabel.json",dict(parent_manifest_sha256=sha256(source/"anatomy.eoncase"),
          parent_map_sha256=sha256(source/"vascular.map"),fluid_tetrahedra=n,
          local_permutation=orders[key],stabilization=form))
    record["source"] += " relabel "+key+(" "+form if regular or symmetric else "")
    record["associated_files"] = [name for name in record["associated_files"] if name!="mesh/manifest.json"]
    record["associated_files"].append("relabel.json")
    verify_manifest(write_manifest(dest/cfg.name,record))


if __name__=="__main__":
    cli = argparse.ArgumentParser(description=__doc__)
    cli.add_argument("case",type=Path,help="source case directory containing anatomy.eoncase")
    cli.add_argument("dest",type=Path,help="new case directory")
    cli.add_argument("order",choices=orders)
    method = cli.add_mutually_exclusive_group()
    method.add_argument("--regular",action="store_true",help="separate invariant-metric SUPG/PSPG control")
    method.add_argument("--symmetric-vms",type=Path,help="record the separate metric-only solver by hash")
    args = cli.parse_args()
    prepare(args.case,args.dest,args.order,args.regular,args.symmetric_vms)
