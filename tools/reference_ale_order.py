"""Audit paired Tet4 permutations, read last beats and compare actual native fields."""
import argparse
from hashlib import sha256
import json
from pathlib import Path

import numpy as np
from eonmesh.anatomical_case import verify_manifest

from ale_ledger import write
from moving_energy import map_cells
from reference_tbad_volumes import clock, field, registry, run
from relabel_ale import orders


def load(case,filename):
    return json.loads((case/filename).read_text())


def metric(x,regular):
    _,inv = map_cells(x)
    g = np.concatenate((-inv.sum(axis=2,keepdims=True),inv),axis=2)
    if regular:
        return np.cbrt(.25)*(g@g.swapaxes(1,2))
    return g[:,:,:3]@g[:,:,:3].swapaxes(1,2)


def sample(case,baseline,parent):
    _,a = verify_manifest(case/"anatomy.eoncase")
    _,b = verify_manifest(baseline/"anatomy.eoncase")
    desc = load(case,"relabel.json")
    perm = desc["local_permutation"]
    model = load(case,"experiment.json")
    symmetric = desc["stabilization"] in ("regular_tet","symmetric_vms")
    base = load(parent,"experiment.json")
    if desc["stabilization"]=="regular_tet":
        base["fsi"]["stabilization_model"] = "regular_tet"
    if (model!=base or a["record"]["solver_revision"]!=b["record"]["solver_revision"] or
            desc["parent_manifest_sha256"]!=sha256((parent/"anatomy.eoncase").read_bytes()).hexdigest() or
            desc["parent_map_sha256"]!=sha256((parent/"vascular.map").read_bytes()).hexdigest()):
        raise ValueError("unexpected material, geometry source or solver")
    for item in ("nodal.dat","mesh/solid.msh","mesh.npz","tissue_regions.txt","velocity.npz"):
        if a["files"][item]!=b["files"][item]:
            raise ValueError("changed input "+item)
    (cells,labels,faces),(ref,tags,cuts) = (registry(p/"vascular.map",load(p,"dissection.json"))
                                         for p in (case,baseline))
    if (not np.array_equal(ref[:,perm],cells) or not np.array_equal(labels,tags) or
            not len(cells)==desc["fluid_tetrahedra"] or faces!=cuts):
        raise ValueError("connectivity change is not the requested permutation")
    steps,first = clock(case,.8)
    if (steps,first)!=clock(baseline,.8):
        raise ValueError("different clocks")
    peak = np.zeros(3)
    norm2,denom = 0.,0.
    digest,prior = sha256(),sha256()
    for k in range(first,len(steps)+1):
        x,u,x0,p = field(case/f"tbad_step{k}.vtu",cells,digest)
        y,v,y0,q = field(baseline/f"tbad_step{k}.vtu",ref,prior)
        if np.max(abs(x0-y0))>1.e-12:
            raise ValueError("changed mesh coordinates")
        if k==first:
            g = metric(y0[ref],symmetric)
            h = metric(y0[cells],symmetric)
            diff = np.linalg.norm(h-g,axis=(1,2))/np.linalg.norm(g,axis=(1,2))
            continue
        peak = np.maximum(peak,[np.max(abs(x-y)),np.max(abs(u-v)),np.max(abs(p-q))])
        norm2 += np.sum((u-v)**2)
        denom += np.sum(v**2)
    return dict(family=case.parents[1].name,case=case.parent.name,baseline=baseline.parents[1].name,
                model=desc["stabilization"],order="".join(map(str,perm)),cells=len(cells),
                metric_min_rel=diff.min(),metric_max_rel=diff.max(),max_position_m=peak[0],
                max_velocity_m_s=peak[1],max_pressure_pa=peak[2],velocity_l2_pct=100*np.sqrt(norm2/denom),
                frame_hashes_sha256=digest.hexdigest(),baseline_hashes_sha256=prior.hexdigest())


def extract(root,out,names):
    tests,checks = [],[]
    for name in names:
        parent = root/"tbad-yz-check"/name/"case"
        for label in (*list(orders)[1:],"regular-original","regular-v0","symmetric-original","symmetric-v0"):
            path = root/("relabel-"+label)/name/"case"
            base = (root/("relabel-"+label.split("-")[0]+"-original")/name/"case"
                    if "-" in label else parent)
            tests.append(path)
            checks.append(sample(path,base,parent))
    run(tests,.8,out,with_weak=True)
    write(out/"checks.csv",checks)


if __name__=="__main__":
    cli = argparse.ArgumentParser(description=__doc__)
    cli.add_argument("root",type=Path)
    cli.add_argument("out",type=Path)
    cli.add_argument("--cases",nargs="+",default=["true_branch","reference"])
    args = cli.parse_args()
    extract(args.root.resolve(),args.out,args.cases)
