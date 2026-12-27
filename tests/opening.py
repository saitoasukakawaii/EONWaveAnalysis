"""Run both ledger implementations, including raw-only and malformed histories."""
import math
import subprocess
import sys
import tempfile
from pathlib import Path

root = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(root/"tools"))
from ale_ledger import calculate, prefixes, read, write
from audit_ale_power import audit


def run(path, *options, ok=True, period=".8"):
    target = folder/str(len(list(folder.iterdir())))
    cmd = [sys.argv[1], "--opening-ledger", str(path), str(target), "--period", period, *map(str,options)]
    process = subprocess.run(cmd, capture_output=True, text=True)
    if ok:
        if process.returncode:
            raise RuntimeError(process.stderr)
        report = (target/"report.md").read_text(encoding="utf-8")
        histories = read(target/"openings.csv")
        unresolved = sum(r["direction"]=="unresolved" for r in histories)
        assert f"{unresolved} unresolved on their own grid" in report
        assert all(f"({p.name})" in report for p in target.glob("*.csv"))
        for r in histories:
            assert f"| `{r['family']}` | `{r['case']}` | `{r['opening']}` |" in report
        assert len(read(target/"opening_steps.csv")) == len(read(path))
        before = (target/"openings.csv").read_bytes()
        assert subprocess.run(cmd, capture_output=True).returncode != 0
        assert (target/"openings.csv").read_bytes() == before
        if "--compare-families" in options:
            return read(target/"opening_envelope.csv")
        if "--cuts" in options:
            return read(target/"opening_power.csv"),read(target/"opening_spectrum.csv")
        return read(target/"openings.csv")
    assert process.returncode > 0 and not target.exists(), (cmd, process.stderr)


def history(name, flows, exits=None, volume=None, wall=None):
    # Volumes are specified in nL. The moving wall sweeps dV. Its end
    # velocity may be different from the mean velocity over the step.
    rows = []
    v = 256
    phase = 0.
    for j,dt in enumerate((.1,.2,.5)):
        phase += dt
        e = flows[j]
        x = exits[j] if exits else e
        b = volume[j] if volume else v
        w = wall[j] if wall else b-v
        row = dict(family="synthetic", case=name, opening="one", cells=6, step=21+j, phase_s=phase,
                   dt_s=dt, entry_interior=1, exit_interior=1, volume_before_m3=v*1.e-12,
                   volume_after_m3=b*1.e-12, div_m3=(-e+x+w)*1.e-12)
        for side,fields in (("entry",(e,0,0)), ("exit",(x,0,0)), ("wall",(w,w,b-v))):
            for key,val in zip(("spatial","mesh_end","swept"),fields):
                row[side+"_"+key+"_m3"] = val*1.e-12
        rows.append(row)
        v = b
    return rows


def check(value, target):
    assert math.isclose(float(value),target*1.e-12,abs_tol=1.e-24), (value,target)


with tempfile.TemporaryDirectory() as tmp:
    folder = Path(tmp)
    for prefix in prefixes:
        name = prefix+"steps"
        path = root/"examples"/"ale"/(name+".csv")
        cuts = path.with_name(name.replace("steps","cuts")+".csv")
        station = path.with_name(name.replace("steps","pressure")+".csv")
        work,bins = run(path,"--cuts",cuts)
        def key(r):
            return r["family"], r["case"], r["opening"]
        expected_work = {key(r): r for r in audit(read(path),read(cuts),read(station))}
        assert len(expected_work)==len(work)
        for record in work:
            ref = expected_work[key(record)]
            for col in ("entry_uniform","exit_uniform","dc","ac","uniform","nonuniform","total"):
                assert abs(float(record[col+"_w"])*1.e9-ref[col+"_nw"])<2.e-11
            assert abs(float(record["mean_drop_pa"])-ref["aperture_mean_pa"])<1.e-12
            assert abs(float(record["rms_drop_pa"])-ref["aperture_rms_pa"])<1.e-12
            assert abs(float(record["spectral_error_w"]))<1.e-20
            block = [v for v in bins if key(v)==key(record)]
            assert len(block)==int(record["bins"])==ref["steps"]//2+1
            assert abs(math.fsum(float(v["in_phase_w"]) for v in block[1:])-float(record["ac_w"]))<1.e-20
        for rel in (0., .01):
            rows = run(path, "--net-rtol", rel)
            expected = {key(r): r for r in calculate(read(path), relative=rel)}
            assert len(rows) == len(expected)
            for r in rows:
                target = expected[key(r)]
                assert target["direction"] == r["direction"]
                for k in r.keys() & target.keys():
                    if k.endswith("_m3") or k == "critical_rtol":
                        if target[k] == "":
                            assert not r[k]
                        else:
                            tol = 1.e-21 if k.endswith("_m3") else 1.e-12
                            assert math.isclose(float(r[k]),target[k],rel_tol=1.e-12,abs_tol=tol), (k,r[k],target[k])
    a = history("F",(20,-15,5))
    b = history("R",(-20,15,-5))
    c = history("still",(0,0,0))
    d = history("moving",(20,-15,5),(18,-11,3),(258,254,256),(3,-5,2))
    e = history("split",(20,-15,5),(21,-17,6))
    f = history("opposite",(20,-15,5),(-10,-10,5))
    g = [dict(r,case="rim",exit_interior=0) for r in a]
    path = folder/"test.csv"
    write(path,[r for block in zip(g,f,e,d,c,b,a) for r in block])
    rows = {r["case"]: r for r in run(path, "--net-atol", 0)}
    assert rows["F"]["direction"] == "forward" and rows["R"]["direction"] == "reverse"
    assert rows["opposite"]["reason"] == "opposite_faces"
    assert rows["rim"]["reason"] == "rim_only" and not rows["rim"]["critical_rtol"]
    assert rows["still"]["direction"] == "unresolved" and not rows["still"]["critical_rtol"]
    for k,v in dict(entry_forward=25,entry_reverse=15,gross=40,entry_net=10).items():
        check(rows["F"][k+"_m3"], v)
    for k,v in dict(abs_div=2,abs_geometry=2,abs_defect=0,wall=0,change=0,exit_net=10).items():
        check(rows["moving"][k+"_m3"], v)
    for k,v in dict(abs_defect=4,signed_defect=0,split_entry_low=8,split_entry_high=12,
                    split_exit_low=8,split_exit_high=12).items():
        check(rows["split"][k+"_m3"], v)
    for rel,sign in ((rows["F"]["critical_rtol"], "unresolved"), (.249, "forward"), (.251, "unresolved")):
        changed = {r["case"]: r for r in run(path,"--net-atol",0,"--net-rtol",rel)}
        assert changed["F"]["direction"] == sign
    for options in (("--net-rtol","nan"),("--net-rtol",1.1),("--net-atol",-1),("--period",".8"),("--bad",.1)):
        run(path,*options,ok=False)
    run(path,ok=False,period="1.6")
    run(path,"--compare-families",ok=False)
    run(path,"--fit-law",ok=False)
    for j,(second,reason) in enumerate(((a,"consistent"),(b,"changed_direction"),(g,"unresolved_member"),
                                        (c,"unresolved_member"))):
        path = folder/f"group-{j}.csv"
        write(path,a+[dict(r,case="F",family="second") for r in second])
        item, = run(path,"--compare-families")
        assert item["reason"]==reason and item["families"]=="2" and not item["maximum_drift_m3"]
        assert item["direction"]==("forward" if j==0 else "unresolved")
        if j==3:
            assert not item["min_margin_fraction"]
    path = folder/"drift.csv"
    write(path,[dict(r,family=key,entry_last_change_m3_s=x,exit_last_change_m3_s=0.)
                for key,x in (("slow",1.e-13),("fast",2.e-11)) for r in a])
    item, = run(path,"--compare-families")
    assert item["reason"]=="beat_drift" and item["direction"]=="unresolved"
    check(item["maximum_drift_m3"],16.)
    path = root/"examples"/"ale"/"extra-steps.csv"
    cuts = path.with_name("extra-cuts.csv")
    group = run(path,"--compare-families","--cuts",cuts,"--fit-law")
    assert len(group)==8 and [r["opening"] for r in group if r["direction"]=="unresolved"]==["distal"]
    r, = [v for v in group if v["case"]=="true_branch" and v["opening"]=="distal"]
    assert math.isclose(float(r["min_margin_fraction"]),-.070115584812,rel_tol=1.e-9)
    assert math.isclose(float(r["maximum_drift_m3"]),4.51202164e-11,rel_tol=1.e-9)
    file = folder/"misaligned-centers.csv"
    rows = read(cuts)
    write(file,[dict(rows[0],entry_ref_z_m=.032),*rows[1:]])
    run(path,"--cuts",file,"--compare-families",ok=False)
    file = folder/"misaligned-x.csv"
    write(file,[dict(r,exit_ref_x_m=.03 if j else .031) for j,r in enumerate(rows)])
    run(path,"--cuts",file,"--compare-families",ok=False)
    for key,number in (("pressure_error_pa",1.e-9),("area_error_m2",1.e-15),("area_error_m2",-1.e-19)):
        file = folder/f"{key}-{number}.csv"
        write(file,[dict(rows[0],**{key:number}),*rows[1:]])
        run(path,"--cuts",file,ok=False)
    for j,(name,x) in enumerate(dict(cells=20,step=24,case="a!",family="",entry_interior=-1,
                                     phase_s=.1,dt_s=0,volume_before_m3=1.e-9,div_m3=1.e-10,
                                     wall_swept_m3=1.e-8,exit_spatial_m3="nan").items()):
        path = folder/f"invalid-{j}.csv"
        write(path,[a[0],dict(a[1],**{name:x}),a[2]])
        run(path,ok=False)
    raw = read(root/"examples"/"ale"/"steps.csv")[:20]
    for name in ("entry_m3","geometry_m3","residual_m3","divergence_error_m3","section_error_m3",
                 "wall_max_relative_m_s","exit_max_relative_m_s"):
        path = folder/(name+".csv")
        write(path,[dict(raw[0],**{name:-1}),*raw[1:]])
        run(path,ok=False)

    # A nonuniform interval series supports time averages only. A missing
    # spatial moment is unknown, even under a constant pressure offset.
    path = folder/"cycle.csv"
    write(path,a)
    pressures = [dict(family=r["family"],case=r["case"],opening=r["opening"],step=r["step"],
                      phase_s=r["phase_s"],entry_pa=100.+p,exit_pa=100.) for r,p in zip(a,(1.,6.,-2.))]
    file = folder/"moments.csv"
    write(file,pressures)
    work,bins = run(path,"--cuts",file)
    row = work[0]
    assert not bins and not row["spectral_error_w"] and not row["nonuniform_w"] and not row["total_w"]
    check(row["uniform_w"],-100.)
    check(row["dc_w"],4.6875)
    check(row["ac_w"],-104.6875)
    for j,broken in enumerate((pressures[::-1],pressures[:-1],pressures*2,
                              [dict(r,entry_nonuniform_w=0.) for r in pressures],
                              [dict(pressures[0],step=25),*pressures[1:]],
                              [dict(pressures[0],phase_s=.2),*pressures[1:]],
                              [dict(pressures[0],entry_pa="inf"),*pressures[1:]])):
        file = folder/f"bad-power-{j}.csv"
        write(file,broken)
        run(path,"--cuts",file,ok=False)

    # Odd and even lengths and all transform paths. The first input is
    # the end of the first step, not t=0. Check phases as well as power.
    for n in (7,10,64,257,514):
        series,pressures = [],[]
        for j in range(1,n+1):
            phase = 2*math.pi*j/n
            c,s = math.cos(phase),math.sin(phase)
            alternate = 0 if n%2 else (-1)**j
            dp,q = 3+6*c+8*s+4*alternate,1.e-6*(-2+5*c+2*s-alternate)
            series.append(dict(a[0],step=j,dt_s=.8/n,phase_s=.8*j/n,
                               entry_spatial_m3=q*.8/n,exit_spatial_m3=q*.8/n))
            pressures.append(dict(family="synthetic",case="F",opening="one",step=j,phase_s=.8*j/n,
                                  entry_pa=1024.+dp,exit_pa=1024.,entry_nonuniform_w=-2.e-6,exit_nonuniform_w=3.e-6))
        path,file = folder/f"uniform-{n}.csv",folder/f"cuts-{n}.csv"
        write(path,series)
        write(file,pressures)
        work,bins = run(path,"--cuts",file)
        assert len(bins)==n//2+1
        for k,value in dict(dp_re_pa=3.,dp_im_pa=-4.,q_re_m3_s=2.5e-6,q_im_m3_s=-1.e-6,
                            in_phase_w=23.e-6,quadrature_w=-14.e-6,hz=1.25).items():
            assert math.isclose(float(bins[1][k]),value,rel_tol=1.e-12), (n,k,bins[1])
        if not n%2:
            assert abs(float(bins[-1]["in_phase_w"])+4.e-6)<1.e-18
            assert float(bins[-1]["quadrature_w"])==0.
        for k,value in dict(dc=-6,ac=23-4*alternate,uniform=17-4*alternate,
                            nonuniform=-5,total=12-4*alternate).items():
            assert abs(1.e6*float(work[0][k+"_w"])-value)<1.e-11
