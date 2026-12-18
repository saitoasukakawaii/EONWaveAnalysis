"""Check W2 storage and matched source decomposition using archived or live 55-artery runs."""
import argparse
import csv
import itertools
import math
from pathlib import Path
import subprocess
import sys
import zipfile
from validate_inverse import read, save, run, examples, loads, graph

archive = examples/"source55.zip"
cases = ("grid1","grid2")
sources = ("outflow","older","previous","peripheral","cardiac","vascular")
rho, pd, dt = 1050.,10000.,.001


def files():
    for case in cases:
        for name in ("tree.csv","full.csv","beats.csv","terminal.csv","compliance.txt","arrest.csv"):
            yield case,name
        for name in ("tree.csv","full.csv","beats.csv","matched_loads.csv"):
            yield "match"+case[-1],name


def pack(root,dest):
    # Canonical line endings and timestamps. Only named simulation products.
    with zipfile.ZipFile(dest,"x",compression=zipfile.ZIP_DEFLATED) as z:
        for folder,name in files():
            source = root/folder/name
            entry = zipfile.ZipInfo(folder+"/"+name)
            z.writestr(entry,source.read_bytes().replace(b"\r\n",b"\n"),
                       compress_type=zipfile.ZIP_DEFLATED,compresslevel=7)


def unpack(root):
    with zipfile.ZipFile(archive) as z:
        for folder,name in files():
            (root/folder).mkdir(parents=True,exist_ok=True)
            (root/folder/name).write_bytes(z.read(folder+"/"+name))


def solve(root,exe):
    root.mkdir()
    q = root/"q.csv"
    with q.open("wb") as stream:
        subprocess.run([sys.executable,examples/"inflow.py"],stdout=stream,check=True)
    for case in cases:
        mesh = case[-1]
        run(exe,graph,loads,q,root/case,"14",mesh,"--history")
        run(exe,graph,loads,q,root/("match"+mesh),"1",mesh,"--matched")


def audit_storage(raw,analysis):
    # Independent pressure-domain integration using classical RK4.
    # All reference areas and wave speeds come from the original edge list.
    inlet = read(raw/"full.csv")
    p = [float(r["root_mid_p"]) for r in inlet]
    q = [float(r["root_mid_q"]) for r in inlet]
    rt = math.fsum(p)/math.fsum(q)
    vessels = read(graph)
    terms = [(float(r["area_m2"])*float(r["length_m"]),rho*float(r["c_m_s"])**2)
             for r in vessels]
    terminal_c = 0.
    forcing = [0.]*1000
    zero = [0.]*2000
    ports = {}
    for row in read(raw/"terminal.csv"):
        ports.setdefault(row["id"],[]).append(row)
    assert len(ports)==28
    for rows in ports.values():
        assert len(rows)==1000 and float(rows[0]["q"])==float(rows[0]["zero_q"])
        rp,rd,c = [float(rows[0][k]) for k in ("rp","rd","c")]
        terminal_c += c*rd/(rp+rd)
        a = c*rp*rd/(rp+rd)
        for i,r in enumerate(rows):
            forcing[i] += a*float(r["q"])
            zero[i] += a*float(r["zero_q"])
            zero[i+1000] += a*float(r["zero_next_q"])

    def compliance(x):
        return terminal_c+math.fsum(vol/k*(1.+(x-pd)/(2*k)) for vol,k in terms)
    assert math.isclose(compliance(pd),float((raw/"compliance.txt").read_text()),rel_tol=1e-12)
    records = read(analysis/"storage.csv")
    assert len(records)==2000 and not records[1000]["reservoir_pa"]
    def integrate(flows,s,field):
        x = p[0]
        error = [abs(x-float(records[0][field]))]
        for i in range(1,len(s)):
            rate = (s[i]-s[i-1])/dt
            def rhs(y,drive):
                return (drive+rate-y/rt)/compliance(y)
            lo,hi = flows[i-1],flows[i]
            k1 = rhs(x,lo)
            k2 = rhs(x+k1*dt/2,(lo+hi)/2)
            k3 = rhs(x+k2*dt/2,(lo+hi)/2)
            k4 = rhs(x+k3*dt,hi)
            x += dt*(k1+2*k2+2*k3+k4)/6
            error.append(abs(x-float(records[i][field])))
        return max(error)
    normal_err = integrate(q,forcing,"reservoir_pa")
    stop_err = integrate([0.]*2000,zero,"history_pa")
    assert normal_err<.02 and stop_err<.005,(normal_err,stop_err)
    audit = read(analysis/"history_check.csv")
    assert len(audit)==len(records)
    errors = {"exponential":[],"fixed":[],"elastic":[]}
    for r,b in zip(records,audit):
        actual = float(r["arrest_pa"])
        assert float(b["arrest_pa"])==actual and float(r["history_pa"])==float(b["w2_pa"])
        assert math.isclose(float(r["history_compliance_m3_pa"]),compliance(float(r["history_pa"])),rel_tol=1e-12)
        errors["exponential"].append(float(b["exponential_pa"])-actual)
        errors["fixed"].append(float(r["fixed_history_pa"])-actual)
        errors["elastic"].append(float(r["history_pa"])-actual)
        r["exponential_pa"] = b["exponential_pa"]
    summary = dict(ct_ref_m3_pa=compliance(pd),ct_end_m3_pa=records[-1]["history_compliance_m3_pa"],
                   rk4_normal_max_pa=normal_err,rk4_stopped_max_pa=stop_err)
    for name,values in errors.items():
        summary[name+"_rmse_pa"] = math.sqrt(math.fsum(v*v for v in values)/len(values))
    return summary,records


def audit_sources(raw,match,analysis):
    # Check every sample and every support point, including the inlet.
    a,b = read(raw/"full.csv"),read(match)
    assert len(a)==len(b)==1000
    assert all(x["root_mid_q"]==y["root_mid_q"] for x,y in zip(a,b))
    table = read(analysis/"source_summary.csv")
    tree = {s["id"]:s for s in read(raw/"tree.csv")}
    by_site = {(r["id"],r["source"]):r for r in table}
    peak_p,peak_q,peak_pp,peak_work = 0.,0.,0.,0.
    selected = []
    with (analysis/"source_waves.csv").open() as stream:
        seen = set()
        for site,group in itertools.groupby(csv.DictReader(stream),lambda row:row["id"]):
            assert site not in seen
            seen.add(site)
            rows = list(group)
            assert len(rows)==1000
            if site=="m27":
                selected = rows
            p = [float(x[site+"_mid_p"]) for x in a]
            q = [float(x[site+"_mid_q"]) for x in a]
            pc = [float(x[site+"_mid_p"])-pd for x in b]
            qc = [float(x[site+"_mid_q"]) for x in b]
            z = rho*float(tree[site]["c_m_s"])/float(tree[site]["area_m2"])
            assert abs(pc[0])<1e-7 and abs(qc[0])<1e-14
            for i,r in enumerate(rows):
                peak_p = max(peak_p,abs(math.fsum(float(r[k+"_pa"]) for k in sources)-p[i]))
                peak_q = max(peak_q,abs(math.fsum(float(r[k+"_q_m3_s"]) for k in sources)-q[i]))
                assert abs(float(r["cardiac_pa"])+float(r["vascular_pa"])-pc[i])<1e-8
                assert abs(float(r["cardiac_q_m3_s"])+float(r["vascular_q_m3_s"])-qc[i])<1e-15
                assert abs(float(r["cardiac_pa"])-z*float(r["cardiac_q_m3_s"]))<1e-8
            pp = math.fsum(float(by_site[site,k]["pulse_pa"]) for k in sources)
            work = math.fsum(float(by_site[site,k]["work_j"]) for k in sources)
            peak_pp = max(peak_pp,abs(pp-(max(p)-min(p))))
            peak_work = max(peak_work,abs(work-dt*math.fsum(x*y for x,y in zip(p,q))))
    assert len(seen)==(len(a[0])-1)//3 and len(table)==6*len(seen) and selected
    assert peak_p<1e-8 and peak_q<1e-15 and peak_pp<1e-8 and peak_work<1e-11
    return dict(stations=len(seen),max_p_pa=peak_p,max_q_m3_s=peak_q,
                max_pulse_pa=peak_pp,max_work_j=peak_work),table,selected

def analyze(wave,raw,match,dest):
    run(wave,raw/"tree.csv",raw/"full.csv",dest,"--rho","1050","--nonlinear","--bins","12",
        "--elastic-reservoir",raw/"terminal.csv","10000","0","--arrest",raw/"arrest.csv",
        "--matched",match,"10000")
    storage,decay = audit_storage(raw,dest)
    check,table,selected = audit_sources(raw,match,dest)
    return dict(**storage,**check),decay,table,selected


def validate(args):
    args.out.mkdir(parents=True)
    root = args.raw or args.out/"raw"
    if args.driver:
        solve(root,args.driver)
    elif not args.raw:
        unpack(root)
    if args.pack:
        pack(root,args.pack)
    results,summary,trace = [],[],[]
    for name in (*cases,"changed"):
        if name=="changed":
            raw = examples/"history55"
            match = raw/"matched.csv"
        else:
            raw = root/name
            matched = root/("match"+name[-1])
            match = matched/"full.csv"
            runs = read(raw/"beats.csv")
            assert len(runs)==14 and float(runs[-1]["root_change_pa"])<.2
            paired, = read(matched/"beats.csv")
            assert paired["cells"]==runs[-1]["cells"] and paired["dt_s"]==runs[-1]["dt_s"]
            assert max(float(r["max_volume_residual_m3"]) for r in runs+[paired])<1e-14
            ends = read(matched/"matched_loads.csv")
            assert len(ends)==len({r["id"] for r in ends})==28
            edges = {"d"+r["id"]:r for r in read(graph)}
            for r in ends:
                v = edges[r["id"]]
                z = rho*float(v["c_m_s"])/float(v["area_m2"])
                assert math.isclose(float(r["zc_pa_s_m3"]),z,rel_tol=1e-12)
                assert float(r["reference_pa"])==pd
        result,decay,table,selected = analyze(args.wave,raw,match,args.out/name)
        assert result["stations"]==(2 if name=="changed" else 56)
        print(name,result,flush=True)
        results.append(dict(case=name,**result))
        summary.extend(dict(case=name,**r) for r in table)
        trace.extend(dict(case=name,**r) for r in selected)
        if name=="grid2":
            save(args.out/"storage-decay.csv",decay)
    save(args.out/"storage-check.csv",results)
    save(args.out/"storage-sources.csv",summary)
    save(args.out/"storage-m27.csv",trace)


if __name__=="__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("wave",type=Path)
    parser.add_argument("out",type=Path)
    group = parser.add_mutually_exclusive_group()
    group.add_argument("--raw",type=Path,help="directory containing grid1, grid2, match1 and match2")
    group.add_argument("--driver",type=Path,help="recompute both baseline meshes and both matched runs")
    parser.add_argument("--pack",type=Path,help="also save the native baseline inputs as a new ZIP")
    validate(parser.parse_args())
