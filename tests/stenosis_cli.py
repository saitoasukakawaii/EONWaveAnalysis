"""Verify signed replay and same-step inlet feedback through the public CLIs."""
import csv
import math
from pathlib import Path
import subprocess
import sys
import tempfile

heart, lesion = map(Path, sys.argv[1:])
examples = Path(__file__).resolve().parents[1]/"examples"
tree = examples/"alastruey2009"


def read(path):
    with path.open() as f:
        return list(csv.DictReader(f))


def run(*args, ok=True):
    p = subprocess.run(list(map(str,args)),capture_output=True)
    if (p.returncode==0)!=ok:
        raise RuntimeError(p.stderr)


with tempfile.TemporaryDirectory() as d:
    folder = Path(d)
    source = folder/"signals.csv"
    source.write_text("t,prox_p,mid_p,dist_p,prox_q,mid_q,dist_q\n"
                      "0,100,90,80,1e-6,1e-6,1e-6\n.1,100,100,100,0,0,0\n"
                      ".2,80,90,100,-1e-6,-1e-6,-1e-6\n")
    args = ["--stenosis",.01,.5,.004,1.52]
    run(lesion,source,folder/"bad",*args,ok=False)
    run(lesion,source,folder/"replay","--area",1e-4,*args)
    a,b,c = read(folder/"replay"/"stenosis.csv")
    assert float(a["predicted_pa"])==-float(c["predicted_pa"])>0
    assert float(b["predicted_pa"])==float(b["power_w"])==0
    assert float(a["power_w"])==float(c["power_w"])>0

    config = folder/"spec.csv"
    config.write_text("id,length_m,area_loss,mu_pa_s,kt\n1,.02,.5,.004,1.52\n")
    out = folder/"loop"
    run(heart,tree/"arteries.csv",tree/"loads.csv",examples/"aramburu2024"/"heart.csv",
        out,"--resistance","total","--beats",1,"--stride",10,"--stenoses",config)
    data = read(out/"stenoses.csv")
    states = read(out/"heart.csv")
    assert len(data)==len(states)==8570
    assert max(float(r["drop_pa"]) for r in data)>10
    assert abs(float(read(out/"beats.csv")[0]["volume_error_ml"]))<1e-5
    for row,h in zip(data,states):
        assert row["t"]==h["t"] and row["q_m3_s"]==h["qao_m3_s"]
        assert math.isclose(float(row["upstream_pa"]),float(h["pao_pa"]),abs_tol=1e-8,rel_tol=0)
        assert abs(float(row["upstream_pa"])-float(row["downstream_pa"])-float(row["drop_pa"]))<1e-8
