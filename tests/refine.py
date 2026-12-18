"""Step acceptance, waveform weights and end-to-end archived refinement."""
import argparse
import math
from pathlib import Path
import sys
import tempfile

sys.path.insert(0,str(Path(__file__).resolve().parents[1]/"tools"))
import refine55 as f

infer,periodic = (Path(x).resolve() for x in sys.argv[1:3])

# A failed trial cannot update the current state or the derivative point.
points = []
def analytic(step,x):
    points.append(x[0])
    return [100.] if step==1 else [x[0]+.1*x[0]**2]


trace,best = f.optimize([0.],[.6],analytic,lambda x:[[1.]],3)
assert trace[1][1] is False and abs(points[1]-.25)<1e-9
assert abs(points[2]-.125)<1e-9 and best==3 and trace[3][2]<trace[2][2]<trace[0][2]
flat,k = f.optimize([0.],[0.],lambda step,x:[1.],lambda x:[[1.]],2)
assert k==0 and not any(r[1] for r in flat[1:])
# Parseval consistency, no leakage of 15 Hz into the fitting objective.
rows = [dict(t=i/f.N,a=4+3*math.sin(2*math.pi*i/f.N)+2*math.cos(30*math.pi*i/f.N))
        for i in range(f.N)]
assert math.isclose(f.norm(f.project(rows,{"a":2})),math.sqrt((16+4.5)/4),rel_tol=1e-10)

with tempfile.TemporaryDirectory() as tmp:
    d = Path(tmp)
    a,b = [f.examples/("sparse1-"+s+".csv") for s in ("before","after")]
    sensors = f.examples/"sparse-sensors.csv"
    inv = d/"inverse"
    f.run(infer,f.graph,f.loads,a,b,sensors,inv,"--resistance","total","--wall-reference","10000",
          "--sparse","3",*f.common)
    args = argparse.Namespace(periodic=periodic,inverse=inv,before=a,after=b,sensors=sensors,
        out=d/"result",count=2,steps=2,jobs=1,archive=True)
    ranking = f.refine(args)
    assert ranking[0]["ids"]=="11+26+47" and ranking[0]["native_L2"]<.005
    assert ranking[1]["ids"]=="11+31+47" and ranking[1]["native_L2"]>.01
    data = f.read(args.out/"iterations.csv")
    assert len(data)==6 and data[0]["rank"]=="1"
    assert float(data[4]["native_L2"])<float(data[3]["native_L2"])
    table = f.read(inv/"parameters.csv")
    table[0]["rd_factor"] = "1.21"
    f.save(inv/"parameters.csv",table)
    args.out = d/"reject"
    try:
        f.refine(args)
        raise AssertionError("stale trajectories must be rejected")
    except ValueError as err:
        assert "different fitted loads" in str(err)
