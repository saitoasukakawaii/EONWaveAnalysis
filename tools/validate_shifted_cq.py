"""Check modified CQ on a 55-segment tree using existing delay and independent periodic references."""
from pathlib import Path
import subprocess
import sys
from tempfile import TemporaryDirectory

from validate_dispersive import error, examples, phasor, rows, sine_drive, write

source = examples/"alastruey2009"
graph, loads = source/"arteries.csv",source/"loads.csv"
settings = ["--resistance","total","--rho","1050"]
modes = {"standard": [], "shifted": ["--shifted-cq"]}


def simulate(cmd):
    subprocess.run(cmd,check=True,stdout=subprocess.DEVNULL)


def pulse(exe):
    for site,edge,at,fields in (("root","1","0",["pb_pa"]),("probe","27",".5",["p_pa","q_m3_s"])):
        reference = list(rows(examples.parent/"validation"/f"rcr-{site}.csv"))
        for name,option in modes.items():
            for steps in (1,2,4):
                with TemporaryDirectory() as folder:
                    out = Path(folder)/"run"
                    simulate([exe,graph,"1",edge,at,".5",out,"--inflow",source/"pulse40ms.csv",
                              "--loads",loads,*settings,"--substeps",str(steps),*option])
                    signals = list(rows(out/"peripheral.csv"))
                if len(signals)!=len(reference) or any(abs(float(r["t"])-float(s["t"]))>1.e-12
                                                        for r,s in zip(signals,reference)):
                    raise ValueError("unexpected 55-segment clock")
                for field in fields:
                    def series(table,prefix):
                        return [float(row[prefix+field]) for row in table]
                    y = series(signals,"peripheral_")
                    yield dict(site=site,field=field,cq=name,substeps=steps,
                               vs_delay_pct=100*error(y,series(reference,"peripheral_")),
                               vs_native_pct=100*error(y,series(reference,"native2_")))


def harmonic(exe,periodic,temp):
    drive,sites = temp/"beat.csv",temp/"sites.csv"
    sites.write_text("id\n27\n")
    for n in (500,1000,2000):
        sine_drive(drive,n)
        for model in ("9","womersley"):
            opts = [*settings,"--profile",model,"--mu",".004"]
            steady = temp/f"steady-{model}-{n}"
            simulate([periodic,graph,loads,drive,steady,"--bins","20","--sites",sites,*opts])
            ref = list(rows(steady/"full.csv"))
            for name,option in modes.items():
                with TemporaryDirectory() as folder:
                    out = Path(folder)/"run"
                    simulate([exe,graph,"1","27",".5","18",out,"--inflow",drive,"--loads",loads,
                              *opts,*option,"--beats","18"])
                    signals = list(rows(out/"response.csv"))
                if len(ref)!=n or len(signals)!=18*n:
                    raise ValueError("unexpected number of samples")
                for key in ("p_pa","q_m3_s"):
                    target = [float(row["m27_mid_"+key[0]]) for row in ref]
                    values = [float(row[key]) for row in signals]
                    y = values[-n:]
                    def high(z):
                        return [phasor(z,k) for k in range(11,21)]
                    yield dict(profile=model,hz=n,field=key,cq=name,vs_periodic_pct=100*error(y,target),
                               high_11_20_pct=100*error(high(y),high(target)),
                               vs_previous_pct=100*error(y,values[-2*n:-n]))


if __name__ == "__main__":
    exe,periodic,dest = (Path(p).resolve() for p in sys.argv[1:])
    dest.mkdir(parents=True)
    direct = list(pulse(exe))
    write(dest/"pulse.csv",direct)
    with TemporaryDirectory() as folder:
        repeated = list(harmonic(exe,periodic,Path(folder)))
    write(dest/"harmonic.csv",repeated)
    print(f"Compared {len(direct)} peripheral signals and {len(repeated)} final beats")
