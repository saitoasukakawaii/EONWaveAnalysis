"""Offline PDDL fixtures. Pass --scipy for a second filtering and derivative oracle."""
import csv
import io
import math
from pathlib import Path
import subprocess
import sys

exe = Path(sys.argv[1]).resolve()
root = Path(__file__).resolve().parents[1]/"examples"/"pwdb"
with (root/"cases.csv").open() as f:
    cases = list(csv.DictReader(f))
with (root/"PWs_fixture_P.csv").open() as f:
    header,*rows = csv.reader(f)
assert len(rows)==len(cases)==90
samples = []
for row,case in zip(rows,cases):
    assert row[0]==case["id"]
    samples.append(list(map(float,row[1:int(case["n"])+1])))
assert all({int(r["age"]) for r in cases if r["site"]==site}==set(range(25,76,10))
           for site in {r["site"] for r in cases})


def run(pulses,*args,error=False):
    size = max(map(len,pulses))
    f = io.StringIO()
    writer = csv.writer(f)
    writer.writerow(header[:size+1])
    for i,p in enumerate(pulses,1):
        writer.writerow([i,*p,*["NaN"]*(size-len(p))])
    proc = subprocess.run([exe,*args],input=f.getvalue(),capture_output=True,text=True)
    if error:
        assert proc.returncode!=0 and "eon-pwdb:" in proc.stderr
        return
    assert proc.returncode==0,proc.stderr
    answer = list(csv.DictReader(io.StringIO(proc.stdout)))
    assert len(answer)==len(pulses)
    return answer


def near(x,y):
    assert math.isclose(float(x),y,abs_tol=1.e-10,rel_tol=1.e-11),(x,y)


def index(row,k):
    t = float(row["a3_"+k+"_s"])
    j = round(t*500)
    near(j,t*500)
    assert 0<=j<int(row["n"])
    return j


def oracle(p,row):
    import numpy as np
    from scipy.signal import firwin, kaiserord, savgol_filter
    from scipy.ndimage import convolve1d
    x = (np.array(p)-min(p))/(max(p)-min(p))
    if row["a3_filter"]=="kaiser2":
        taps,beta = kaiserord(40,5/250)
        h = firwin(taps,17.5,window=("kaiser",beta),fs=500)
        for _ in range(2):
            x = convolve1d(x,h,mode="wrap")
    elif row["a3_filter"]=="butterworth4":
        f = np.fft.rfftfreq(len(p),.002)
        z = np.fft.rfft(x)/np.sqrt(1+(f/float(row["a3_cutoff_hz"]))**8)
        if len(p)%2==0:
            z[-1] = 0
        x = np.fft.irfft(z,n=len(p))
    d1 = savgol_filter(x,5,2,deriv=1,mode="wrap")
    d2 = savgol_filter(d1,5,2,deriv=1,mode="wrap")
    d3 = savgol_filter(d2,5,2,deriv=1,mode="wrap")
    d4 = savgol_filter(d3,9,2,deriv=1,mode="wrap")
    near(x[index(row,"origin")],x.min())
    near(x[index(row,"peak")],x.max())
    near(d1[index(row,"ms")],d1.max())
    for key,sign in (("a",1),("b",-1),("e",1)):
        if row["a3_"+key+"_s"]:
            j = index(row,key)
            assert sign*(d2[j]-d2[j-1])>0
            assert sign*(d2[j]-d2[(j+1)%len(x)])>=-1.e-12
    if row["a3_p1_method"]:
        j = index(row,"p1in")
        y = {"d1":d1,"last_d1":d1,"d3":d3,"d4":d4,"last_d4":d4}[row["a3_p1_method"]]
        assert y[j]<y[j-1] and y[j]<=y[(j+1)%len(y)]+1.e-12


base = run(samples,"--shoulder-ms","32")
assert all("a3_status" not in r for r in base)
shifts = [(17*i+23)%len(p) for i,p in enumerate(samples)]
rotated = [p[k:]+p[:k] for p,k in zip(samples,shifts)]
for args,expected,label,fc in [(("--a3",),85,"raw",None),(("--a3-d4",),85,"raw",None),
                               (("--a3-d4-index",),85,"raw",None),(("--a3-archive",),85,"raw",None),
                               (("--a3-kaiser",),79,"kaiser2",16.20006999926327),
                               *( (("--a3-butterworth",str(f)),c,"butterworth4",f)
                                  for f,c in ((12,75),(16.75,82),(22,83)) )]:
    orig = run(samples,*args,"--shoulder-ms","32")
    after = run(rotated,*args)
    assert sum(r["a3_status"]=="resolved" for r in orig)==expected
    for b,row,shifted,p,k in zip(base,orig,after,samples,shifts):
        assert all(row[key]==val for key,val in b.items())
        assert row["a3_filter"]==label
        if fc is None:
            assert not row["a3_cutoff_hz"]
        else:
            near(row["a3_cutoff_hz"],fc)
        for key,val in row.items():
            if key.startswith("a3_"):
                if key.endswith("_s") and val:
                    near(math.remainder(float(shifted[key])-float(val)+k/500,len(p)/500),0)
                else:
                    assert val==shifted[key],(key,val,shifted[key])
        if row["a3_status"]=="resolved":
            first,second = index(row,"p1in"),index(row,"p2pk")
            onset = index(row,"origin")
            assert (first-onset)%len(p)<(second-onset)%len(p)
            ap = p[second]-p[first]
            near(row["a3_ap_mmhg"],ap)
            near(row["a3_aix_ratio"],ap/(max(p)-min(p)))
        else:
            assert not any(row["a3_"+k] for k in ("ap_mmhg","aix_ratio","p1pk_s","p2pk_s"))
        if "--scipy" in sys.argv:
            oracle(p,row)
    if args==("--a3",):
        r = orig[0]
        assert [index(r,k) for k in ("ms","a","b","p1in","p1pk","p2pk")]==[4,1,7,61,58,115]
        near(r["a3_ap_mmhg"],1.625)
        assert {int(r["subject"]):r["a3_status"] for r in orig if r["a3_status"]!="resolved"}=={
            7:"no_e",39:"no_c",40:"pair_order",84:"no_b",89:"no_c"}
        # Carotid 455: the exported AP and the two stored pressure values
        # have opposite signs. Keep the original sample clock in the output.
        c = cases[31]
        assert c["site"]=="Carotid" and c["subject"]=="455"
        near(float(c["P2pk_V"])-float(c["P1in_V"]),-13.45)
        near(c["AP"],6.7924)
        assert index(orig[31],"origin")==465
        near(orig[31]["a3_ap_mmhg"],5.28)
    if args==("--a3-d4",):
        assert index(orig[35],"p1in")==68 and orig[35]["a3_p1_fallback"]=="d4"
    if args==("--a3-d4-index",):
        assert index(orig[35],"p1in")==50 and orig[35]["a3_p1_fallback"]=="d4_index"

with (root/"PWs_precise_P.csv").open() as f:
    _,*full = csv.reader(f)
assert len(full)==len(samples)
precise = [list(map(float,r[1:len(p)+1])) for p,r in zip(samples,full)]
mat = run(precise,"--a3-d4-index")
for case,p,v,r in zip(cases,samples,precise,mat):
    assert max(abs(a-b) for a,b in zip(p,v))<=.005
    if case["AP"] not in ("","NaN","nan"):
        k = v.index(min(v))
        raw = lambda name:v[(round(500*float(case[name+"_T"]))+k)%len(v)]
        assert abs(raw("P2pk")-raw("P1in")-float(case["AP"]))<=.0005
    if "--scipy" in sys.argv:
        oracle(v,r)
near(mat[31]["a3_ap_mmhg"],6.7924090507325916)
near(mat[0]["a3_ap_mmhg"],1.6433129806347386)
assert index(mat[17],"p1in")==69 and mat[17]["a3_p1_method"]=="d4"
archived = run(precise,"--a3-archive")
for j,k in ((84,48),(85,49)):
    assert mat[j]["a3_status"]=="no_p1in"
    assert archived[j]["a3_p1_method"]=="last_d4" and index(archived[j],"p1in")==k
    assert abs(float(archived[j]["a3_ap_mmhg"])-float(cases[j]["AP"]))<.0005
    if "--scipy" in sys.argv:
        oracle(precise[j],archived[j])
# Keep the known sign disagreement and inverted reference order observable.
assert float(archived[86]["a3_ap_mmhg"])<0<float(cases[86]["AP"])
assert archived[88]["a3_status"]=="pair_order" and not archived[88]["a3_aix_ratio"]

# Replay is allowed only for the full precision pressure in original
# order. Reference indices refer to the first minimum, unlike the CSV.
replay = run(precise,"--a3-replay")
for x,r,s,case in zip(precise,replay,archived,cases):
    for k in list(s)[:list(s).index("a3_status")]:
        assert r[k]==s[k]  # ordinary estimator never sees repaired Pa
    assert r["a3_filter"]=="history" and r["a3_p1_fallback"]=="archive"
    if case["AP"] in ("","nan","NaN"):
        assert r["a3_status"] in ("no_b","no_c","no_dia")
        assert not r["a3_ap_mmhg"] and not r["a3_aix_ratio"] and not r["replay_order"]
        continue
    assert r["a3_status"] in ("resolved","archive_only")
    assert (r["a3_status"]=="resolved")==(r["replay_order"]=="ordered")
    origin = x.index(min(x))
    assert index(r,"origin")==origin
    for k,ref in (("ms","Pms"),("peak","Psys"),("p1in","P1in"),("p2in","P2in"),
                  ("p1pk","P1pk"),("p2pk","P2pk")):
        assert (index(r,k)-origin)%len(x)==round(500*float(case[ref+"_T"]))
    assert abs(float(r["a3_ap_mmhg"])-float(case["AP"]))<=.0005
    near(r["a3_aix_ratio"],float(r["a3_ap_mmhg"])/(max(x)-min(x)))
    assert r["replay_dia_s"] and r["replay_f_s"]
assert [r["replay_order"] for r in replay if r["a3_status"]=="archive_only"]==["early_e","pair_order"]
assert index(replay[86],"p1in")==30 and index(replay[86],"p2pk")==77
assert float(replay[86]["a3_aix_ratio"])>0 and int(replay[86]["replay_changed_samples"])>0
assert [j for j,r in enumerate(replay, 1) if r["replay_change"]=="landmark"]==[28,55,87,88]
assert replay[86]["grid_p1_method"]=="d4" and replay[86]["a3_p1_method"]=="d1"
near(replay[86]["grid_p1in_s"],.142)
near(replay[86]["grid_p2pk_s"],.294)
near(replay[86]["grid_delta_aix_ratio"],-.7193622127798622)
with (root/"replay-boundaries.csv").open() as f:
    _,*edges=csv.reader(f)
boundaries = [[float(t) for t in row[1:] if t!="NaN"] for row in edges]
edge = run(boundaries,"--a3-replay")
assert [(r["a3_status"], r["grid_status"], r["replay_change"]) for r in edge]==[
    ("no_dia","no_dia","missing"),("resolved","no_dia","availability"),
    ("resolved","no_b","availability"),("resolved","resolved","same"),
    ("resolved","resolved","same")]
assert all(not r["grid_delta_aix_ratio"] for r in edge[:3])
ordinary = run(boundaries[-1:],"--a3-archive")[0]
assert int(edge[4]["replay_minima"])==2 and index(edge[4],"origin")==0
assert index(ordinary,"origin")==392 and index(ordinary,"p1in")==51
assert index(edge[4],"p1in")==89 and ordinary["a3_p1_method"]=="d4" and edge[4]["a3_p1_method"]=="d1"
if "--scipy" in sys.argv:
    sys.path.insert(0,str(root.parents[1]/"tools"))
    from pwdb_history import reconstruct
    from pwdb_extrema import numerators, select, slope, NAMES
    from validate_pwdb_replay import check_grid
    for x,v in zip(precise+boundaries,replay+edge):
        h=reconstruct(x)
        check_grid(v,h)
        selection=select(h.pressure_pa)
        if v["a3_aix_ratio"]:
            assert selection.indices==tuple((index(v,k)-selection.origin)%len(x) for k in NAMES)
        else:
            assert selection.status==v["a3_status"]
    h=reconstruct(precise[86])
    a,b=slope(h.pressure_pa),slope(numerators(h))
    assert a[29]>a[30] and b[29]==b[30]
    assert select(reconstruct(boundaries[3]).pressure_pa,close=False).status=="no_dia"
run(samples[:1],"--a3-replay",error=True)
run([precise[0][1:]+precise[0][:1]],"--a3-replay",error=True)
perturbed = precise[0].copy()
perturbed[100] = math.nextafter(perturbed[100],math.inf)
run([perturbed],"--a3-replay",error=True)
run(precise[:1],"--a3-replay","--a3-archive",error=True)

for args in (("--a3","--a3"),("--a3","--a3-kaiser"),("--a3-butterworth","16","--a3"),
             ("--a3-d4","--a3-d4-index"),("--a3-d4-index","--a3"),
             ("--a3-archive","--a3-archive"),
             ("--a3-kaiser","--a3-butterworth","12"),("--a3-butterworth",),
             *(("--a3-butterworth",v) for v in ("0","250","nan","-1","inf","bad"))):
    run(samples[:1],*args,error=True)
bad = run([[90.]*128,[80.,100.]*64,list(range(80)),list(range(128,0,-1))],"--a3")
assert [r["a3_status"] for r in bad[:3]]==["flat","repeated_cycle","short_cycle"]
assert all(not r["a3_ap_mmhg"] for r in bad)
