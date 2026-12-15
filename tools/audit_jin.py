"""Sensitivity of two 48 mm stenosis comparisons to the common sampling grid."""
import csv
import math
from pathlib import Path
import sys

import openpyxl
from jin_data import fetch

source = Path(sys.argv[1])
fetch(source,"cca")
book = openpyxl.load_workbook(source/"cca.xlsx",read_only=True,data_only=True)
out = csv.writer(sys.stdout,lineterminator="\n")
out.writerow(["case","channel","grid_hz","rms_pct"])
for name in ("Stenosis_75%_Ls48","Stenosis_80%_Ls48"):
    data = list(book[name].values)[1:]
    for model,ref,key in [(20,2,"prox_p"),(25,7,"dist_q")]:
        a = [r[ref] for r in data[:110]]
        b = [r[model] for r in data]
        if len(b)!=1100 or any(abs(row[19]-(j+1)*.001)>1e-9 for j,row in enumerate(data)) or any(
                abs(row[1]-(j+1)*.01)>1e-9 for j,row in enumerate(data[:110])):
            raise ValueError("unexpected time grid")
        for stride in (10,1):
            errors = []
            for j in range(stride-1,1100,stride):
                i,offset = divmod(j+1,10)
                # Linear interpolation of the periodic reference only.
                x = (1-offset/10)*a[i-1]+offset/10*a[i%110]
                errors.append((b[j]-x)/(x if key=="prox_p" else max(a)))
            rms = 100*math.sqrt(math.fsum(v*v for v in errors)/len(errors))
            out.writerow([name,key,1000//stride,rms])
book.close()
