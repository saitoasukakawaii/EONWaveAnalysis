"""Stream one full-precision pressure site from PWDB v0.2.0 PWs_mat.zip to eon-pwdb."""
import argparse
import hashlib
import io
from pathlib import Path
import sys
from zipfile import ZipFile

import numpy as np
from scipy.io import loadmat

from pwdb_cohort import SITES

MAT_SHA256 = "4e407e422c15c166da157dc6e12375f6c2db618805ba1806718642bf79472051"


def verify_mat(path):
    h = hashlib.sha256()
    with path.open("rb") as f:
        for chunk in iter(lambda:f.read(1<<20),b""):
            h.update(chunk)
    if h.hexdigest()!=MAT_SHA256:
        raise ValueError("expected Zenodo 3275625 PWs_mat.zip")


def load_pressure(z,site):
    d = loadmat(io.BytesIO(z.read(f"mat/PWs_{site}.mat")),simplify_cells=True)["PWs"]
    if d["fs"]!=500 or d["units"]["P"]!="mmHg" or len(d["P"])!=4374:
        raise ValueError("unexpected pressure metadata")
    p = d["P"]
    if any(v.ndim!=1 or len(v)<16 or not np.isfinite(v).all() for v in p):
        raise ValueError("invalid MAT pressure")
    return p


def write_pressure(pressures,out):
    width = max(map(len,pressures))
    out.write("Subject Number,"+",".join(f"pt{k+1}" for k in range(width))+"\n")
    for i,p in enumerate(pressures,1):
        # Repr of each Python float round-trips the input double.
        out.write(str(i)+","+",".join(map(repr,p.tolist()))+",NaN"*(width-len(p))+"\n")


if __name__=="__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("archive",type=Path)
    parser.add_argument("site",choices=SITES)
    args = parser.parse_args()
    verify_mat(args.archive)
    with ZipFile(args.archive) as z:
        write_pressure(load_pressure(z,args.site),sys.stdout)
