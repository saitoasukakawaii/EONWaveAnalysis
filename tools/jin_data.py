"""Fetch and audit the four open data supplements to Jin & Alastruey (2021)."""
import hashlib
import json
from pathlib import Path
import sys
import time
from urllib.request import urlopen

import openpyxl

# Identify supplements by their actual contents. The repository's titles
# do not match the workbooks attached to the versioned records.
ARTICLES = {
    "cca": (14354713, 27397405,
            "c632abf91fddaa4b9944befcf12c893536e9c6ad1a3b27aa92f6fc41408f7e51", "Stenosis_Baseline"),
    "aaa": (14354704, 27397396,
            "22778adc5e5fd15da528ac0b5d44c83eb3f7fc1ae9dae6f3c423a300636ce270", "Baseline"),
    "rig": (14354710, 27397402,
            "94dbb4a4d7e7dd1c6bdac1d8248ecd269b449739d32cad05989efc356b34bd7b", "Baseline"),
    "bifurcation": (14354707, 27397399,
            "6506d5112660dac67f34c4d819270b0b24ab6e1856b42e45647bcd2c690de316", "Baseline"),
}


def download(url):
    for attempt in range(3):
        try:
            with urlopen(url, timeout=90) as f:
                return f.read()
        except OSError:
            if attempt==2:
                raise
            time.sleep(2**attempt)


def fetch(folder, name):
    article, fid, checksum, first = ARTICLES[name]
    path = folder/(name+".xlsx")
    data = path.read_bytes() if path.exists() else download(f"https://figshare.com/ndownloader/files/{fid}")
    if hashlib.sha256(data).hexdigest()!=checksum:
        raise ValueError(f"Figshare SHA-256 mismatch for {name}")
    path.write_bytes(data)
    book = openpyxl.load_workbook(path,read_only=True,data_only=True)
    sheets = {ws.title:[ws.max_row,ws.max_column] for ws in book}
    book.close()
    if next(iter(sheets))!=first:
        raise ValueError(f"unexpected workbook for {name}")
    return dict(doi=f"10.6084/m9.figshare.{article}.v1",file_id=fid,sha256=checksum,
                authors="Weiwei Jin and Jordi Alastruey (2021)",license="CC BY 4.0",sheets=sheets)


if __name__=="__main__":
    dest = Path(sys.argv[1])
    dest.mkdir(parents=True,exist_ok=True)
    manifest = {name:fetch(dest,name) for name in ARTICLES}
    (dest/"manifest.json").write_text(json.dumps(manifest,indent=2)+"\n")
