"""Fetch and audit the four open data supplements to Jin & Alastruey (2021)."""
import hashlib
import json
from pathlib import Path
import sys
import time
from urllib.request import urlopen

import openpyxl

ARTICLES = {"cca":14354707, "aaa":14354713, "bifurcation":14354710, "rig":14354704}


def download(url):
    for attempt in range(3):
        try:
            with urlopen(url, timeout=90) as f:
                return f.read()
        except OSError:
            if attempt==2:
                raise
            time.sleep(2**attempt)


def fetch(folder, name, article):
    doi = f"10.6084/m9.figshare.{article}"
    meta = json.loads(download(f"https://api.figshare.com/v2/articles/{article}/versions/1"))
    files = [f for f in meta["files"] if f["name"].lower().endswith(".xlsx")]
    if len(files)!=1 or not meta["doi"].startswith(doi):
        raise ValueError(f"unexpected Figshare article {article}")
    file, = files
    path = folder/(name+".xlsx")
    data = path.read_bytes() if path.exists() else download(f"https://figshare.com/ndownloader/files/{file['id']}")
    if len(data)!=file["size"] or hashlib.md5(data).hexdigest()!=file["computed_md5"]:
        raise ValueError(f"Figshare checksum mismatch for {name}")
    path.write_bytes(data)
    book = openpyxl.load_workbook(path,read_only=True,data_only=True)
    sheets = {}
    for ws in book:
        header = list(ws.iter_rows(max_row=5,max_col=14,values_only=True))
        sheets[ws.title] = dict(rows=ws.max_row,cols=ws.max_column,header=header)
    book.close()
    info = dict(doi=doi+".v1", file_id=file["id"], original=file["name"], license=meta["license"]["name"],
                sha256=hashlib.sha256(data).hexdigest(), sheets=sheets)
    (folder/(name+".json")).write_text(json.dumps(info,indent=2,default=str)+"\n")
    print(name, info["sha256"], info["license"],len(sheets),list(sheets)[:12])
    print(str(next(iter(sheets.values())))[:1200])


if __name__=="__main__":
    dest = Path(sys.argv[1])
    dest.mkdir(parents=True,exist_ok=True)
    for label, article_id in ARTICLES.items():
        fetch(dest,label,article_id)
