"""Locate plotted traces and calibration ticks in the author's PDF (no PDF redistribution)."""
import hashlib
import sys
from pathlib import Path

import pymupdf

pdf = Path(sys.argv[1])
print("paper_sha256", hashlib.sha256(pdf.read_bytes()).hexdigest())
with pymupdf.open(pdf) as doc:
    for index in [2, 9]:
        page = doc[index]
        print("page", index+1, page.rect)
        for j, d in enumerate(page.get_drawings()):
            if len(d["items"]) > 12 and d["rect"].width > 35:
                pts = [v for item in d["items"] for v in item[1:] if isinstance(v, pymupdf.Point)]
                print("trace", index+1, j, len(pts), tuple(round(v, 2) for v in d["rect"]),
                      d["color"], d["dashes"], d["items"][:1])
        for block in page.get_images():
            print("raster", block[:4], page.get_image_rects(block[0]))
        for x0,y0,x1,y1,word,*_ in page.get_text("words"):
            if (index==2 and x0>page.rect.width*.5 and y0<page.rect.height*.5 or
                index==9 and y0>page.rect.height*.57) and word.replace(".", "").isnumeric():
                print("tick", index+1, word, round((x0+x1)/2,2), round((y0+y1)/2,2))
