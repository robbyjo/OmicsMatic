"""Compare full original and packaged plotsr figures after format-aware decoding."""
import argparse
from hashlib import sha256
import json
from pathlib import Path

import fitz
import numpy as np
from PIL import Image
from original_figures import cases


def raster(path):
    if path.suffix==".png":
        with Image.open(path) as image:
            return np.array(image.convert("RGB"))
    with fitz.open(path) as doc:
        if len(doc)!=1:
            raise ValueError("Expected one figure page")
        page=doc[0]
        pix=page.get_pixmap(matrix=fitz.Matrix(2,2),colorspace=fitz.csRGB,alpha=False)
        return np.frombuffer(pix.samples,dtype="uint8").reshape(pix.height,pix.width,3)


def main():
    cli=argparse.ArgumentParser(description=__doc__)
    for n in ("assets","direct","packaged","jar","out"):
        cli.add_argument("--"+n,type=Path,required=True)
    args=cli.parse_args()
    result={}
    for name,(ext,_) in cases(args.assets).items():
        d=args.direct/name
        p=args.packaged/name
        direct=json.loads((d/"result.json").read_text())
        packaged=json.loads((p/"result.json").read_text())
        if direct["status"]!="PASS" or packaged["status"]!="PASS":
            raise ValueError("Missing genuine figure "+name)
        a,b=d/("plot."+ext),p/"package"/("plot."+ext)
        x,y=raster(a),raster(b)
        if x.shape!=y.shape:raise ValueError("Different figure dimensions: "+name)
        mismatch=int(np.any(x!=y,axis=2).sum())
        if mismatch or not np.any(x!=255):raise ValueError("Nonmatching or blank original figure: "+name)
        warnings=p/"package"/"WARNINGS.md"
        renderlog=(p/"package"/"render.log").read_text(errors="replace")
        if not warnings.is_file() or not warnings.read_text().strip() or "Overlapping transcripts" not in renderlog:
            raise ValueError("Missing successful-run original GFF warning")
        result[name]=dict(format=ext,original_exit=direct["exit"],packaged_exit=packaged["exit"],width=x.shape[1],height=x.shape[0],
             pixel_count=x.shape[1]*x.shape[0],mismatched_pixels=mismatch,full_raster_equal=True,
             image_bytes_identical=a.read_bytes()==b.read_bytes(),direct_file_sha256=sha256(a.read_bytes()).hexdigest(),
             packaged_file_sha256=sha256(b.read_bytes()).hexdigest(),decoded_rgb_sha256=sha256(x.tobytes()).hexdigest(),
             original_seconds=direct["seconds"],packaged_seconds=packaged["seconds"],success_warning_present=True)
    receipt=dict(status="PASS",commit="ce7641710f2f76ee6c09e1502a796a17b583f06f",jar_sha256=sha256(args.jar.read_bytes()).hexdigest(),
        cases=result,rendering="Original PDF/SVG vector output rasterized at 144 dpi using PyMuPDF 1.24.14; original PNG compared at its complete native resolution.",
        style="Only the six explicit Arial tags in the marker/track manifests were changed to the installed DejaVu Sans for these Linux controls. All scientific data and other plot settings match the released examples.")
    with args.out.open("x") as out:json.dump(receipt,out,indent=2);out.write("\n")


if __name__=="__main__":
    main()
