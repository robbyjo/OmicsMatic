"""Read the rendered P201 Figure 2C colours against the adjacent published scale."""
import argparse
import hashlib
import json
from pathlib import Path
import pymupdf

def main():
    ap=argparse.ArgumentParser(description=__doc__)
    ap.add_argument("pdf",type=Path)
    ap.add_argument("output",type=Path)
    a=ap.parse_args()
    source_sha=hashlib.sha256(a.pdf.read_bytes()).hexdigest()
    if source_sha!="6064e54c1fde3c4c02e0f47a9ac5ac5f09d4dc2cc98bb0e7bc31cdf8b6fd7ea3" or pymupdf.VersionBind!="1.26.1":
        raise ValueError("Use the verified author PDF and PyMuPDF 1.26.1")
    g=pymupdf.open(a.pdf)[7].get_pixmap(matrix=pymupdf.Matrix(5,5),clip=pymupdf.Rect(142,114,235,196),alpha=False)
    names=["BLUEPRINT","GTEx","Indonesia"]
    xs=[105,198,291]
    ys=[82,161,240]
    box=[]
    for i in range(3):
        for j in range(i+1,3):
            rgb=g.pixel(xs[i],ys[j])
            if rgb!=g.pixel(xs[j],ys[i]): raise ValueError("Unexpected asymmetric colour")
            distances={y:sum((u-v)**2 for u,v in zip(rgb,g.pixel(350,y))) for y in range(95,228)}
            distance=min(distances.values())
            best=[y for y,err in distances.items() if err==distance]
            y=sum(best)/len(best)
            # Printed tick centres in this fivefold raster are at 97.5, 140, 182.5 and 225 px.
            value=1-(y-97.5)*.3/127.5
            box.append({"cohorts":[names[i],names[j]],"rgb":rgb,"nearest_scale_pixels":best,"squared_RGB_error":distance,"approximate_display_value":round(value,2),"display_precision":0.01})
    result={"source_sha256":source_sha,"page":8,"panel":"Figure 2C","clip_points":[142,114,235,196],"scale":5,"matrix_centres_px":{"x":xs,"y":ys},
            "colour_bar_x":350,"tick_calibration_px":{"1.0":97.5,"0.9":140,"0.8":182.5,"0.7":225},"pairs":box,
            "scope":"Digitized display values only. Graphic colour quantization and endpoint clipping limit precision; no fitted mashr output was supplied."}
    a.output.write_text(json.dumps(result,indent=2)+"\n")
if __name__=="__main__":
    main()
