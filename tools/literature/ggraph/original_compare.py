"""Compare complete R layer tables and actual rasterized figures from literal and packaged calls."""
import argparse
import csv
import hashlib
import json
import subprocess
from pathlib import Path

import pymupdf


CASES = (("linear_arc", "p032-fig3","linear","png"),
         ("linear_arc_assay","p032-fig4","linear","pdf"),
         ("fr_links","p100-fig4d","fr","svg"),
         ("manual_links","p100-fig4d","manual","png"),
         ("manual_arcs","p032-fig4","manual","svg"),
         ("basic_linear_arcs","arc","linear","svg"),
         ("basic_fr_links","link","fr","png"),
         ("basic_manual_links","link","manual","pdf"))


def sha(path):
    with path.open("rb") as handle:
        return hashlib.file_digest(handle,"sha256").hexdigest()


def run(args, logfile):
    with logfile.open("w") as out:
        completed = subprocess.run(list(map(str,args)),stderr=subprocess.STDOUT,stdout=out)
    if completed.returncode:
        raise RuntimeError(f"Exit {completed.returncode} in {logfile}: {logfile.read_text()[-350:]}")


def compare_tables(left,right):
    with left.open() as a, right.open() as b:
        x,y = csv.reader(a,delimiter="\t"),csv.reader(b,delimiter="\t")
        headers = next(x)
        if headers != next(y):
            raise ValueError(f"Unequal headers in {left.name}")
        rows = cells = 0
        for aa,bb in zip(x,y,strict=True):
            if aa != bb or len(aa)!=len(headers):
                raise ValueError(f"Different fields in row {rows+1} of {left.name}")
            rows += 1
            cells += len(aa)
    return {"rows":rows,"columns":headers,"cells":cells,"equal":True,"bytes_equal":sha(left)==sha(right)}


def pixels(path):
    if path.suffix == ".png":
        pix = pymupdf.Pixmap(str(path))
    else:
        with pymupdf.open(str(path)) as doc:
            if len(doc)!=1:
                raise ValueError("Expected one graph page")
            pix = doc[0].get_pixmap(matrix=pymupdf.Matrix(1,1),colorspace=pymupdf.csRGB,alpha=False)
    return pix.width,pix.height,pix.n,pix.samples


def compare_figures(left,right):
    w,h,c,a = pixels(left)
    w2,h2,c2,b = pixels(right)
    if (w,h,c)!=(w2,h2,c2) or not a or len(set(a))<5:
        raise ValueError("Original rendering is blank or has incompatible output dimensions")
    different = sum(a[i:i+c]!=b[i:i+c] for i in range(0,len(a),c))
    return {"width":w,"height":h,"channels":c,"different_pixels":different,
            "pixels":w*h,"byte_equal":sha(left)==sha(right),"original_pixel_sha256":hashlib.sha256(a).hexdigest(),
            "packaged_pixel_sha256":hashlib.sha256(b).hexdigest()}


def compare(rscript, jar, worker, root, reference, out):
    root.mkdir(parents=True,exist_ok=False)
    inputs=root/"inputs"
    cases={}
    for name,style,layout,fmt in CASES:
        job=root/name
        job.mkdir()
        direct=job/"direct"
        package=job/"package"
        run([rscript,"--vanilla",reference,inputs,style,layout,fmt,7,direct],job/"direct.log")
        opts={"nodes":str(inputs/"nodes.tsv"),"edges":str(inputs/"edges.tsv"),"style":style,"layout":layout,
              "format":fmt,"seed":"7","width":"8","height":"8","dpi":"96"}
        if layout=="manual": opts["coordinates"]=str(inputs/"coords.tsv")
        if style in ("arc","link"):
            opts.update({"nodes":str(inputs/"basic-nodes.tsv"),"edges":str(inputs/"basic-edges.tsv")})
            if layout!="manual":
                del opts["layout"]  # Verify the same default chosen by the R source oracle.
        elif style=="p100-fig4d":
            opts.update({"edge-width":"importance","node-fill":"color","node-label-size":"label.cex"})
        else:
            opts["edge-width"]="padj"
            opts["edge-colour"]="log2FoldChange"
            if style=="p032-fig3": opts["node-fill"]="regulation_direction"
            else: opts["edge-linetype"]="assay"
        if jar:
            args=["java","-jar",jar,"ggraph","render-original","--rscript",rscript,"--out",package]
            for key,value in opts.items(): args+=["--"+key,value]
            run(args,job/"packaged.log")
        else:
            package.mkdir()
            payload={"operation":"render-original","stage":str(package),"products":str(package),"options":opts}
            (job/"request.json").write_text(json.dumps(payload))
            run([rscript,"--vanilla",worker,job/"request.json"],job/"worker.log")
        stats=json.loads((package/"original-result.json").read_text())
        tables={n:compare_tables(direct/n,package/n) for n in
                ("layout.tsv","edge-paths.tsv","node-points.tsv","node-labels.tsv")}
        drawing=compare_figures(direct/("graph."+fmt),package/("graph."+fmt))
        cases[name]={"style":style,"layout":layout,"format":fmt,"direct_exit":0,"packaged_exit":0,
                     "tables":tables,"figure":drawing,"statistics":stats}
    outcome={"status":"PASS" if all(c["figure"]["different_pixels"]==0 for c in cases.values()) else "FIGURE_DIFFERENCES",
             "jar_sha256":sha(jar) if jar else None,"source_fixture":"ggraph 2.1.0 bundled highschool: 506 directed nominations over 1957 and 1958, 70 distinct vertices",
             "fixture_sha256":"fe52ee4f2263a7266a38e3817cca82e9b89c0407c5285bae4b9129e3f257dd42",
             "pixel_decoder":"MuPDF "+pymupdf.VersionBind,"cases":cases}
    with out.open("x") as handle:
        json.dump(outcome,handle,indent=2)
        handle.write("\n")


if __name__=="__main__":
    p=argparse.ArgumentParser(description=__doc__)
    for k in ("rscript","root","reference","out","jar","worker"):
        p.add_argument("--"+k,type=lambda v:Path(v).resolve(),required=k not in ("worker","jar"))
    opts=p.parse_args()
    if bool(opts.jar)==bool(opts.worker):p.error("Supply exactly one packaged JAR or direct worker for early diagnosis")
    compare(**vars(opts))
