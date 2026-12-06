"""Check all six released plotting tables and the anonymous paths in the typeset liver figure."""
import argparse
from concurrent.futures import ThreadPoolExecutor
import csv
import hashlib
import json
import math
from pathlib import Path
import subprocess

import pymupdf
from study_widths import width_control


def table(path):
    with path.open(encoding="utf-8") as stream:
        return list(csv.DictReader(stream, delimiter="\t"))


def difference(a, b):
    if a == b:
        return 0.0
    try:
        x, y = float(a), float(b)
    except ValueError:
        return None
    if x == y or math.isnan(x) and math.isnan(y):
        return 0.0
    if math.isfinite(x) and math.isfinite(y):
        return abs(x-y)
    return None


def compare(reference, computed, columns=None, tolerance=1e-10):
    if columns is None:
        assert reference and computed and set(reference[0]) == set(computed[0])
        columns = {c:c for c in reference[0]}
    errors = dict.fromkeys(columns, 0)
    maximum = dict.fromkeys(columns, 0.0)
    for source, replay in zip(reference, computed):
        for a, b in columns.items():
            diff = difference(source[a], replay[b])
            if diff is None or diff > tolerance:
                errors[a] += 1
            if diff is not None:
                maximum[a] = max(maximum[a],diff)
    return dict(source_rows=len(reference), packaged_rows=len(computed), fields=list(columns),
                mismatching_cells=errors, max_abs_difference=maximum, tolerance=tolerance,
                passed=len(reference) == len(computed) and not any(errors.values()))


def png(before, after):
    a, b = pymupdf.Pixmap(before), pymupdf.Pixmap(after)
    assert (a.width,a.height,a.n)==(b.width,b.height,b.n)
    aa, bb, channels = a.samples, b.samples, a.n
    different = 0 if aa==bb else sum(aa[i:i+channels] != bb[i:i+channels] for i in range(0,len(aa),channels))
    return dict(width=a.width,height=a.height,channels=channels,pixels_different=different,
                pixel_identical=different==0,both_nonblank=len(set(aa))>2 and len(set(bb))>2)


def invoke(args, output, cmd, *options):
    # Existing complete runs can be re-read only under this producer-bound directory.
    if not output.exists():
        call=["java","-Xmx1g","-jar",str(args.jar),"ggraph",cmd,*map(str,options),"--out",str(output)]
        with output.with_suffix(".log").open("x") as log:
            subprocess.run(call, stdout=log, stderr=subprocess.STDOUT, check=True)
    status=json.loads((output/"analysis-status.json").read_text())
    assert status["exit_code"]==0
    return output


def panel(args, spec):
    name=spec["panel"]; style=spec["style"]
    source=args.original/name; inp=args.inputs/name; out=args.out/name
    out.mkdir(exist_ok=True)
    nodes, edges=inp/"nodes.tsv",inp/"edges.tsv"
    specs=["--nodes",nodes,"--edges",edges]
    plot=invoke(args,out/"render","render-original",*specs,"--style",style,"--rscript",args.rscript,
                "--format","png","--dpi","150","--width","10","--height","10","--seed","1")
    linear=spec["linear"]; geom="arc" if linear else "link"
    if linear:
        layout=invoke(args,out/"linear-layout","layout",*specs,"--algorithm","linear")
    else:
        layout=invoke(args,out/"layout","layout",*specs,"--algorithm","fr","--seed","1")
    interval={"p032-fig3":(.5,1.5),"p032-fig4":(.7,1.7),"p100-fig4d":(.2,1)}[style]
    path_opts=["--edges",edges,"--geometry",geom,"--width-column","weight","--width-min",interval[0],"--width-max",interval[1]]
    paths=invoke(args,out/"paths","edge-paths","--nodes",layout/"nodes.tsv",*path_opts)
    original_paths=table(source/"edge-paths.tsv")
    fields={"edge_id":"edge.id","index":"index","x":"x","y":"y","edge_width":"edge_width"}
    pos=compare(table(source/"layout.tsv"),table(layout/"nodes.tsv"),{c:c for c in ("name","x","y")})
    native=compare(original_paths,table(paths/"paths.tsv"),fields)
    clean_paths=native
    if not linear:
        manual=invoke(args,out/"paths-original-coordinates","edge-paths","--nodes",source/"layout.tsv",*path_opts)
        clean_paths=compare(original_paths,table(manual/"paths.tsv"),fields)
    layers={tab:compare(table(source/(tab+".tsv")),table(plot/(tab+".tsv")))
            for tab in ["layout","edge-paths","node-points","node-labels"]}
    result={**spec,"geometry":geom,"original_layers":layers,"layout":pos,"native_paths":native,
            "native_paths_on_original_coordinates":clean_paths,"png":png(source/"graph.png",plot/"graph.png")}
    if linear:
        minval,maxval=(-3,1.5) if style=="p032-fig3" else (-2.5,2.25)
        grad=invoke(args,out/"gradient","gradient","--table",edges,"--column","colour_value","--min",minval,"--max",maxval)
        original_colours={}
        for row in original_paths:
            i=int(row["edge_id"]); col=row["edge_colour"]
            assert i not in original_colours or original_colours[i]==col
            original_colours[i]=col
        colours=table(grad/"colours.tsv")
        result["native_gradient"]=compare([{"edge_colour":v} for v in original_colours.values()],
            [colours[i-1] for i in original_colours],{"edge_colour":"edge_colour"})
        result["passed"]=result["native_gradient"]["passed"]
    else:
        styles=invoke(args,out/"regulatory","style-regulatory","--interactions",edges,"--differential",inp/"source-nodes.tsv",
                      "--from-column","from","--to-column","to","--importance-column","weight","--gene-column","name","--top","50")
        result["native_vertex_styles"]=compare(table(source/"source-styles.tsv"),table(styles/"nodes.tsv"))
        result["native_ranked_edges"]=compare(table(edges),table(styles/"edges.tsv"),{c:c for c in ("from","to","weight")})
        result["passed"]=result["native_vertex_styles"]["passed"] and result["native_ranked_edges"]["passed"]
    result["passed"] &= all(obj["passed"] for obj in layers.values()) and clean_paths["passed"] and result["png"]["both_nonblank"]
    result["passed"] &= pos["passed"] and native["passed"]
    return result


def printed_paths(args):
    pdf=args.figures/"P100-typeset"
    product=invoke(args,args.out/"P100-typeset","edge-paths","--geometry","link","--nodes",pdf/"nodes.tsv","--edges",pdf/"edges.tsv")
    original, computed=table(pdf/"points.tsv"),table(product/"paths.tsv")
    assert len(original)==len(computed)==45000
    maximum=0.; outside=0
    for a,b in zip(original,computed):
        assert a["edge_id"]==b["edge.id"] and a["point"]==b["point"]
        distance=math.hypot(float(a["x"])-float(b["x"]),float(a["y"])-float(b["y"]))
        maximum=max(maximum,distance);outside+=distance>.01
    return dict(path_points=len(original),ordered_edge_and_point_identifiers_exact=True,
                max_euclidean_error_pdf_points=maximum,tolerance_pdf_points=.01,over_tolerance=outside,passed=outside==0)


if __name__=="__main__":
    parser=argparse.ArgumentParser(description=__doc__)
    for field in ("jar","rscript","inputs","original","figures","out"):
        parser.add_argument("--"+field,type=Path,required=True)
    parser.add_argument("--sha256",required=True)
    a=parser.parse_args()
    with a.jar.open("rb") as stream:
        digest=hashlib.file_digest(stream,"sha256").hexdigest()
    assert digest==a.sha256
    a.out.mkdir(mode=0o700,parents=True,exist_ok=True)
    pin=a.out/"jar.sha256"
    if pin.exists():
        assert pin.read_text().strip()==digest
    else:
        pin.write_text(digest+"\n")
    info=json.loads((a.inputs/"panels.json").read_text())
    with ThreadPoolExecutor(max_workers=3) as pool:
        panels=list(pool.map(lambda item:panel(a,item),info))
    pdf=json.loads((a.figures/"published-figures.json").read_text())
    pdf["P100"]["width_spectrum"]=width_control(a.inputs,a.figures)
    printed=printed_paths(a)
    passed=all(s["passed"] for s in panels) and printed["passed"] and all(s["all_node_fills_match"] for s in pdf["P032"])
    result=dict(status="PASS" if passed else "DISCREPANCY",jar_sha256=digest,jar_bytes=a.jar.stat().st_size,
                seed=1,panels=panels,published_figures=pdf,p100_published_path_replay=printed)
    (a.out/"study-comparison.json").write_text(json.dumps(result,indent=2,allow_nan=False)+"\n")
    raise SystemExit(0 if passed else 2)
