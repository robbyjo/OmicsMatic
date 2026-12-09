"""Verify both packaged P175 matrices, palette cells, SVG geometry, and physical marker positions."""
import argparse
import csv
import hashlib
import json
import math
import re
import subprocess
import xml.etree.ElementTree as ET
from pathlib import Path
from study_matrices import matrix, PALETTE


def tsv(path):
    with path.open(newline="") as f:
        return list(csv.reader(f,delimiter="\t"))


def square(path,labels):
    header,*rows=tsv(path)
    if header!=["marker",*labels] or [row[0] for row in rows]!=labels or any(len(r)!=len(labels)+1 for r in rows):
        raise ValueError("Result axes differ: " + path.name)
    return [row[1:] for row in rows]


def number(s):
    return None if s=="NA" else float(s)


def check(name, args):
    folder=args.rendered/name
    native=folder/"plot"
    original=folder/"original"
    names,source=matrix(args.refs/(name+".csv"))
    head,*positions=tsv(args.controls/name/"positions.tsv")
    if head!=["marker","position"] or [n for n,p in positions]!=names:
        raise ValueError("Physical map differs")
    n=len(names)
    raw_native=square(native/"ld.tsv",names)
    raw_original=square(original/"matrix.tsv",names)
    colors=square(original/"cell-colors.tsv",names)
    pal=tsv(original/"palette.tsv")
    if [x[1] for x in pal[1:]]!=PALETTE:
        raise ValueError("Original color order differs")
    if tsv(original/"positions.tsv")!=[head,*positions] or [row[:2] for row in tsv(native/"markers.tsv")]!=[head,*positions]:
        raise ValueError("An output physical marker map differs")
    for folder in [native,original]:
        if json.loads((folder/"analysis-status.json").read_bytes()).get("exit_code")!=0:
            raise ValueError("A renderer did not complete")
    stats=dict(markers=n,finite=0,missing=0,pair_records=0,svg_cells=0,physical_connectors=0)
    for i in range(n):
        for j in range(n):
            true=source[i][j] if j>i else None
            if number(raw_native[i][j])!=true or number(raw_original[i][j])!=true:
                raise ValueError("Source or upper-triangle numeric field differs")
            if j<=i:
                if colors[i][j]!="NA":
                    raise ValueError("Upstream lower triangle or diagonal had a color")
                continue
            stats["missing" if true is None else "finite"]+=1
            if (true is None and colors[i][j]!="NA") or (true is not None and colors[i][j].upper() not in PALETTE):
                raise ValueError("Upstream color differs from expected missingness or palette")
    with (native/"pairs.tsv").open(newline="") as f:
        rows=csv.DictReader(f,delimiter="\t")
        for i in range(n):
            for j in range(i+1,n):
                row=next(rows)
                color=colors[i][j].upper()
                index="NA" if color=="NA" else str(PALETTE.index(color)+1)
                if (row["marker_i"],row["marker_j"],number(row["ld"]),row["color"].upper(),
                    row["palette_index"],row["n_complete"])!=(names[i],names[j],source[i][j],color,index,"NA"):
                    raise ValueError("Pair table and original grob disagree")
                stats["pair_records"]+=1
        if next(rows,None) is not None:
            raise ValueError("Unexpected additional pairs")
    # Stream the SVG to avoid retaining hundreds of thousands of elements.
    seen=bytearray(n*n)
    physical_axis=None
    endpoints=[]
    for event,e in ET.iterparse(native/"heatmap.svg",events=("end",)):
        if e.get("data-i"):
            i=int(e.get("data-i"))-1
            j=int(e.get("data-j"))-1
            if not 0<=i<j<n or seen[i*n+j]:
                raise ValueError("Invalid SVG cell coordinates")
            seen[i*n+j]=1
            color=colors[i][j].upper()
            if e.get("fill").upper()!=("NONE" if color=="NA" else color):
                raise ValueError("Actual SVG fill differs from original grob color")
            e.clear()
            stats["svg_cells"]+=1
        elif e.get("data-marker"):
            idx=stats["physical_connectors"]
            if [e.get("data-marker"),e.get("data-position")]!=positions[idx]:
                raise ValueError("SVG physical marker metadata differs from source")
            line=e.find("{*}line")
            endpoints.append(float(line.get("x2")))
            stats["physical_connectors"]+=1
            e.clear()
        elif e.get("id")=="map":
            line=e.find("{*}line")
            physical_axis=[float(line.get(k)) for k in ("x1","x2")]
    if stats["svg_cells"]!=n*(n-1)//2 or stats["physical_connectors"]!=n or physical_axis is None:
        raise ValueError("Incomplete heatmap or map")
    coords=[int(x[1]) for x in positions]
    lo,hi=physical_axis
    if any(not math.isclose(x,lo+(p-coords[0])/(coords[-1]-coords[0])*(hi-lo),abs_tol=1e-8)
           for p,x in zip(coords,endpoints)):
        raise ValueError("A plotted marker differs from its physical coordinate")
    pdf=subprocess.check_output([args.pdfinfo,str(original/"heatmap.pdf")],text=True)
    if not re.search(r"^Pages:\s+1\s*$",pdf,re.M):
        raise ValueError("Original single-page PDF missing")
    stats.update(source_numbers_equal=True,upstream_grob_and_svg_colors_equal=True,all_physical_maps_match=True)
    return stats


if __name__=="__main__":
    p=argparse.ArgumentParser(description=__doc__)
    for k in ["refs","controls","rendered","jar","out"]:
        p.add_argument("--"+k,type=Path,required=True)
    p.add_argument("--pdfinfo",default="pdfinfo")
    args=p.parse_args()
    src=json.loads((args.controls/"STUDY-MATRICES.json").read_bytes())
    results={name:check(name,args) for name in src["profiles"]}
    with args.jar.open("rb") as f:
        package=hashlib.file_digest(f,"sha256").hexdigest()
    first=next(iter(results))
    runtime=dict(tsv(args.rendered/first/"original/runtime.tsv")[1:])
    record=dict(status="PASS",package_sha256=package,runtime=runtime,profiles=results,palette=PALETTE,
                selection="All eight released square matrices. Specified ColorBrewer YlOrRd, nine colors in high-to-low order; downward triangle; published physical coordinates. This comparison palette was chosen for validation.",
                total_pairs=sum(r["pair_records"] for r in results.values()),
                total_svg_cells=sum(r["svg_cells"] for r in results.values()),
                total_finite=sum(r["finite"] for r in results.values()),
                total_missing=sum(r["missing"] for r in results.values()),
                total_physical_connectors=sum(r["physical_connectors"] for r in results.values()))
    with args.out.open("x") as f:
        json.dump(record,f,indent=2);f.write("\n")
    print("Matched",record["total_pairs"],"study pairs and SVG colors and",record["total_physical_connectors"],"marker connectors.")
