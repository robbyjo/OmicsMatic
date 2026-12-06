"""Compare both native plotsr operations to original selected rows and actual Matplotlib geometry."""
import argparse
from collections import Counter, defaultdict
import concurrent.futures
import csv
import hashlib
import json
from pathlib import Path
import re
import subprocess
from xml.etree import ElementTree as ET

import numpy as np
from original_blocks import CASES

FLOAT=r"[-+]?(?:[0-9]+(?:\.[0-9]*)?|\.[0-9]+)(?:[Ee][-+]?[0-9]+)?"


def table(path):
    with path.open(newline="") as stream:
        data=list(csv.reader(stream,delimiter="\t"))
    return data[1:]


def points(path,operators):
    actual=re.sub(FLOAT,"",path).replace(",","")
    if re.sub(r"\s+","",actual)!=operators:
        raise ValueError("Unexpected native SVG path operators")
    return np.asarray(list(map(float,re.findall(FLOAT,path)))).reshape((-1,2))


def check_geometry(svg,record):
    dom=ET.parse(svg)
    lines={}
    patches=defaultdict(list)
    for node in dom.iter("{http://www.w3.org/2000/svg}path"):
        if node.get("class")=="chromosome":
            key=(node.get("data-genome"),node.get("data-chr"))
            if key in lines: raise ValueError("Duplicate chromosome axis")
            lines[key]=points(node.attrib["d"],"ML")
        elif node.get("class")=="block":
            key=(int(node.get("data-pair")),node.get("data-ref"),node.get("data-query"),node.get("data-type"),
                 *map(int,node.get("data-coordinates").split(",")))
            patches[key].append(points(node.attrib["d"],"MCLCZ"))
    directaxes=record["chromosome_lines"]
    if set(lines)!={(g,c) for g,c,p in directaxes}:raise ValueError("Missing or extra rendered axis")
    a=np.vstack([p for _,_,p in directaxes])
    b=np.vstack([lines[g,c] for g,c,_ in directaxes])
    # Fit the two scale/offset transformations using only genuine chromosome axis endpoints.
    scales=[];offsets=[]
    for i in range(2):
        scale,offset=np.polyfit(a[:,i],b[:,i],1)
        scales.append(scale);offsets.append(offset)
    def project(values):
        return np.asarray(values)*np.asarray(scales)+np.asarray(offsets)
    axis_error=float(np.abs(project(a)-b).max())
    high=0.
    for row,original in zip(record["blocks"],record["paths"]):
        pair,_,_,ref,rs,re_,query,qs,qe,typ=row
        key=(pair,ref,query,typ,rs,re_,qs,qe)
        if not patches[key]:raise ValueError("SVG path missing: "+str(key))
        candidate=patches[key].pop()
        original=np.asarray(original)
        if original.shape!=(9,2) or candidate.shape!=(8,2) or not np.array_equal(original[0],original[8]):
            raise ValueError("Invalid original or native closed Bézier")
        high=max(high,float(np.abs(project(original[:8])-candidate).max()))
    if any(patches.values()):raise ValueError("Extra native Bézier paths")
    if max(high,axis_error)>0.02:
        raise ValueError("Axis/ribbon affine endpoint mismatch in %s: axis %.7g, ribbon %.7g SVG units" %
                         (record["case"],axis_error,high))
    return dict(axes=len(lines),ribbons=len(record["paths"]),vertices_checked=len(record["paths"])*8,
                max_axis_error_svg_units=axis_error,max_vertex_error_svg_units=high,tolerance_svg_units=0.02)


def compare(op,folder,result):
    blocks=table(folder/"blocks.tsv")
    expected=[[str(x) for x in row] for row in result["blocks"]]
    if blocks!=expected:
        unequal=next(((a,b) for a,b in zip(blocks,expected) if a!=b),None)
        raise ValueError("%s %s: expected %d blocks, observed %d, first difference %s"%
                         (result["case"],op,len(expected),len(blocks),unequal))
    hom=[]
    for group in result["order"]:
        for i,(g,c) in enumerate(zip(result["genomes"],result["groups"][group]),1):
            hom.append([group,str(i),g,c,str(result["lengths"][g][c])])
    if table(folder/"homologs.tsv")!=hom:raise ValueError(result["case"]+": homolog set/order differs")
    freq=Counter((r[0],r[1],r[2],r[-1]) for r in expected)
    counts=[(str(i),a,b,t,str(freq[str(i),a,b,t])) for i,(a,b) in enumerate(zip(result["genomes"],result["genomes"][1:]),1)
            for t in ("SYN","INV","TRANS","INVTR","DUP","INVDP")]
    if table(folder/"counts.tsv")!=[list(r) for r in counts]:raise ValueError(result["case"]+": observed block counts differ")
    row=dict(blocks=len(expected),block_columns=10,homolog_rows=len(hom),class_count_rows=len(counts),
             complete_ordered_tables_equal=True)
    if op=="draw" and result["original_draw_status"]=="PASS":row["geometry"]=check_geometry(folder/"plot.svg",result)
    return row


def main():
    cli=argparse.ArgumentParser(description=__doc__)
    for k in ("assets","original","out","jar"):cli.add_argument("--"+k,type=Path,required=True)
    cli.add_argument("--workers",type=int,default=4)
    args=cli.parse_args();assets=args.assets.resolve();out=args.out.resolve();out.mkdir()
    def run(name):
        result=json.loads((args.original/(name+".json")).read_text())
        checks={}
        for op in ("inspect","draw"):
            dest=out/(name+"-"+op)
            flags=[x for x in CASES[name] if not (op=="inspect" and x=="-v")]
            cp=subprocess.run(["java","-jar",str(args.jar.resolve()),"plotsr",op,*flags,"--out",str(dest)],cwd=assets,capture_output=True)
            (out/(name+"-"+op+".console")).write_bytes(cp.stdout+cp.stderr)
            if cp.returncode:raise ValueError("Native "+op+" failed on "+name)
            checks[op]=compare(op,dest,result)
        checks["original_draw_status"]=result["original_draw_status"]
        if "original_draw_error" in result:checks["original_draw_error"]=result["original_draw_error"]
        (out/(name+".summary.json")).write_text(json.dumps(checks)+"\n")
        return name,checks
    with concurrent.futures.ThreadPoolExecutor(max_workers=args.workers) as pool:
        results=dict(pool.map(run,CASES))
    (out/"ORIGINAL-BLOCKS.json").write_text(json.dumps(dict(status="PASS",commit="ce7641710f2f76ee6c09e1502a796a17b583f06f",
       jar_sha256=hashlib.sha256(args.jar.read_bytes()).hexdigest(),cases=results),indent=2)+"\n")


if __name__=="__main__":
    main()
