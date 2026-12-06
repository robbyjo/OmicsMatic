#!/usr/bin/env python3
"""Qualify Intervene against original BEDTools and UpSetR on full published and synthetic interval sets."""
import argparse
from collections import Counter
from concurrent.futures import ThreadPoolExecutor
import csv
import hashlib
import json
from pathlib import Path
import re
import subprocess
import sys
import time
from xml.etree import ElementTree as ET

try:
    import pymupdf
except ImportError as error:
    print("SKIP3: original figure comparison requires PyMuPDF 1.26.5. Install it in a permitted private verification environment.", file=sys.stderr)
    raise SystemExit(3) from error


def sha(path):
    with path.open("rb") as source:
        return hashlib.file_digest(source, "sha256").hexdigest()


def run(args, logfile):
    started = time.monotonic()
    with logfile.open("xb") as log:
        result = subprocess.run([str(x) for x in args], stdout=log, stderr=subprocess.STDOUT, timeout=1800)
    if result.returncode:
        raise ValueError(f"exit {result.returncode} from {args[0]}: {logfile.read_text(errors='replace')[-1300:]}")
    return {"exit": result.returncode, "elapsed_seconds": round(time.monotonic() - started, 3)}


def words(figure):
    with pymupdf.open(figure) as pdf:
        if len(pdf) != 1:
            raise ValueError("Expected a one-page figure")
        page = pdf[0]
        pix = page.get_pixmap(matrix=pymupdf.Matrix(.5,.5), colorspace=pymupdf.csGRAY)
        if min(pix.samples) >= 230:
            raise ValueError("Empty figure: " + figure.name)
        return page.get_text("words"), {"bytes":figure.stat().st_size, "sha256":sha(figure),
                "pages":1, "width_pt":round(page.rect.width,3), "height_pt":round(page.rect.height,3),
                "rendered_nonblank":True}


def rows(path):
    with path.open() as f:
        return list(csv.DictReader(f, delimiter="\t"))


def sets(directory):
    return {p.name:p for p in (directory/"sets").glob("*.bed")}


def compare_saved(original, native, expected):
    a, b = sets(original), sets(native)
    report = []
    for name in sorted(set(a) | set(b) | set(expected)):
        if name not in a or name not in b:
            report.append({"file":name, "passed":False, "original_present": name in a, "native_present": name in b})
            continue
        with a[name].open("rb") as f:
            count = sum(1 for _ in f)
        h1,h2=sha(a[name]),sha(b[name])
        report.append({"file":name,"rows":count,"bytes":a[name].stat().st_size,"original_sha256":h1,
                       "native_sha256":h2,"passed":h1==h2 and expected.get(name)==count})
    return report


def expression(file):
    line=file.read_text().splitlines()[-1]
    return {name:int(value) for name,value in (entry.split("=") for entry in line.split(","))}


def svg_data(file, names, op):
    tree=ET.parse(file)
    nodes=lambda kind: [e for e in tree.iter() if e.tag.rsplit("}",1)[-1]==kind]
    labels=[(float(e.attrib["x"]),float(e.attrib["y"]), "".join(e.itertext())) for e in nodes("text")]
    if op=="venn":
        return {"numbers":[int(v) for x,y,v in labels if re.fullmatch(r"[0-9]+",v)],
                "set_names":sorted({v for x,y,v in labels if v in names})}
    positions=sorted((y,name) for x,y,name in labels if name in names)
    if len(positions)!=len(names):
        raise ValueError("The native SVG has missing or extra plotted set names")
    dots=nodes("ellipse"); xs=sorted({float(d.get("cx")) for d in dots}); ys=sorted({float(d.get("cy")) for d in dots})
    if len(ys)!=len(names) or len(dots)!=len(xs)*len(ys):
        raise ValueError("Native UpSet matrix shape is inconsistent")
    group=dict(zip(ys,[n for y,n in positions]))
    masks=[]
    for x in xs:
        active={group[float(d.get("cy"))] for d in dots if float(d.get("cx"))==x and "rgb(45,45,45)" in d.get("style","")}
        masks.append("".join("1" if n in active else "0" for n in names))
    # Count annotations are written one per matrix column after axes and set labels.
    count_labels=labels[-len(xs):]
    if [v[0] for v in count_labels] != sorted(v[0] for v in count_labels) or any(not s[2].isdigit() for s in count_labels):
        raise ValueError("Cannot confirm all matrix-column count labels")
    return {"plotted_masks":masks,"plotted_counts":[int(s[2]) for s in count_labels],
            "set_names_top_to_bottom":[n for y,n in positions]}


def fixtures(root):
    root.mkdir()
    small={"A":["track name=x","chr1\t001\t010\ta\t0.50\t+","chr1\t001\t010\ta\t0.50\t+",
                "chr1\t010\t010\tzero\t1.00\t-","chr1\t011\t012\ttouch\t2.000\t+",
                "chr2\t12\t22\tfar\t2\t+","chr1\t30\t60\tbridge\t0.5\t-"],
           "B":["chr1\t9\t10\tb1\t1\t+","chr1\t10\t11\tb2\t1\t+","chr1\t30\t35\tleft\t1\t+","chr1\t80\t85\tunmatched\t1\t+"],
           "C":["chr1\t11\t12\tc1\t1\t+","chr1\t35\t38\tright\t1\t+","chr3\t1\t2\tc2\t1\t+"]}
    for name,lines in small.items():
        (root/("small-"+name+".bed")).write_text("\n".join(lines)+"\n")
    for prefix, names in (("seven", "ABCDEFG"), ("eight", "ABCDEFGH")):
        for i,name in enumerate(names):
            with (root/(prefix+"-"+name+".bed")).open("x") as out:
                for mask in range(1,1<<len(names)):
                    if mask & (1<<(len(names)-1-i)):
                        for rep in range(1+mask%3):
                            x=100*mask+10*rep
                            out.write(f"chr1\t{x}\t{x+5}\t{name}_{mask}_{rep}\n")


def check_case(spec,args):
    case,op,names,inputs,options,threshold,order,limit,showzero=spec
    out=args.work/(case+"-"+op)
    out.mkdir()
    common=["-i",*inputs,"--names",",".join(names),"--save-overlaps",*options]
    programs={"original":[args.runtime/"bin/intervene-tag"],"native":[args.java,"-Xmx3g","-XX:ActiveProcessorCount=4","-jar",args.jar,"intervene"]}
    executions={}
    for kind,program in programs.items():
        executions[kind]=run([*program,op,*common,"-o",out/kind],out/(kind+".log"))
    executions["native_svg"]=run([*programs["native"],op,*common,"--figtype","svg","-o",out/"svg"],out/"svg.log")
    native=out/"native";original=out/"original"
    table=native/"intersections.tsv"; tab=rows(table)
    masks=[format(i,f"0{len(names)}b") for i in range(1,1<<len(names))]
    if [r["mask"] for r in tab] != masks:
        raise ValueError("Native table is missing or reordering masks")
    counts=[int(r["count"]) for r in tab]
    labels=["&".join(n for n,t in zip(names,m) if t=="1") for m in masks]
    expected={m+"_"+n.replace("&","_")+".bed":count for m,n,count in zip(masks,labels,counts) if count>=threshold}
    files=compare_saved(original,native,expected)
    ow,opdf=words(original/("Intervene_"+op+".pdf"));_,npdf=words(native/("Intervene_"+op+".pdf"))
    diagram=svg_data(out/"svg"/("Intervene_"+op+".svg"),names,op)
    result={"case":case,"operation":op,"input_names":names,"inputs":[{"file":p.name,"bytes":p.stat().st_size,"sha256":sha(p)} for p in inputs],
            "executions":executions,"masks":len(masks),"intersections_tsv_sha256":sha(table),
            "all_mask_set_labels_match":labels==[r["sets"] for r in tab],"all_saved_intervals_byte_identical":all(r["passed"] for r in files),
            "saved_files":len(files),"saved_rows":sum(r.get("rows",0) for r in files),"overlap_threshold":threshold,
            "original_figure":opdf,"native_figure":npdf,"saved_intervals":files}
    if op=="venn":
        # The original Venn implementation emits the numeric annotations in mask order.
        original_numbers=[int(w[4]) for w in ow if w[4].isdigit()]
        result["original_figure_numbers"]=original_numbers
        result["all_counts_match"]=original_numbers==counts
        result["native_displayed_counts_match"]=Counter(diagram["numbers"])==Counter(counts)
        result["figure_labels_match"]=diagram["set_names"]==sorted(names) and all(any(w[4]==n for w in ow) for n in names)
    else:
        expr=original/"Intervene_upset_combinations.txt"
        original_counts=expression(expr)
        native_counts=expression(native/"Intervene_upset_combinations.txt")
        result["all_counts_match"]=original_counts==native_counts==dict(zip(labels,counts))
        result["expression_payload_identical"]=expr.read_text().splitlines()[-1]==(native/"Intervene_upset_combinations.txt").read_text().splitlines()[-1]
        order_out=out/"original-order.tsv"
        result["executions"]["original_order"]=run([args.runtime/"bin/exec","Rscript","--vanilla",
            Path(__file__).with_name("original_order.R"),expr,",".join(names),order,str(limit),str(showzero).lower(),order_out],out/"original-order.log")
        actual=rows(order_out)
        result["original_plot_masks"]=[r["mask"] for r in actual]
        result["native_plot_masks"]=diagram["plotted_masks"]
        original_names=[name for y,name in sorted((w[1],w[4]) for w in ow if w[4] in names)]
        result["original_set_labels_top_to_bottom"]=original_names
        result["native_set_labels_top_to_bottom"]=diagram["set_names_top_to_bottom"]
        result["figure_labels_match"]=original_names==diagram["set_names_top_to_bottom"]
        result["native_displayed_counts_match"]=(diagram["plotted_counts"]==[int(r["count"]) for r in actual]
                                                  and diagram["plotted_masks"]==result["original_plot_masks"])
    result["passed"]=all(result[k] for k in ("all_counts_match","all_mask_set_labels_match","all_saved_intervals_byte_identical",
                                               "native_displayed_counts_match","figure_labels_match"))
    return result


def main():
    parser=argparse.ArgumentParser(description=__doc__)
    for key in ("work","out","runtime","jar","java","p046","primary","secondary"):
        parser.add_argument("--"+key, type=Path,required=True)
    parser.add_argument("--workers",type=int,default=2)
    args=parser.parse_args()
    for prerequisite in (args.jar, args.java, args.runtime/"bin/intervene-tag", args.runtime/"bin/exec"):
        if not prerequisite.is_file():
            print("SKIP3: comparison runtime missing at " + str(prerequisite) + ". Supply the verified JAR, Java and original runtime, then retry.", file=sys.stderr)
            return 3
    args.work.mkdir(parents=True,exist_ok=False)
    synthetic=args.work/"fixtures";fixtures(synthetic)
    cases=[]
    def add(case,ops,labels,folder,template,extra=None,threshold=1,order="freq",limit=30,zero=False):
        names=list(labels);paths=[folder/template.format(n) for n in names]
        for op in ops:
            options=(extra or {}).get(op,[])
            cases.append((case,op,names,paths,options,threshold,order,limit,zero))
    add("P046",["venn","upset"],["vRG","oRG","OPC","MG"],args.p046,"{}.Both.peak.bed",
        {"venn":["--figsize","12","5","--fontsize","7","--colors","#2166AC,#B2182B,#1B7837,#762A83"],"upset":["--figsize","5","3"]})
    add("P013-summit-benchmark",["venn","upset"],["OCT4","SOX2","KLF4","cMYC"],args.primary,"{}.bed")
    add("P013-secondary-OCT4",["venn","upset"],["Day3","iPSC"],args.secondary,"{}.bed")
    add("ownership",["venn","upset"],"ABC",synthetic,"small-{}.bed",{"venn":["--overlap-thresh","0"],
            "upset":["--overlap-thresh","0","--order","degree","--ninter","5","--showzero"]},0,"degree",5,True)
    add("reversed",["venn"],"CBA",synthetic,"small-{}.bed")
    add("five",["venn"],"ABCDE",synthetic,"seven-{}.bed")
    add("six",["venn"],"ABCDEF",synthetic,"seven-{}.bed")
    add("seven",["upset"],"ABCDEFG",synthetic,"seven-{}.bed",{"upset":["--overlap-thresh","3","--ninter","16"]},3,"freq",16)
    add("eight-P169-layout-only",["upset"],"ABCDEFGH",synthetic,"eight-{}.bed",{"upset":["--overlap-thresh","3","--ninter","16"]},3,"freq",16)
    errors=[];results=[]
    with ThreadPoolExecutor(max_workers=args.workers) as executor:
        jobs=[(c,executor.submit(check_case,c,args)) for c in cases]
        for c,job in jobs:
            try:results.append(job.result())
            except (OSError,ValueError,KeyError,subprocess.SubprocessError) as ex:errors.append({"case":c[0],"operation":c[1],"error":str(ex)})
    report={"schema_version":1,"jar":{"bytes":args.jar.stat().st_size,"sha256":sha(args.jar)},"original_version":"0.6.5",
            "original_tag_commit":"623caefec8cdcf329c390e1d3b718a2c76c30f15","cases":results,"errors":errors,
            "passed":not errors and len(results)==len(cases) and all(r["passed"] for r in results)}
    with args.out.open("x") as f:json.dump(report,f,indent=2);f.write("\n")
    print(json.dumps({"passed":report["passed"],"cases":len(results),"errors":errors}))
    return 0 if report["passed"] else 2


if __name__=="__main__":
    sys.exit(main())
