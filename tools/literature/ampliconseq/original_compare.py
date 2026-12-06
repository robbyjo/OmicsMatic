"""Independently compare complete CRUK-CI tables, VCF records, QC and original task traces."""
import argparse
from collections import Counter
import csv
import ctypes
import ctypes.util
import hashlib
import json
import os
from pathlib import Path
import xml.etree.ElementTree as ET

def binary_hash(p):
    with p.open("rb") as f:return hashlib.file_digest(f,"sha256").hexdigest()

def header(path,sep):
    with path.open(encoding="utf-8-sig",newline="") as f:return next(csv.reader(f,delimiter=sep),[])

def table_counts(path,names,sep):
    count=Counter();n=0
    with path.open(encoding="utf-8-sig",newline="") as f:
        r=csv.reader(f,delimiter=sep);raw=next(r,[])
        if len(raw)!=len(set(raw)) or set(raw)!=set(names):raise ValueError("Different or duplicate columns in "+path.name)
        order=[raw.index(k) for k in names]
        for row in r:
            if len(row)!=len(names):raise ValueError("Ragged table "+path.name)
            h=hashlib.sha256()
            for i in order:
                field=row[i].encode();h.update(len(field).to_bytes(8,"big"));h.update(field)
            count[h.digest()]+=1;n+=1
    return n,count

def tabular(x,y):
    sep="," if x.suffix==".csv" else "\t";names=header(x,sep)
    num,a=table_counts(x,names,sep);m,b=table_counts(y,names,sep)
    return {"columns":len(names),"rows":num,"observed_rows":m,"header_order_equal":names==header(y,sep),"record_multisets_equal":a==b,"exact_bytes_equal":binary_hash(x)==binary_hash(y)}

def vcf(path):
    rows=[];headers=[]
    with path.open() as f:
        for line in f:
            line=line.rstrip("\r\n")
            if line.startswith(("##INFO=","##FORMAT=","##FILTER=","##contig=","#CHROM")):headers.append(line)
            elif line and not line.startswith("#"):rows.append(line)
    return Counter(headers),Counter(rows)

def png(path):
    from PIL import Image
    with Image.open(path) as f:
        z=f.convert("RGBA");return z.size,hashlib.sha256(z.tobytes()).digest()

def pdf(path):
    import pypdfium2 as pdfium
    out=[]
    doc=pdfium.PdfDocument(str(path))
    try:
        for p in doc:
            img=p.render(scale=1.5).to_pil().convert("RGBA");out.append((img.size,hashlib.sha256(img.tobytes()).digest()))
    finally:doc.close()
    return out

def html_summary(path):
    from html.parser import HTMLParser
    class QC(HTMLParser):
        def __init__(self):super().__init__();self.counts=Counter()
        def handle_starttag(self,tag,attrs):
            self.counts[tag]+=1
    o=QC();o.feed(path.read_text(errors="strict"));return o.counts

def svg(path):
    root=ET.parse(path).getroot()
    image=ctypes.CDLL(ctypes.util.find_library("gdk_pixbuf-2.0"))
    objects=ctypes.CDLL(ctypes.util.find_library("gobject-2.0"))
    ptr=ctypes.c_void_p
    image.gdk_pixbuf_new_from_file.argtypes=[ctypes.c_char_p,ptr]
    image.gdk_pixbuf_new_from_file.restype=ptr
    pixbuf=image.gdk_pixbuf_new_from_file(os.fsencode(path),None)
    if not pixbuf:raise ValueError("GdkPixbuf could not decode "+path.name)
    objects.g_object_unref.argtypes=[ptr]
    try:
        dims=[]
        for prop in ("width","height","n_channels","rowstride"):
            get=getattr(image,"gdk_pixbuf_get_"+prop)
            get.argtypes=[ptr];get.restype=ctypes.c_int;dims.append(get(pixbuf))
        width,height,channels,stride=dims
        image.gdk_pixbuf_read_pixels.argtypes=[ptr];image.gdk_pixbuf_read_pixels.restype=ptr
        start=image.gdk_pixbuf_read_pixels(pixbuf);h=hashlib.sha256()
        for row in range(height):h.update(ctypes.string_at(start+row*stride,width*channels))
        return root.tag,root.attrib.get("viewBox"),width,height,channels,h.digest()
    finally:objects.g_object_unref(pixbuf)

def trace(path):
    with path.open(newline="") as f:
        t=list(csv.DictReader(f,delimiter="\t"))
    assert t and all(x["status"]=="COMPLETED" and x["exit"]=="0" for x in t)
    return Counter(x["name"].split(" (")[0] for x in t),Counter(x["name"] for x in t)

def compare(direct,product,trace_product):
    file_root=direct/"published";src={f.relative_to(file_root) for f in file_root.rglob("*") if f.is_file()}
    ignored={"analysis-status.json","original-result.json","manifest.yaml","input-sha256.json","runtime.log","nextflow.log","trace.tsv","WARNINGS.md"}
    out={f.relative_to(product) for f in product.rglob("*") if f.is_file() and str(f.relative_to(product)) not in ignored}
    assert out==src,("Scientific file list differs",[str(x) for x in sorted(out^src)])
    tabs={};vcfs=[];figs=Counter();graphdiff=Counter();other={}
    for filename in sorted(src):
        x=file_root/filename;y=product/filename;ext=x.suffix.lower()
        if ext in {".txt",".tsv",".csv"}:
            tabs[str(filename)]=tabular(x,y)
        elif ext==".vcf":
            ha,a=vcf(x);hb,b=vcf(y);vcfs.append((sum(a.values()),a==b,ha==hb))
        elif ext in {".png",".pdf",".svg"}:
            figs[ext]+=1
            fn={".png":png,".pdf":pdf,".svg":svg}[ext]
            if fn(x)!=fn(y):graphdiff[ext]+=1
        elif ext==".html":
            other["html_structure_equal"]=html_summary(x)==html_summary(y)
        else:raise ValueError("Unvalidated source output "+str(filename))
    c,names=trace(direct/"trace.tsv");h,obs=trace(trace_product)
    return {"direct_tasks":sum(c.values()),"packaged_tasks":sum(h.values()),"task_name_multiplicities_equal":names==obs,"processes":dict(sorted(c.items())),"scientific_files":len(src),"tables":tabs,"all_table_rows_equal":all(r["record_multisets_equal"] for r in tabs.values()),"vcf_files":len(vcfs),"variant_records":sum(x[0] for x in vcfs),"all_vcf_records_equal":all(x[1] for x in vcfs),"all_vcf_declaration_headers_equal":all(x[2] for x in vcfs),"figure_files":dict(figs),"figure_mismatches":dict(graphdiff),"figure_comparison":"PNG decoded RGBA pixels; every PDF page independently rasterized at 108 dpi; complete SVG pixels rendered by librsvg through GdkPixbuf at the original viewport.","qc_report":other,"all_task_exits_zero":True}

def main():
    p=argparse.ArgumentParser(description=__doc__)
    for name in ("jar","direct","product","out"):p.add_argument("--"+name,type=Path,required=True)
    p.add_argument("--product-trace",type=Path);a=p.parse_args()
    if a.out.exists():raise FileExistsError(a.out)
    info=json.loads((a.product/"original-result.json").read_text())
    r=compare(a.direct,a.product,a.product_trace or a.product/"trace.tsv")
    r["status"]="PASS" if all((r["task_name_multiplicities_equal"],r["all_table_rows_equal"],r["all_vcf_records_equal"],r["all_vcf_declaration_headers_equal"],not r["figure_mismatches"],r["qc_report"].get("html_structure_equal"),info["status"]=="PASS")) else "DISCREPANCY"
    r["jar_sha256"]=binary_hash(a.jar);a.out.write_text(json.dumps(r,indent=2)+"\n")
    if r["status"]!="PASS":raise SystemExit(2)

if __name__=="__main__":main()
