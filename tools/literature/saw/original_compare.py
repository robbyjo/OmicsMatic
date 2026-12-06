"""Compare actual original and packaged GEF, TIFF, BAM or text products, emitting aggregates only."""
import argparse
from collections import Counter
import hashlib
import json
from pathlib import Path
import subprocess

import h5py
import numpy as np
from PIL import Image


def hash_file(path):
    with path.open("rb") as stream:return hashlib.file_digest(stream,"sha256").hexdigest()


def attrs(group):
    return {k:np.asarray(v).tolist() for k,v in group.attrs.items()}


def verify_gene_rows(x,y):
    groups=[v.parent for v in (x,y)]
    genes=[g["gene"][:] for g in groups]
    if not np.array_equal(*genes):
        raise ValueError("Original ordered gene identifiers, offsets or cardinalities differ")
    n=len(x)
    has_exon="exon" in groups[0]
    if has_exon!=("exon" in groups[1]):
        raise ValueError("Different original exon schema")
    reordered=0
    source_order_equal=True
    for first in range(0,len(genes[0]),512):
        gs=genes[0][first:first+512]
        start=int(gs[0]["offset"])
        stop=int(gs[-1]["offset"])+int(gs[-1]["count"])
        tables=[]
        for g in groups:
            z=g["expression"][start:stop]
            exon=g["exon"][start:stop] if has_exon else np.zeros(len(z),np.uint8)
            tables.append(np.rec.fromarrays([z["x"],z["y"],z["count"],exon],names="x,y,count,exon"))
        if np.array_equal(*tables):continue
        source_order_equal=False
        for gene in gs:
            off=int(gene["offset"])-start
            end=off+int(gene["count"])
            a,b=(table[off:end] for table in tables)
            if not np.array_equal(a,b):
                if not np.array_equal(np.sort(a,order=["x","y","count","exon"]),np.sort(b,order=["x","y","count","exon"])):
                    raise ValueError("Different gene/coordinate molecule or exon count")
                reordered+=1
    return {"expression_records":n,"genes":len(genes[0]),"genes_with_reordered_records":reordered,
            "source_record_order_equal":source_order_equal,"all_keyed_counts_and_exons_equal":True}


def hdf(left,right):
    result={}
    gene_checks={}
    attribute_exceptions={}
    with h5py.File(left,"r") as a,h5py.File(right,"r") as b:
        def names(f):
            found=[]
            f.visit(found.append)
            return set(found)
        if names(a)!=names(b):raise ValueError("HDF5 member sets differ")
        for name in sorted(names(a)|{"/"}):
            x,y=a[name],b[name]
            ax,ay=attrs(x),attrs(y)
            if name=="/" and ax.get("gef_area")!=ay.get("gef_area"):
                va,vb=(v.get("gef_area") for v in (ax,ay))
                if va is None or vb is None or max(abs(z) for z in (*va,*vb))>=np.finfo(np.float32).tiny:
                    raise ValueError("Meaningful sample area values differ")
                attribute_exceptions["/gef_area"]={"direct":va,"packaged":vb,"reason":"Original GEM-to-GEF subnormal metadata"}
                ax.pop("gef_area")
                ay.pop("gef_area")
            if ax!=ay:raise ValueError("HDF5 attributes differ at "+name)
            if not isinstance(x,h5py.Dataset):continue
            if x.shape!=y.shape or x.dtype!=y.dtype:raise ValueError("HDF5 schema differs at "+name)
            if name.startswith("geneExp/") and name.endswith(("/expression","/exon")):
                result[name]=list(x.shape)
                if name.endswith("/expression"):gene_checks[name]=verify_gene_rows(x,y)
                continue
            if not x.shape:
                if not np.array_equal(x[()],y[()]):raise ValueError("Different scalar "+name)
            else:
                stride=max(1,(8<<20)//max(1,int(np.prod(x.shape[1:]))*x.dtype.itemsize))
                for i in range(0,x.shape[0],stride):
                    if not np.array_equal(x[i:i+stride],y[i:i+stride]):
                        raise ValueError("HDF5 values differ at "+name+f", first different slab at {i}")
            result[name]=list(x.shape)
    return {"all_keyed_dataset_values_equal":True,"all_other_attributes_equal":True,"attribute_exceptions":attribute_exceptions,
            "gene_bins":gene_checks,"datasets":result}


def bam_rows(path):
    rows=Counter()
    with subprocess.Popen(["samtools","view",str(path)],stdout=subprocess.PIPE) as proc:
        for line in proc.stdout:
            columns=line.rstrip(b"\n").split(b"\t")
            if len(columns)<11:raise ValueError("Malformed BAM record")
            payload=b"\t".join(columns[:11]+sorted(columns[11:]))
            rows[hashlib.sha256(payload).digest()]+=1
        if proc.wait():raise ValueError("Unable to decode BAM")
    return rows


def bam(a,b):
    x,y=bam_rows(a),bam_rows(b)
    if x!=y:raise ValueError("BAM alignment, UMI, coordinate or annotation fields differ")
    def header(p):
        out=subprocess.check_output(["samtools","view","-H",str(p)])
        kept=[]
        for line in out.splitlines():
            if line.startswith(b"@PG"):continue
            if line.startswith(b"@CO\tuser command line: "):
                fields=line.split()
                for key in (b"--genomeDir",b"--outFileNamePrefix"):
                    if fields.count(key)!=1:raise ValueError("Unknown original mapping provenance schema")
                    fields[fields.index(key)+1]=b"<invocation-path>"
                line=b" ".join(fields)
            kept.append(line)
        return kept
    if header(a)!=header(b):raise ValueError("Upstream BAM headers apart from PG differ")
    return {"records":sum(x.values()),"all_alignment_fields_and_tags_equal":True,"dictionary_equal":True,"header_checks":"All except @PG. Two @CO bcSTAR invocation paths normalized; all scientific options compared."}


def compare(kind,a,b):
    if kind=="hdf":result=hdf(a,b)
    elif kind=="bam":result=bam(a,b)
    elif kind=="tiff":
        from scipy.ndimage import label
        x,y=(np.asarray(Image.open(p)) for p in (a,b))
        if x.dtype!=y.dtype or x.shape!=y.shape or not np.array_equal(x,y):raise ValueError("Original TIFF mask differs")
        result={"pixels":x.size,"shape":list(x.shape),"foreground":int(np.count_nonzero(x)),
                "components_8_connected":int(label(x!=0,np.ones((3,3)))[1]),"all_pixels_equal":True}
    elif kind=="table":
        x,y=(Counter(p.read_bytes().splitlines()) for p in (a,b))
        if x!=y:raise ValueError("Multiset of text records differs")
        result={"rows":sum(x.values()),"all_rows_equal_including_multiplicity":True}
    else:raise ValueError("Unknown product")
    return {"kind":kind,"direct_sha256":hash_file(a),"packaged_sha256":hash_file(b),**result}


if __name__=="__main__":
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument("kind",choices=["hdf","bam","tiff","table"])
    p.add_argument("direct",type=Path)
    p.add_argument("packaged",type=Path)
    p.add_argument("out",type=Path)
    args=p.parse_args()
    outcome=compare(args.kind,args.direct,args.packaged)
    with args.out.open("x") as out:
        json.dump(outcome,out,indent=2)
        out.write("\n")
