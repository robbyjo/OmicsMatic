"""Replay SAW 7.0.1 cellCut bgef, then compare complete gene/coordinate multisets, counts and E10."""
import argparse
import collections
import csv
import hashlib
import json
import math
from pathlib import Path
import subprocess

import h5py
import numpy as np


def sha(path):
    d=hashlib.sha256()
    with path.open("rb") as stream:
        for b in iter(lambda:stream.read(1<<20),b""):
            d.update(b)
    return d.hexdigest()


def run(argv,cwd):
    cmd=[str(x) for x in argv]
    proc=subprocess.run(cmd,cwd=cwd,capture_output=True,text=True)
    if proc.returncode:
        raise RuntimeError((proc.returncode,cmd,proc.stdout[-900:],proc.stderr[-900:]))


def native_table(path):
    with path.open("r",encoding="utf-8",newline="") as f:
        yield from csv.DictReader(f,delimiter="\t")


def checks(gef,bin_size,native):
    with h5py.File(gef) as f:
        g=f[f"geneExp/bin{bin_size}"]
        genes=g["gene"][:]
        expression=g["expression"][:]
        exon=g["exon"][:] if "exon" in g else None
        source=collections.Counter()
        for gene in genes:
            name=gene["gene"].decode()
            begin,n=int(gene["offset"]),int(gene["count"])
            for i in range(begin,begin+n):
                e=expression[i]
                source[(name,int(e["x"]),int(e["y"]),int(e["count"]),int(exon[i]) if exon is not None else None)]+=1
        new=collections.Counter((r["geneID"],int(r["x"]),int(r["y"]),int(r["MIDCount"]),int(r["ExonCount"]) if r["ExonCount"] else None)
                                for r in native_table(native/"gene-expression.tsv"))
        assert source==new,("gene",gef,native, list((source-new).items())[:4],list((new-source).items())[:4])
        source_whole={}
        whole=f[f"wholeExp/bin{bin_size}"]
        whole_exon=f.get(f"wholeExpExon/bin{bin_size}")
        for start in range(0,whole.shape[0],256):
            block=whole[start:start+256]
            m,gc=block["MIDcount"],block["genecount"]
            ex=whole_exon[start:start+256] if whole_exon is not None else None
            valid=(m!=0)|(gc!=0)
            if ex is not None:valid|=ex!=0
            for x,y in zip(*np.nonzero(valid)):
                source_whole[(int(x+start)*bin_size,int(y)*bin_size)]=(int(m[x,y]),int(gc[x,y]),int(ex[x,y]) if ex is not None else None)
        native_whole={(int(r["x"]),int(r["y"])):(int(r["MIDCount"]),int(r["geneCount"]),int(r["ExonCount"]) if r["ExonCount"] else None)
                      for r in native_table(native/"whole-expression.tsv")}
        assert source_whole==native_whole,("whole",gef,native,list(set(source_whole.items())-set(native_whole.items()))[:4])
        info={"expression_rows":sum(source.values()),"gene_count":len(genes),"whole_bins":len(source_whole),
              "all_gene_bin_keys_and_counts_exact":True,"all_whole_bin_keys_and_counts_exact":True,"exon_present":exon is not None,
              "total_gene_mids":sum(k[3]*n for k,n in source.items()),
              "total_gene_exons":None if exon is None else sum(k[4]*n for k,n in source.items()),
              "whole_midcount_dtype":str(whole.dtype["MIDcount"]),"output_gene_order":"Compared as a multiset, preserving duplicate multiplicity."}
        if bin_size==100:
            stats=f["stat/gene"][:]
            obs={r["geneID"]:(int(r["MIDCount"]),float(r["E10"])) for r in native_table(native/"gene-stats.tsv")}
            assert list(obs)==[r["gene"].decode() for r in stats],("gene stats order",native)
            assert len(obs)==len(stats)
            names=stats.dtype.names
            mid=next(k for k in names if k.lower()=="midcount")
            for r in stats:
                m,e=obs[r["gene"].decode()]
                val=float(r["E10"])
                assert m==int(r[mid]) and (np.float32(e)==np.float32(val) or math.isnan(e) and math.isnan(val)),("stat",r,m,e)
            info["gene_stats_float32_and_totals_exact"]=True
        return info


def widths(tag):
    return "1,100" if tag=="overflow" else "1,2,40,100"


def main(opts):
    out=opts.out.resolve()
    out.mkdir(parents=True,exist_ok=False)
    cases={}
    if opts.prepare_only:
        for tag in ("kidney","edge","no-exon","overflow"):
            run([opts.guest,"cellCut","bgef","-i",opts.inputs/f"{tag}.gem.gz","-o",out/f"{tag}.gef","-O","Transcriptomics",
                 "-b",widths(tag),"-t","2"],out)
        return
    for tag,bins in (("kidney",(1,40,100)),("edge",(1,2,100)),("no-exon",(2,)),("overflow",(100,))):
        for source in ("gem","gef"):
            input_file=opts.inputs/f"{tag}.gem.gz" if source=="gem" else opts.original/f"{tag}.gef"
            target=opts.original/f"{tag}.gef" if source=="gem" else out/f"{tag}-from-bin1.gef"
            if source=="gef":
                run([opts.guest,"cellCut","bgef","-i",input_file,"-o",target,"-O","Transcriptomics","-b",widths(tag),"-t","2"],out)
            for b in bins:
                key=f"{tag}-{source}-bin{b}"
                native=out/key
                run([opts.java,"-Xmx2g","-jar",opts.jar,"saw","bin-expression","--"+source,input_file,"--bin-size",b,"--out",native],out)
                cases[key]=checks(target,b,native)
    report={"status":"PASS","jar_sha256":sha(opts.jar),"original":"stomics/saw:07.0.1 cellCut bgef",
            "sample_selection":json.loads((opts.inputs/"selection.json").read_text()),"cases":cases}
    opts.receipt.write_text(json.dumps(report,indent=2)+"\n")


if __name__=="__main__":
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument("--inputs",type=lambda s:Path(s).resolve(),required=True)
    p.add_argument("--out",type=Path,required=True)
    p.add_argument("--guest",type=lambda s:Path(s).resolve(),required=True)
    p.add_argument("--java",default="java")
    p.add_argument("--jar",type=lambda s:Path(s).resolve())
    p.add_argument("--original",type=lambda s:Path(s).resolve())
    p.add_argument("--receipt",type=Path)
    p.add_argument("--prepare-only",action="store_true")
    args=p.parse_args()
    if not args.prepare_only and (not args.jar or not args.original or not args.receipt):
        p.error("Comparison requires --jar, --original and --receipt")
    main(args)
