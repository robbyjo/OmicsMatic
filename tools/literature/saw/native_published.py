"""Check the public mouse-kidney binned GEF against the native calculation on an aligned rectangle."""
import argparse
import csv
import json
from pathlib import Path

import h5py
import numpy as np

from native_compare import native_table, run, sha
from native_prepare import gem


BOUNDS=(12000,12400,13000,13400)
BINS=(50,100)


def expression(group):
    genes=group["gene"][:]
    stop=genes["offset"].astype(np.int64)+genes["count"].astype(np.int64)
    ds=group["expression"]
    assert stop[-1]==len(ds)==len(group["exon"])
    x0,x1,y0,y1=BOUNDS
    for begin in range(0,len(ds),1<<20):
        rows=ds[begin:begin+(1<<20)]
        x,y=rows["x"],rows["y"]
        chosen=np.flatnonzero((x>=x0)&(x<x1)&(y>=y0)&(y<y1))
        if len(chosen)==0:
            continue
        exon=group["exon"][begin:begin+len(rows)]
        ids=np.searchsorted(stop,begin+chosen,side="right")
        for j,k in zip(chosen,ids):
            yield (genes["gene"][k].decode(),int(x[j]),int(y[j]),int(rows["count"][j]),int(exon[j]))


def prepare(path,out):
    out.mkdir(parents=True,exist_ok=False)
    report={"source_sha256":sha(path),"source_bytes":path.stat().st_size,"bounds":list(BOUNDS),"cases":{}}
    x0,x1,y0,y1=BOUNDS
    with h5py.File(path) as source:
        report["published_writer"]=list(map(int,source.attrs["geftool_ver"]))
        raw=source["geneExp/bin1"]
        report["full_source_gene_count"]=len(raw["gene"])
        report["full_source_bin1_rows"]=len(raw["expression"])
        picked=list(expression(raw))
        assert len(picked)>1000
        report["region_bin1_rows"]=len(picked)
        report["region_source_mids"]=sum(r[3] for r in picked)
        gem(out/"published.gem.gz",(0,0),picked)
        for b in BINS:
            g=source[f"geneExp/bin{b}"]
            expected=sorted(expression(g))
            with (out/f"expression{b}.tsv").open("w") as f:
                csv.writer(f,delimiter="\t",lineterminator="\n").writerows(expected)
            whole=source[f"wholeExp/bin{b}"]
            counts=whole[x0//b:x1//b,y0//b:y1//b]
            exons=source[f"wholeExpExon/bin{b}"][x0//b:x1//b,y0//b:y1//b]
            with (out/f"whole{b}.tsv").open("w") as f:
                w=csv.writer(f,delimiter="\t",lineterminator="\n")
                for x,y in np.ndindex(counts.shape):
                    r=counts[x,y]
                    if int(r["genecount"]) or int(r["MIDcount"]) or int(exons[x,y]):
                        w.writerow((x0+b*x,y0+b*y,int(r["MIDcount"]),int(r["genecount"]),int(exons[x,y])))
            report["cases"][str(b)]={"published_gene_bin_rows_full":len(g["expression"]),"gene_bin_rows_in_region":len(expected),
                "genes_in_region":len({r[0] for r in expected}),"occupied_bins":int(np.count_nonzero(counts["genecount"]))}
    (out/"selection.json").write_text(json.dumps(report,indent=2)+"\n")


def verify(opts):
    opts.out.mkdir(parents=True,exist_ok=False)
    report=json.loads((opts.inputs/"selection.json").read_text())
    for b in BINS:
        result=opts.out/f"bin{b}"
        run([opts.java,"-Xmx2g","-jar",opts.jar,"saw","bin-expression","--gem",opts.inputs/"published.gem.gz",
             "--bin-size",b,"--out",result],opts.out)
        for target,columns,header in [
            ("expression",("geneID","x","y","MIDCount","ExonCount"),"gene-expression.tsv"),
            ("whole",("x","y","MIDCount","geneCount","ExonCount"),"whole-expression.tsv")]:
            with (opts.inputs/f"{target}{b}.tsv").open() as f:
                expected=sorted(tuple(row) for row in csv.reader(f,delimiter="\t"))
            observed=sorted(tuple(row[c] for c in columns) for row in native_table(result/header))
            assert observed==expected,(b,target,len(observed),len(expected))
            report["cases"][str(b)][target+"_all_keys_and_values_equal"]=True
    report.update(status="PASS",jar_sha256=sha(opts.jar))
    opts.receipt.write_text(json.dumps(report,indent=2)+"\n")


if __name__=="__main__":
    p=argparse.ArgumentParser(description=__doc__)
    sub=p.add_subparsers(required=True,dest="action")
    a=sub.add_parser("prepare");a.add_argument("--source",type=Path,required=True);a.add_argument("--out",type=Path,required=True)
    a=sub.add_parser("check")
    for opt in ["inputs","out","jar","receipt"]:a.add_argument("--"+opt,type=lambda v:Path(v).resolve(),required=True)
    a.add_argument("--java",default="java")
    op=p.parse_args()
    if op.action=="prepare":
        prepare(op.source,op.out)
    else:
        verify(op)
