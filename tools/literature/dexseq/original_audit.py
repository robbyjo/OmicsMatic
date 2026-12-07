"""Compare the archived Pasilla vignette output, raw count inputs and historical assay-factor contrast."""
import argparse
import csv
from decimal import Decimal
import gzip
import hashlib
import html
import io
import json
import math
from pathlib import Path
import re
import tarfile

def tab(path):
    with path.open() as f:return list(csv.DictReader(f,delimiter="\t"))

def byid(path):
    return {r["groupID"]+":"+r["featureID"]:r for r in tab(path)}

def printed(root):
    archived=root/"src/DEXSeq_1.58.0/DEXSeq/inst/doc/DEXSeq.html"
    bare=html.unescape(re.sub(r"<[^>]+>","",archived.read_text()))
    start=bare.index("DataFrame with 498 rows and 13 columns",bare.index("dxr1 = DEXSeqResults"))
    stop=bare.index("The description of each",start)
    section=bare[start:stop]
    direct=byid(root/"direct/pasilla/standard/results.tsv")
    counts={"numeric":0,"coordinate_fields":0,"displayed_read_counts":0}
    fields=[];rounded_exceptions=[]
    for line in section.splitlines():
        if not line.startswith("## "):continue
        items=line[3:].strip().split()
        if not items:continue
        if items[0]=="groupID":fields=["exonBaseMean","dispersion","stat"];continue
        if items[0]=="pvalue":fields=["pvalue","padj","treated","untreated"];continue
        if items[0].startswith("log2fold"):fields=["log2fold_untreated_treated"];continue
        if items[0]=="countData":fields=["counts"];continue
        if items[0] not in direct:continue
        row=direct[items[0]]
        if fields==["counts"]:
            for i,val in enumerate(items[1].split(":")[:3]):
                if float(val)!=float(row["countData."+["treated1fb","treated2fb","treated3fb"][i]]):raise ValueError("Published reads differ")
                counts["displayed_read_counts"]+=1
            continue
        if fields==["log2fold_untreated_treated"]:
            ch,a,b,strand=re.fullmatch(r"(.+):(\d+)-(\d+):([+-])",items[2]).groups()
            if [ch,a,b,strand]!=[row["genomicData."+k] for k in ("seqnames","start","end","strand")]:raise ValueError("Displayed coordinate differs")
            counts["coordinate_fields"]+=4
        vals=items[3:] if fields and fields[0]=="exonBaseMean" else items[1:]
        for col,value in zip(fields,vals):
            raw=Decimal(row[col]);shown=Decimal(value)
            tol=abs(Decimal(1).scaleb(shown.as_tuple().exponent))/2 if "." in value or "e" in value.lower() else Decimal(0)
            delta=abs(raw-shown)
            if delta>tol:rounded_exceptions.append(dict(feature=items[0],field=col,printed=value,recomputed=float(raw),absolute_error=float(delta)))
            counts["numeric"]+=1
    if counts!={"numeric":80,"coordinate_fields":40,"displayed_read_counts":30}:raise ValueError("Unexpected archived output layout")
    truth=json.loads((root/"direct/pasilla/standard/summary.json").read_text())
    expected=list(map(int,re.search(r"table \( dxr1\$padj < 0.1 \).*?FALSE\s+TRUE\s*##\s*(\d+)\s+(\d+)",bare,re.S).groups()))
    if expected!=[truth["finite_padj"]-truth["bins_at_fdr_10"],truth["bins_at_fdr_10"]]:raise ValueError("Published FDR calls differ")
    gene=int(re.search(r"numbOfGenes = sum\( perGeneQValue\(dxr\) < 0.1\).*?\[1\]\s+(\d+)",bare,re.S)[1])
    if gene!=truth["genes_at_fdr_10"]:raise ValueError("Published gene-level calls differ")
    return dict(cells=counts,within_printed_rounding=counts["numeric"]-len(rounded_exceptions),rounding_exceptions=rounded_exceptions,published_bin_counts=expected,published_gene_fdr10=gene)

def contrast(root):
    cols=["exonBaseMean","dispersion","stat","pvalue","padj","treated","untreated","log2fold_untreated_treated"]
    reports=[]
    for name in ("standard","covariate"):
        a=byid(root/"direct/pasilla"/name/"results.tsv")
        for obj in ("pasilla-matrix","pasilla-legacy"):
            b=byid(root/"direct"/obj/name/"results.tsv");report={}
            if a.keys()!=b.keys():raise ValueError("Gene/bin identity differs")
            for col in cols:
                num=missing=0;maximum=0.
                for key,v in a.items():
                    x,y=v[col],b[key][col]
                    if x=="NA" or y=="NA":
                        if x!=y:raise ValueError("Contrasts have unequal missingness")
                        missing+=1;continue
                    num+=1;maximum=max(maximum,abs(float(x)-float(y)))
                if obj=="pasilla-legacy" and maximum!=0:raise ValueError("Historically releveled model differs")
                report[col]=dict(finite=num,undefined=missing,max_absolute_error=maximum)
            reports.append(dict(profile=name,constructor=obj,comparison=report))
    return reports

def main(root,out,path):
    plans=[("pasilla","standard"),("pasilla","covariate"),("pasilla-matrix","standard"),("pasilla-matrix","covariate"),("airway","standard"),("airway","covariate"),("transcript","standard"),("transcript","unfiltered")]
    summaries=[json.loads((root/"direct"/d/k/"summary.json").read_text()) for d,k in plans]
    refs=[root/"direct"/d/k/name for d,k in plans for name in ("fit.rds","results.rds","results.tsv","size-factors.tsv","gene-qvalues.tsv","summary.json")]
    path.mkdir(parents=True,exist_ok=True);archive=path/"DEXSeq-three-experiments-v1.tar.gz"
    if not archive.exists():
        temp=archive.with_suffix(".part")
        with temp.open("xb") as f,gzip.GzipFile(filename="",mode="wb",fileobj=f,mtime=0) as gz,tarfile.open(fileobj=gz,mode="w") as tar:
            for p in refs:
                b=p.read_bytes();item=tarfile.TarInfo(p.relative_to(root/"direct").as_posix());item.size=len(b);item.mode=0o600;tar.addfile(item,io.BytesIO(b))
        temp.chmod(0o600);temp.replace(archive)
    with tarfile.open(archive) as t:
        if len(t.getmembers())!=len(refs):raise ValueError("Incomplete science archive")
        for f in refs:
            if t.extractfile(f.relative_to(root/"direct").as_posix()).read()!=f.read_bytes():raise ValueError("Scientific model retention mismatch")
    data=dict(status="PASS",published_vignette=printed(root),source_contrasts=contrast(root),fits=summaries,
              inputs={d:json.loads((root/"direct"/d/"input.json").read_text()) for d in ("pasilla","airway","transcript")},
              airway_alignment_counts=json.loads((root/"airway-counting/reads.json").read_text()),retained_scientific_archive=dict(alias="$DEXSEQ_RESULTS/"+archive.name,bytes=archive.stat().st_size,sha256=hashlib.sha256(archive.read_bytes()).hexdigest(),members=len(refs),all_read_back=True))
    out.write_text(json.dumps(data,indent=2,allow_nan=False)+"\n")
if __name__=="__main__":
    p=argparse.ArgumentParser(description=__doc__);p.add_argument("--root",type=Path,required=True);p.add_argument("--out",type=Path,required=True)
    p.add_argument("--retained",type=Path,default=Path.home()/".local/share/omicsmatic/dexseq/pasilla-airway-cummerbund")
    a=p.parse_args();main(a.root.resolve(),a.out,a.retained)
