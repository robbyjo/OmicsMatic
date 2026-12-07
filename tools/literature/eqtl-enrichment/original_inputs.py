"""Collect a reproducible three-chromosome test from the authors' public v7 eQTLs and BMMC prediction tables."""
import argparse
from concurrent.futures import ThreadPoolExecutor
import csv
import gzip
import hashlib
import json
from pathlib import Path
import requests

CHROMS={"chr19","chr21","chr22"}
BASE="https://data.broadinstitute.org/scE2Gpredictions/BMMC_22_Cell_Types/scE2G/pairs.E2G.scE2G_multiome.res.{}.tsv.gz"
KEEP=["chr","start","end","TargetGene","E2G.Score.qnorm","distance"]
EQTLPATH="eQTL_catalogue_v7.processed.PIP0.5.tsv.gz"

def digest(p):
    with p.open("rb") as f:return hashlib.file_digest(f,"sha256").hexdigest()

def gzip_text(output):
    import io
    stream=output.open("xb")
    return io.TextIOWrapper(gzip.GzipFile(filename="",mode="wb",fileobj=stream,mtime=0),encoding="utf-8",newline="")

def subset(source,out,columns,predicate):
    counts={"all_rows":0,"selected_rows":0}
    with gzip.open(source,"rt",encoding="utf-8",newline="") as src, gzip_text(out) as dst:
        r=csv.reader(src,delimiter="\t");header=next(r);ix={key:header.index(key) for key in columns}
        w=csv.writer(dst,delimiter="\t",lineterminator="\n");w.writerow(columns)
        for row in r:
            counts["all_rows"]+=1
            if predicate(row,header):
                w.writerow([row[ix[k]] for k in columns]);counts["selected_rows"]+=1
    if not counts["selected_rows"]:raise ValueError("Empty source slice")
    return dict(counts,source_bytes=source.stat().st_size,source_sha256=digest(source),path=out.name,bytes=out.stat().st_size,sha256=digest(out))

def main(root,eqtl):
    folder=root/"inputs";folder.mkdir(exist_ok=True)
    raw=root/"downloads";raw.mkdir(exist_ok=True)
    def pred(cell):
        url=BASE.format(cell);source=raw/(cell+".tsv.gz")
        if not source.exists():
            partial=source.with_suffix(".partial")
            with requests.get(url,stream=True,timeout=(30,180)) as resp, partial.open("wb") as f:
                resp.raise_for_status()
                for buf in resp.iter_content(1<<20):f.write(buf)
                expected=int(resp.headers["Content-Length"])
            if partial.stat().st_size!=expected:raise ValueError("Incomplete public prediction archive")
            partial.replace(source)
        result=subset(source,folder/(cell+".tsv.gz"),KEEP,lambda row,header:row[0] in CHROMS)
        return dict(result,source=url,cell=cell)
    with ThreadPoolExecutor(max_workers=2) as exe:preds=list(exe.map(pred,("B1_B","NK")))
    cols=["chr","start","end","varID_hg38","gene_hgnc","tissue","pip"]
    def select(row,header):
        return row[header.index("chr")] in CHROMS and row[header.index("tissue")] in ("B","NK")
    qtl=subset(eqtl,folder/"eqtl.tsv.gz",cols,select)
    (root/"input-provenance.json").write_text(json.dumps(dict(chromosomes=sorted(CHROMS),eqtl=qtl,predictions=preds),indent=2)+"\n")
if __name__=="__main__":
    p=argparse.ArgumentParser(description=__doc__);p.add_argument("--root",type=Path,required=True);p.add_argument("--eqtl",type=Path,required=True)
    a=p.parse_args();main(a.root,a.eqtl)
