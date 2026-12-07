"""Prepare the prespecified chromosome 22 GM12878/LCL benchmark from published human annotations."""
import argparse
import csv
import gzip
import hashlib
import json
from pathlib import Path
import urllib.request

PRED = "https://data.broadinstitute.org/scE2Gpredictions/GM12878/scE2G/pairs.E2G.scE2G_multiome.res.tsv.gz"
METHOD = "scE2G_multiome"


def digest(path):
    with path.open("rb") as f:
        return hashlib.file_digest(f,"sha256").hexdigest()


def panel(path,dest,cols):
    total=selected=0
    lcl=0
    with gzip.open(path,"rb") as src,gzip.open(dest,"wb") as out:
        header=src.readline().rstrip(b"\r\n").split(b"\t")
        idx=[header.index(c.encode()) for c in cols]
        chromosome=header.index(b"chr")
        tissue=header.index(b"tissue") if b"tissue" in header else None
        out.write(("\t".join(cols)+"\n").encode())
        for line in src:
            total+=1
            row=line.rstrip(b"\r\n").split(b"\t")
            if row[chromosome]!=b"chr22":
                continue
            if tissue is not None and row[tissue]==b"LCL":
                lcl+=1
            out.write(b"\t".join(row[i] for i in idx)+b"\n")
            selected+=1
    return dict(complete_source_rows=total,regional_rows=selected,regional_LCL_rows=lcl,
                complete_source_sha256=digest(path),regional_sha256=digest(dest))


def main():
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument("--predictions",type=Path,required=True)
    p.add_argument("--eqtl",type=Path,required=True)
    p.add_argument("--published",type=Path,required=True,help="The authors' fine_grained_analysis directory")
    p.add_argument("--out",type=Path,required=True)
    o=p.parse_args()
    o.out.mkdir(parents=True,exist_ok=True)
    if not o.predictions.exists():
        urllib.request.urlretrieve(PRED,o.predictions)
    pred=panel(o.predictions,o.out/"gm12878.chr22.tsv.gz",["chr","start","end","TargetGene","E2G.Score.qnorm"])
    eq=panel(o.eqtl,o.out/"eqtl.chr22.tsv.gz",["chr","start","end","varID_hg38","gene_hgnc","tissue","pip"])
    (o.out/"methods.tsv").write_text("method\tboolean\tinverse_predictor\tpred_name_long\tthreshold\tscore_col\tcolor\tgeneUniverse\n"+
        METHOD+"\tFALSE\tFALSE\tscE2G Multiome\t0.177\tE2G.Score.qnorm\t#792374\tunused\n")
    (o.out/"predictions.tsv").write_text("biosample\tGTExTissue\t"+METHOD+"\nGM12878\tLCL\tgm12878.chr22.tsv.gz\n")
    published={}
    for name in ("allMatchedEnrichments.tsv","allMatchedPredictionMetrics.tsv"):
        with (o.published/name).open() as f:
            rows=[r for r in csv.DictReader(f,delimiter="\t") if r["method"]==METHOD and r["Biosample"]=="GM12878" and r["GTExTissue"]=="LCL"]
        if not rows:
            raise ValueError("Missing matched published GM12878/-LCL records: "+name)
        published[name]=rows
    result=dict(status="PASS",chromosome="chr22",matched_tissue="LCL",biosample="GM12878",threshold=.177,
                annotation_source=PRED,annotation=pred,eqtl=eq,published_genomewide_anchors=published)
    (o.out/"panel.json").write_text(json.dumps(result,indent=2)+"\n")


if __name__=="__main__":
    main()
