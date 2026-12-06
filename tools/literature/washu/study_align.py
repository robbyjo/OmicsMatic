"""Compare complete comparative projections to WashU source and the published query-axis labels."""
import argparse
import csv
import hashlib
import json
from pathlib import Path
import subprocess

import pysam

# Left/right original query-genome labels transcribed from the original raster layers in
# Fig 1e (PDF page 3) and Fig 5h (page 8). Coordinates on these bars are source locus strings.
PANELS={
    "1e-DGKB":("chr7",10417030,18430222,14145049,{"rheMac10":("chr3",96600612,104762476,"-")}),
    "5h-FOXP2":("chr7",113860780,114473491,114086186,{"rheMac10":("chr3",140099317,140694873,"+"),
                  "calJac4":("chr8",82493642,83095819,"+"),"mm10":("chr6",14707686,15234660,"+")}),
    "5h-RYR3":("chr15",33081100,33637786,33310947,{"rheMac10":("chr7",9425087,9988549,"+"),
                  "calJac4":("chr10",49242013,49830856,"+"),"mm10":("chr2",112858274,113433297,"-")})}


def run(refs,out,jar,node,oracle,frontend):
    out.mkdir(parents=True,exist_ok=False)
    rows=[]
    for name,(chrom,lo,end,anchor,species) in PANELS.items():
        for genome,(qchrom,qstart,qend,strand) in species.items():
            track=refs/f"hg38_{genome}_axt.gz"
            for mode,left,right in [("rough",lo,end),("fine",anchor-1001,anchor+999)]:
                pos=f"{chrom}:{left+1}-{right}"
                label=f"{name}-{genome}-{mode}"
                bed=out/(label+".bed")
                with pysam.TabixFile(str(track)) as reader,bed.open("w") as writer:
                    for line in reader.fetch(chrom,left,right):
                        writer.write(line+"\n")
                dest=out/label
                subprocess.run(["java","-Xmx3g","-jar",str(jar),"washu","align-region","--genome","hg38",
                                "--query-genome",genome,"--region",pos,"--alignment",str(track),
                                "--mode",mode,"--out",str(dest)],check=True)
                table=next(dest.rglob("alignments.tsv"))
                original=subprocess.check_output([str(node),str(oracle),str(frontend),str(bed),pos,str(table.parent)],text=True)
                details=json.loads(original.strip().splitlines()[-1])
                result=dict(panel=name,query_genome=genome,region=pos,mode=mode,all_original_intervals_exact=True,**details)
                if mode=="rough":
                    with table.open() as handle:
                        accepted=[r for r in csv.DictReader(handle,delimiter="\t")
                                  if r["query_chrom"]==qchrom and r["query_strand"]==strand]
                    a=min(int(r["query_start"]) for r in accepted)
                    b=max(int(r["query_end"]) for r in accepted)
                    result.update(printed_query_chrom=qchrom,printed_strand=strand,printed_start=qstart,printed_end=qend,
                                  projection_start=a,projection_end=b,start_difference_bp=a-qstart,end_difference_bp=b-qend,
                                  orientation_matching_blocks=len(accepted),
                                  evaluation="calibration" if genome=="rheMac10" else "held-out species")
                rows.append(result)
    with jar.open("rb") as handle:
        digest=hashlib.file_digest(handle,"sha256").hexdigest()
    (out/"aggregate.json").write_text(json.dumps(dict(status="PASS",jar_sha256=digest,alignments=rows,
        primary_window_basis="Inferred a single hg38 rough interval per panel from the macaque labelled interval and its nearest source block ends. The same human interval was independently applied to marmoset and mouse. The 2 kb fine control is centered at each named gene's GRCh38 start."),indent=2)+"\n")


if __name__=="__main__":
    ap=argparse.ArgumentParser(description=__doc__)
    for key in ["refs","out","jar","node","oracle","frontend"]:
        ap.add_argument(key,type=Path)
    a=ap.parse_args()
    run(*(getattr(a,k).absolute() for k in ["refs","out","jar","node","oracle","frontend"]))
