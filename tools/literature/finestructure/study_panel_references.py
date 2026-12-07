"""Store and fully read back chromosome panels from the 20130502 1000 Genomes release."""
import argparse
from concurrent.futures import ThreadPoolExecutor
import json
from pathlib import Path
import sys

# Reuse the previous study's preconditioned public-reference writer and full byte readback.
sys.path.insert(0,str(Path(__file__).resolve().parents[1]))
from admixtools.study_references import store


def main():
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument("references",type=Path)
    p.add_argument("output",type=Path)
    a=p.parse_args()
    release="https://ftp.1000genomes.ebi.ac.uk/vol1/ftp/release/20130502/"
    gcs="gs://fhs-data/joehanes/omicsmatic/references/finestructure/p180-phase-v1/"
    args=[]
    for chrom in [1,4,15]:
        for suffix in [".vcf.gz",".vcf.gz.tbi"]:
            filename=f"phase3-chr{chrom}"+suffix
            source=f"ALL.chr{chrom}.phase3_shapeit2_mvncall_integrated_v5b.20130502.genotypes"+suffix
            args.append((a.references/filename,dict(chromosome=chrom,provider="International Genome Sample Resource, Phase 3 20130502",source_url=release+source),gcs+filename,None,None))
    with ThreadPoolExecutor(max_workers=3) as pool:
        records=list(pool.map(store,args))
    if not all(r["full_generation_readback_verified"] and r["generation"] for r in records):
        raise ValueError("Reference generations incomplete")
    a.output.write_text(json.dumps(dict(status="PASS",objects=records,bytes=sum(r["bytes"] for r in records)),indent=2)+"\n",encoding="utf8",newline="\n")


if __name__=="__main__":
    main()
