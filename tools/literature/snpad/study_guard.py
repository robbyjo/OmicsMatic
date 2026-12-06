"""Recheck complete study heterozygosity tables on a subsequent packaged producer."""
import argparse
import csv
from hashlib import sha256
import json
from pathlib import Path
import subprocess


def run(args):
    args.out.mkdir(parents=True,exist_ok=False)
    results=[]
    for label,vcf,bed,expected in [
        ("P025-comparative-Vindija-masked-chr22",args.vindija_vcf,args.vindija_mask,args.vindija_summary),
        ("P045-regional-site-QUAL",args.p045/"filter-QUAL/filtered.vcf",None,args.p045/"summary-QUAL/heterozygosity.tsv"),
        ("P045-regional-genotype-GQ",args.p045/"filter-FORMAT_GQ/filtered.vcf",None,args.p045/"summary-FORMAT_GQ/heterozygosity.tsv")
    ]:
        output=args.out/label
        cmd=["java","-Xmx3g","-jar",args.jar,"snpad","heterozygosity","--vcf",vcf,"--out",output]
        if bed: cmd.extend(["--regions-bed",bed])
        subprocess.run(cmd,check=True)
        latest=(output/"heterozygosity.tsv").read_bytes()
        assert latest==expected.read_bytes()
        rows=list(csv.DictReader(latest.decode().splitlines(),delimiter="\t"))
        overall=next(r for r in rows if r["scope"]=="all")
        results.append(dict(case=label,table_rows=len(rows),entire_previous_table_byte_identical=True,
                            called_diploid=int(overall["called_diploid"]),heterozygous=int(overall["heterozygous"])))
    return dict(schema_version=1,status="PASS",original_study_producer=args.previous,
                jar_sha256=sha256(args.jar.read_bytes()).hexdigest(),cases=results)


if __name__=="__main__":
    p=argparse.ArgumentParser(description=__doc__)
    for arg in ("jar","vindija-vcf","vindija-mask","vindija-summary","p045","out"):
        p.add_argument("--"+arg,type=Path,required=True)
    p.add_argument("--previous",required=True)
    a=p.parse_args()
    res=run(a)
    with (a.out/"receipt.json").open("x") as f:
        json.dump(res,f,indent=2)
        f.write("\n")
