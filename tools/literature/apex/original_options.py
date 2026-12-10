#!/usr/bin/env python3
"""Exercise original APEX dosage, rank transforms, region, model cap and ACAT entry on public GEUVADIS."""
import argparse
import gzip
import json
import subprocess
from pathlib import Path

from original_geuvadis import CIS, compare, run, sha, table


def add_dosages(vcf,dest):
    variants=0
    with gzip.open(vcf,"rt") as src, dest.open("wb") as f:
        with subprocess.Popen(["bgzip","-c"],stdin=subprocess.PIPE,stdout=f) as bgzip:
            for line in src:
                if line.startswith("#CHROM"):
                    bgzip.stdin.write(b'##FORMAT=<ID=DS,Number=A,Type=Float,Description="ALT count from the observed diploid GT">\n')
                if line.startswith("#"):
                    bgzip.stdin.write(line.encode())
                    continue
                r=line.rstrip("\n").split("\t")
                assert r[8]=="GT" and "," not in r[4]
                r[8]="GT:DS"
                for i in range(9,len(r)):
                    gt=r[i].replace("|","/").split("/")
                    assert len(gt)==2 and set(gt)<=set("01.")
                    count="." if "." in gt else str(sum(int(g) for g in gt))
                    r[i]+=":"+count
                bgzip.stdin.write(("\t".join(r)+"\n").encode())
                variants+=1
            bgzip.stdin.close()
            if bgzip.wait():raise ValueError("bgzip failed")
    subprocess.run(["tabix","-p","vcf",dest],check=True)
    return variants


def main():
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument("phase",choices=["direct","verify"])
    for field in ("apex","inputs","baseline","work"):
        p.add_argument("--"+field,type=Path,required=True)
    p.add_argument("--jar",type=Path)
    p.add_argument("--jar-sha256")
    p.add_argument("--receipt",type=Path)
    a=p.parse_args()
    work=a.work.resolve(); group=a.inputs.resolve()/"A";baseline=a.baseline.resolve()
    exe=a.apex.resolve();vcf=work/"genotype-with-DS.vcf.gz"
    prefix=",".join(str(baseline/key/"cohort") for key in ["A","B"])
    studies=work/"cohorts.tsv"
    if a.phase=="direct":
        work.mkdir()
        assert add_dosages(group/"geno.vcf.gz",vcf)==468
        studies.write_text("study\tprefix\n"+"".join(f"{g}\t{baseline/g/'cohort'}\n" for g in ["A","B"]))
    elif not a.jar or sha(a.jar)!=a.jar_sha256 or not a.receipt or a.receipt.exists():
        p.error("Supply the qualified JAR with its verified digest and a new receipt")
    results={}
    for mode in ["dosage","rank-and-region","one-signal","acat-entry"]:
        dest=work/(mode+"-direct")
        output=work/(mode+"-packaged")
        cis=mode in ["dosage","rank-and-region"]
        if cis:
            field="DS" if mode=="dosage" else "GT"
            args=["--vcf",vcf,"--field",field]
            switches=["--rankNormal","--rankNormal-resid","--region","18:1-1000000"] if mode=="rank-and-region" else []
            direct=[exe,"cis","--bed",group/"expression.bed.gz","--cov",group/"cov.tsv","--long",*args,*switches,
                    "--out",dest/"cohort"]
            flags=["cis-original","--expression",group/"expression.bed.gz","--covariates",group/"cov.tsv",*args]
            if mode=="rank-and-region":flags+=["--rank-normal","--rank-normal-residuals","--region","18:1-1000000"]
        else:
            switches=["--max-model","1","--use-marginal-pval"] if mode=="one-signal" else []
            direct=[exe,"meta","--sumstats",prefix,"--stepwise","--weights","IVW-0","--pvalue","1e-5",
                    "--rsq","0.7",*switches,"--out",dest/"meta"]
            flags=["stepwise-original","--cohorts",studies,"--pvalue","1e-5","--rsq","0.7",
                   *(["--max-model","1"] if mode=="one-signal" else ["--acat-threshold"])]
        if a.phase=="direct":
            dest.mkdir()
            run([*direct,"--threads","1","--window","1000000"],dest/"process.log")
            continue
        run(["java","-jar",a.jar.resolve(),"apex-qtl",*flags,"--apex",exe,"--out",output],work/(mode+".log"))
        names=["cohort"+s for s in CIS] if cis else ["meta.cis_meta.stepwise.tsv"]
        files={n:compare(dest/n,output/n) for n in names}
        rows=table(output/("cohort.cis_long_table.txt.gz" if cis else names[0]))
        results[mode]={"files":files,"rows":len(rows),"genes":len({r["gene"] for r in rows})}
        if mode=="dosage":
            results[mode]["raw_allele_count_vs_integer_dosage"]=compare(baseline/"A"/"cohort.cis_long_table.txt.gz",
                                                                         output/"cohort.cis_long_table.txt.gz")
    if a.phase=="verify":
        a.receipt.write_text(json.dumps({"source_release":"study-era 2023","upstream_executable_sha256":sha(exe),
                "packaged_jar_sha256":sha(a.jar),"results":results},indent=2)+"\n")


if __name__=="__main__":
    main()
