"""Summarize the phase separators and heterozygous calls present in the two public Armenian VCFs."""
import argparse
from collections import Counter
from hashlib import sha256
import json
from pathlib import Path
import subprocess


def summary(path):
    h=sha256()
    with path.open("rb") as stream:
        while block:=stream.read(1<<20):h.update(block)
    names=subprocess.check_output(["bcftools","query","-l",str(path)]).splitlines()
    process=subprocess.Popen(["bcftools","query","-f","%CHROM[ %GT]\\n",str(path)],stdout=subprocess.PIPE)
    samples=len(names);sites=Counter();genotypes=Counter()
    for line in process.stdout:
        label,*fields=line.split()
        assert len(fields)==samples
        sites[label.decode()]+=1
        genotypes.update(fields)
    if process.wait():raise RuntimeError("bcftools query failed")
    classes=Counter()
    for gt,n in genotypes.items():
        delim=b"|" if b"|" in gt else b"/"
        a,b=gt.split(delim)
        phase="phased" if delim==b"|" else "unphased"
        classes[phase]+=n
        if b"." not in (a,b) and a!=b:classes[phase+"_heterozygotes"]+=n
    assert samples==36 and sum(sites.values())*samples==classes["phased"]+classes["unphased"]
    return dict(filename=path.name,sha256=h.hexdigest(),samples=samples,sites=sum(sites.values()),
                chromosome_records=dict(sites),genotype_fields=dict(classes))


if __name__=="__main__":
    p=argparse.ArgumentParser(description=__doc__);p.add_argument("directory",type=Path);p.add_argument("receipt",type=Path)
    a=p.parse_args()
    r={str(n):summary(a.directory/(f"36_Armenian_{n}_biallelic.vcf.gz")) for n in [1000,500]}
    a.receipt.write_text(json.dumps(dict(status="PASS",figshare_doi="10.6084/m9.figshare.27277578",vcfs=r),indent=2)+"\n",encoding="utf8")
