"""Rerun the released generator and PLINK2 from the installed private runtime, then compare seven scientific inputs."""
import argparse
import hashlib
import json
from pathlib import Path
from original_run import prepare


def sha(p):
    with p.open("rb") as stream: return hashlib.file_digest(stream,"sha256").hexdigest()


def main():
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument("--runtime",required=True,type=Path)
    p.add_argument("--refs",required=True,type=Path)
    p.add_argument("--baseline",required=True,type=Path)
    p.add_argument("--out",required=True,type=Path)
    a=p.parse_args();dest=a.out.absolute()
    prepare(dest,a.refs.resolve(strict=True),a.runtime.resolve(strict=True),False)
    paths=["partial.pheno"]+[f"partial.{k}.{s}" for k in (1,2) for s in ("causals",f"trait{k}.glm.linear","sumstats")]
    records={}
    for name in paths:
        observed=dest/name;first=a.baseline/name
        if observed.stat().st_size!=first.stat().st_size or sha(observed)!=sha(first):
            raise ValueError("Different normalized scientific input: "+name)
        records[name]=dict(bytes=observed.stat().st_size,sha256=sha(observed))
    summary=dict(status="PASS",comparison="Two independent full simulation, GWAS and summary conversions",identical=records)
    (dest/"comparison.json").write_text(json.dumps(summary,indent=2)+"\n")


if __name__=="__main__":
    main()
