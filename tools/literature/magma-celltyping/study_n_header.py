"""Check whether a MAGMA 1.10 constant-sample-size header discrepancy changes the fitted gene-property output."""
import argparse
from concurrent.futures import ThreadPoolExecutor
import hashlib
import json
import math
from pathlib import Path
import re
import subprocess


def body(path):
    text=path.read_text().splitlines(keepends=True)
    header=next((line.strip().split("=")[1].strip() for line in text if line.startswith("# MEAN_SAMPLE_SIZE")),None)
    genes=int(next(line.split("=")[1] for line in text if line.startswith("# TOTAL_GENES")))
    return genes,header,"".join(line for line in text if not line.startswith("# MEAN_SAMPLE_SIZE"))


def diagnose(a,factor,n):
    raw=a.genes/factor/"factor.genes.raw"
    dest=a.work/(factor+"-N5000.genes.raw")
    rows=0
    with raw.open() as source,dest.open("w") as out:
        for line in source:
            if line.startswith("#"):out.write(line);continue
            m=re.match(r"^((?:\S+\s+){6})(\S+)(\s+.*)$",line)
            if m is None or int(m.group(2))!=n:raise ValueError("Unexpected sample size")
            out.write(m.group(1)+"5000"+m.group(3)+"\n");rows+=1
    prefix=a.work/(factor+"-N5000")
    with (a.work/(factor+"-N5000.stdout")).open("w") as log:
        subprocess.run([str(a.magma),"--gene-results",str(dest),"--gene-covar",str(a.prepared/"gene-covariates.tsv"),
                        "--model","direction=pos","--out",str(prefix)],stdout=log,stderr=subprocess.STDOUT,check=True)
    g,printed,original=body(a.models/(factor+"-linear_positive.gsa.out"))
    g2,short,control=body(Path(str(prefix)+".gsa.out"))
    signed_sum=(n*g+2**31)%2**32-2**31
    if g!=g2 or short!="5000" or original!=control:raise ValueError("The constant-N perturbation changed output other than the displayed mean: "+factor)
    return dict(factor=factor,input_N=n,genes_in_raw=rows,regression_genes=g,upstream_displayed_mean=printed,constant_control_N=5000,
                control_displayed_mean=short,complete_non_mean_header_and_all_fit_rows_byte_identical=True,
                signed_32bit_sum_divided_by_genes=signed_sum/g,complete_fit_body_sha256=hashlib.sha256(original.encode()).hexdigest())


def main():
    parser=argparse.ArgumentParser(description=__doc__)
    for k in ("genes","prepared","magma","models","work","out"):parser.add_argument("--"+k,type=Path,required=True)
    a=parser.parse_args();a.work.mkdir(parents=True,exist_ok=True)
    with ThreadPoolExecutor(3) as group:result=list(group.map(lambda item:diagnose(a,*item),[("F2",127202),("F4",1637337),("P",2168621)]))
    a.out.write_text(json.dumps(result,indent=2)+"\n")
if __name__=="__main__":main()
