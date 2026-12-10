"""Compare combined scores with R and population-specific index variants with PLINK 2."""
import argparse
import csv
import hashlib
import json
import subprocess
from pathlib import Path

def read(path):
    with path.open() as f: return list(csv.DictReader(f,delimiter="\t"))
def digest(path):
    with path.open("rb") as f: return hashlib.file_digest(f,"sha256").hexdigest()

def main():
    ap=argparse.ArgumentParser(description=__doc__)
    for k in ["jar","panel","oracle","out"]:ap.add_argument(k,type=Path)
    ap.add_argument("target",choices=["EAS","AFR","AMR","EUR"])
    ap.add_argument("window",type=int)
    a=ap.parse_args()
    a.out.mkdir()
    prefix=a.panel/a.target
    java=a.out/"java"
    plink=a.out/"plink"
    cmd=["java","-Xmx2g","-jar",str(a.jar),"temr","select-instruments","--associations",str(a.panel/"selection.tsv"),
         "--populations","EAS,AFR,AMR,EUR","--target",a.target,"--bfile",str(prefix),"--window-kb",str(a.window),
         "--build","GRCh37","--scale","neglog10","--out",str(java)]
    subprocess.run(cmd,check=True)
    opt=["plink2","--bfile",str(prefix),"--threads","2","--clump",str(a.oracle),"--clump-p1","1",
         "--clump-p2","1","--clump-kb",str(a.window),"--clump-r2","0.009999999999999998","--out",str(plink)]
    subprocess.run(opt,check=True,stdout=subprocess.DEVNULL)
    original=read(a.oracle)
    native=read(java/"ranking.tsv")
    lookup={r["snp"]:r for r in native}
    assert set(lookup)=={r["ID"] for r in original}
    max_z=max(abs(float(r["sum_unsigned_z"])-float(lookup[r["ID"]]["sum_unsigned_z"])) for r in original)
    max_logp=max(abs(float(r["combined_neglog10_p"])-float(lookup[r["ID"]]["combined_neglog10_p"])) for r in original)
    rank_order=[r["ID"] for r in original]==[r["snp"] for r in native]
    pset={r["ID"] for r in read(plink.with_suffix(".clumps"))}
    jset={r["snp"] for r in read(java/"instruments.tsv")}
    result={"target":a.target,"window_kb":a.window,"jar_sha256":digest(a.jar),"ranked":len(native),
            "max_abs_z":max_z,"max_abs_neglog10_p":max_logp,"rank_order_equal":rank_order,
            "native_leads":len(jset),"plink_leads":len(pset),"shared_leads":len(jset & pset),
            "native_only":sorted(jset-pset),"plink_only":sorted(pset-jset),
            "java_instruments_sha256":digest(java/"instruments.tsv"),"oracle_sha256":digest(a.oracle)}
    (a.out/"comparison.json").write_text(json.dumps(result,indent=2)+"\n")
    if max_z>1e-9 or max_logp>1e-7: raise ValueError("Combined probabilities exceed R comparison tolerances")

if __name__=="__main__":main()
