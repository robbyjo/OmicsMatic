"""Restore released inputs, prepare 1000 Genomes human PLINK panels and verify original source files."""
import argparse,csv,hashlib,json,shutil,subprocess,zipfile
from pathlib import Path
import numpy as np

def call(args):
    subprocess.run(args,check=True)

def main():
    p=argparse.ArgumentParser(description=__doc__);p.add_argument("--work",required=True,type=Path);p.add_argument("--receipt",required=True,type=Path)
    a=p.parse_args();root=a.work;ref=root/"refs";ref.mkdir(exist_ok=True)
    restore=json.loads(a.receipt.read_bytes())["references"]
    names=("chr22.vcf.gz","samples.panel","map.zip")
    for entry in restore:
        name=entry["file"]
        if name not in names:continue
        file=ref/name
        if not file.exists():
            call(["gcloud","storage","cp",entry["uri"]+"#"+entry["generation"],str(file)])
        with file.open("rb") as f: assert hashlib.file_digest(f,"sha256").hexdigest()==entry["source_sha256"]
    with zipfile.ZipFile(ref/"map.zip") as z:
        member,=[m for m in z.namelist() if m.endswith("/plink.chr22.GRCh37.map") or m=="plink.chr22.GRCh37.map"]
        rows=[r.split() for r in z.read(member).decode().splitlines()]
    cm=[float(r[2]) for r in rows];bp=[int(r[3]) for r in rows]
    with (ref/"samples.panel").open() as f:samples=list(csv.DictReader(f,delimiter="\t"))
    for pop in ("CEU","FIN"):
        dest=root/pop;dest.mkdir(exist_ok=True)
        keep=dest/"keep";ids=[x["sample"] for x in samples if x["pop"]==pop];assert len(ids)==99
        keep.write_text("".join(f"0 {x}\n" for x in ids))
        prefix=dest/"genotypes"
        call(["plink2","--vcf",str(ref/"chr22.vcf.gz"),"--const-fid","0","--keep",str(keep),"--snps-only","just-acgt","--max-alleles","2","--maf",".01","--make-bed","--threads","2","--out",str(prefix)])
        bim=prefix.with_suffix(".bim")
        rows=[x.split() for x in bim.read_text().splitlines()]
        coords=np.interp([int(r[3]) for r in rows],bp,cm)
        with bim.open("w") as f:
            for row,g in zip(rows,coords):
                row[2]=f"{g:.9f}";f.write("\t".join(row)+"\n")
        print(pop,len(ids),len(rows),flush=True)

if __name__=="__main__":main()
