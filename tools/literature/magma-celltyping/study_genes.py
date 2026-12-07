"""Run the P035 factor GWAS gene analyses using the published factor-specific implied sample sizes."""
import argparse
from concurrent.futures import ThreadPoolExecutor
import csv
import gzip
import hashlib
import json
from pathlib import Path
import shutil
import subprocess
import zipfile

FACTORS={"F1":("F1_CompulsiveDisorders_2025",54100),"F2":("F2_SchizophreniaBipolar_2025",127202),
         "F3":("F3_Neurodevelopmental_2025",84760),"F4":("F4_Internalizing_2025",1637337),
         "F5":("F5_SubstanceUse_2025",313395),"P":("PFactor_2025",2168621)}
LD_MD5="b1d7683fad0b02a9b3e5c192b5e2a9c3"


def run(args,factor):
    stem,n=FACTORS[factor]
    prefix=args.work/factor
    prefix.mkdir(exist_ok=True)
    src=args.refs/(stem+".tsv.gz")
    formatted=prefix/"formatted.tsv"
    head=["SNP","CHR","BP","MAF","A1","A2","BETA","SE","P","Q_P"]
    with gzip.open(src,"rt") as source, formatted.open("w") as out:
        reader=csv.reader(source,delimiter="\t")
        if next(reader)!=head:raise ValueError("Unexpected GWAS header")
        out.write("SNP\tCHR\tBP\tP\n")
        num=0
        for row in reader:
            if len(row)!=len(head) or not 0<=float(row[8])<=1:raise ValueError("Invalid GWAS record")
            out.write("\t".join((row[0],row[1],row[2],row[8]))+"\n")
            num+=1
    out=prefix/"factor"
    cmd1=[str(args.magma),"--annotate","window=35,10","--snp-loc",str(formatted),"--gene-loc",
          str(args.refs/"NCBI37.3.gene.loc"),"--out",str(out)]
    cmd2=[str(args.magma),"--bfile",str(args.work/"ld"/"g1000_eur"),"synonym-dup=skip","--pval",str(formatted),
          "N="+str(n),"use=SNP,P","duplicate=drop","--gene-annot",str(out)+".genes.annot","--out",str(out)]
    for step,cmd in enumerate((cmd1,cmd2),1):
        with (prefix/("step"+str(step)+".log")).open("w") as log:subprocess.run(cmd,stdout=log,stderr=subprocess.STDOUT,check=True)
    result=Path(str(out)+".genes.out")
    with result.open() as inp:
        header=next(inp).split()
        count=sum(1 for r in inp if r.strip())
    if count<16000:raise ValueError("Unexpected number of genes")
    return dict(factor=factor,n=n,input_rows=num,tested_genes=count,header=header,sha256=hashlib.sha256(result.read_bytes()).hexdigest())


def main():
    p=argparse.ArgumentParser(description=__doc__)
    for name in ("refs","work","magma","out"):p.add_argument("--"+name,type=Path,required=True)
    p.add_argument("--jobs",type=int,default=3)
    a=p.parse_args();a.refs=a.refs.resolve();a.work=a.work.resolve();a.magma=a.magma.resolve()
    a.work.mkdir(parents=True,exist_ok=True)
    ld=a.work/"ld";ld.mkdir(exist_ok=True)
    archive=a.refs/"g1000_eur.zip"
    with archive.open("rb") as f:
        if hashlib.file_digest(f,"md5").hexdigest()!=LD_MD5:raise ValueError("Unexpected LD archive")
    with zipfile.ZipFile(archive) as z:
        names=["g1000_eur."+s for s in ("bed","bim","fam","synonyms")]
        for name in names:
            target=ld/name
            if not target.exists():
                with z.open(name) as src,target.open("xb") as dest:shutil.copyfileobj(src,dest,1024*1024)
    with ThreadPoolExecutor(a.jobs) as ex:result=list(ex.map(lambda factor:run(a,factor),("F2","F4","P","F1","F3","F5")))
    a.out.write_text(json.dumps(result,indent=2)+"\n")

if __name__=="__main__":main()
