"""Restore public GRCh37 sources and rerun original BayesDel annotations using Ensembl VEP 115.2."""
import argparse
import csv
import gzip
import hashlib
import itertools
import json
import os
from pathlib import Path
import shutil
import subprocess
import urllib.request

REV = "45a35485281f17d39e0e86137c75a15ed85a8d8d"
SERVER = "https://ftp.ensembl.org/pub/grch37/release-115/"
FILES = {
    "BayesDel.pm": ("https://raw.githubusercontent.com/Ensembl/VEP_plugins/"+REV+"/BayesDel.pm",
                    "f953f6cddacb19cbb2a88a51034d2ced83e861c141ac9a01a7538e86f81e8baa"),
    "chr13.fa.gz": (SERVER+"fasta/homo_sapiens/dna/Homo_sapiens.GRCh37.dna.chromosome.13.fa.gz",
                    "5b45240a317f204f6024eee59d79cbb979f93442fbaec6417d22269ed5f041f4"),
    "chr13.gff3.gz": (SERVER+"gff3/homo_sapiens/Homo_sapiens.GRCh37.87.chromosome.13.gff3.gz",
                      "5ad08fbe8fa9705071f7a27ffeed15456148b3b5c0bdceaa74aeb5170ad8a52e"),
}


def sha(p):
    with p.open("rb") as f:
        return hashlib.file_digest(f,"sha256").hexdigest()


def restore(path):
    path.mkdir(mode=0o700)
    sources=[]
    for name,(url,expected) in FILES.items():
        dst=path/name
        with urllib.request.urlopen(url,timeout=120) as src,dst.open("xb") as out:
            shutil.copyfileobj(src,out)
        assert sha(dst)==expected
        sources.append(dict(name=name,url=url,bytes=dst.stat().st_size,sha256=expected))
    (path/"sources.json").write_text(json.dumps(dict(plugin_commit=REV,files=sources),indent=2))
    with gzip.open(path/"chr13.fa.gz","rb") as src,(path/"chr13.fa").open("xb") as out:
        shutil.copyfileobj(src,out)
    subprocess.run(["samtools","faidx",str(path/"chr13.fa")],check=True)
    with gzip.open(path/"chr13.gff3.gz","rt") as f:
        records=[line for line in f if line.startswith("13\t")]
    records.sort(key=lambda line:int(line.split("\t",4)[3]))
    with (path/"chr13.sorted.gff.gz").open("xb") as target:
        subprocess.run(["bgzip","-c"],input="".join(records).encode(),stdout=target,check=True)
    subprocess.run(["tabix","-p","gff",str(path/"chr13.sorted.gff.gz")],check=True)


def direct(work, source, vep, plugins):
    refs=work/"references"; dest=work/"direct"; dest.mkdir(mode=0o700)
    assert sha(plugins/"BayesDel.pm")==FILES["BayesDel.pm"][1]
    env=dict(os.environ,PATH=str(vep.parent)+os.pathsep+os.environ["PATH"])
    with (source/"queries.tsv").open() as f,(dest/"variants.vcf").open("x") as out:
        print("##fileformat=VCFv4.2\n##contig=<ID=13,length=115169878>\n#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO",file=out)
        data=csv.DictReader(f,delimiter="\t")
        for key,rows in itertools.groupby(data,key=lambda v:(v["chrom"],v["pos"],v["ref"])):
            chrom,pos,ref=key; group=list(rows)
            print(chrom,pos,group[0]["id"],ref,",".join(r["alt"] for r in group),".","PASS",".",sep="\t",file=out)
    for model in ("addAF","noAF"):
        cmd=[str(vep),"--species","homo_sapiens","--assembly","GRCh37","--format","vcf","--vcf",
             "--input_file",str(dest/"variants.vcf"),"--output_file",str(dest/("gff-"+model+".vcf")),
             "--fasta",str(refs/"chr13.fa"),"--gff",str(refs/"chr13.sorted.gff.gz"),"--dir_plugins",str(plugins),
             "--plugin","BayesDel,file="+str(source/("GRCh37-"+model+".tsv.gz")),
             "--fields","Allele,ALLELE_NUM,Feature,Consequence,BayesDel","--allele_number","--no_stats","--safe",
             "--warning_file",str(dest/(model+".warnings"))]
        subprocess.run(cmd,check=True,env=env)


if __name__=="__main__":
    p=argparse.ArgumentParser(description=__doc__)
    for key in ("new_work","author_slice_dir","vep","plugins"): p.add_argument(key,type=Path)
    a=p.parse_args(); work=a.new_work.resolve();work.mkdir(mode=0o700)
    restore(work/"references");direct(work,a.author_slice_dir.resolve(),a.vep.absolute(),a.plugins.resolve())
