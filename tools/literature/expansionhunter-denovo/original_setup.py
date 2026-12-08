"""Restore the exact Apache-licensed EHdn release and the published human chromosome 20 alignments."""
from concurrent.futures import ThreadPoolExecutor
import gzip
import hashlib
import json
import os
from pathlib import Path
import shutil
import subprocess as sp
import sys
import tarfile
import urllib.request

TAG="5a48ed8b6dceb8d772f702e239c5afede9d5108c"
ROOT=Path.home()/".local/opt/omicsmatic/expansionhunter-denovo/0.9.0"
EXE=ROOT/"bin/ExpansionHunterDenovo"
ARCHIVES={
    "binary.tgz":("https://github.com/Illumina/ExpansionHunterDenovo/releases/download/v0.9.0/ExpansionHunterDenovo-v0.9.0-linux_x86_64.tar.gz","966d0bfef2818ad97396e9ac93ef48ced05f317c65d84c9c37f9ee0e05d0417d"),
    "source.tgz":("https://codeload.github.com/Illumina/ExpansionHunterDenovo/tar.gz/"+TAG,"af29bb366f4c0fd937645a3d6388e89b2b6ed8e2a93081048138acd533d0bae9")}
CHR20="https://hgdownload.soe.ucsc.edu/goldenPath/hg19/chromosomes/chr20.fa.gz"
SAMPLES={s:("20120522" if s=="HG00096" else "20130415") for s in ["HG00096","HG00097","HG00099","HG00100","HG00101","HG00102"]}
M5="0dec9660ec1efaaf33281c0d5ea2560f"

def save(p,obj):p.write_text(json.dumps(obj,indent=2)+"\n")
def sha(file):
    with Path(file).open("rb") as f:return hashlib.file_digest(f,"sha256").hexdigest()
def fetch(url,path):
    if not path.exists():
        tmp=path.with_suffix(path.suffix+".partial");urllib.request.urlretrieve(url,tmp);tmp.replace(path)
    return path
def source(sample):
    name=f"{sample}.chrom20.ILLUMINA.bwa.GBR.low_coverage.{SAMPLES[sample]}.bam"
    return f"https://1000genomes.s3.amazonaws.com/phase3/data/{sample}/alignment/{name}"

def setup(r):
    os.umask(0o077);r.mkdir(mode=0o700,parents=True,exist_ok=True)
    for d in ["human","references"]: (r/d).mkdir(exist_ok=True)
    for name,(url,digest) in ARCHIVES.items():
        path=fetch(url,r/name);assert sha(path)==digest
        with tarfile.open(path) as tf:
            for m in tf:
                if not m.isfile():continue
                parts=Path(m.name).parts[1:];assert parts and ".." not in parts
                out=(ROOT if name=="binary.tgz" else r/"source").joinpath(*parts);out.parent.mkdir(parents=True,exist_ok=True)
                body=tf.extractfile(m).read()
                if out.exists():assert out.read_bytes()==body
                else:out.write_bytes(body);out.chmod(m.mode&0o755)
    with ThreadPoolExecutor(4) as ex:
        tasks=[ex.submit(fetch,source(s),r/"human"/source(s).split("/")[-1]) for s in SAMPLES]
        tasks.append(ex.submit(fetch,CHR20,r/"references/chr20.fa.gz"))
        for h in tasks:h.result()
    ref=r/"references/20.fa"
    with gzip.open(r/"references/chr20.fa.gz","rb") as src,ref.open("wb") as out:
        assert src.readline().strip()==b">chr20";out.write(b">20\n");shutil.copyfileobj(src,out)
    sp.run(["samtools","faidx",ref],check=True)
    dictionary=sp.check_output(["samtools","dict",ref],text=True);assert M5 in dictionary and "LN:63025520" in dictionary
    for sample in SAMPLES:
        bam=r/"human"/source(sample).split("/")[-1]
        sp.run(["samtools","quickcheck",bam],check=True)
        header=sp.check_output(["samtools","view","-H","--no-PG",bam],text=True)
        assert any("\tSN:20\t" in l and M5 in l for l in header.splitlines()) and ("\tSM:"+sample+"\t") in header
    save(r/"ORIGINAL-RUNTIME.json",dict(status="PASS",version="0.9.0",commit=TAG,license="Apache-2.0",release_archives={k:v[1] for k,v in ARCHIVES.items()},
        executable_sha256=sha(EXE),version_banner=sp.check_output([EXE,"--version"],stderr=sp.STDOUT,text=True).strip(),
        install="$HOME/.local/opt/omicsmatic/expansionhunter-denovo/0.9.0/bin/ExpansionHunterDenovo",
        human_bam_release="1000 Genomes Phase 3, complete producer-distributed chromosome 20 aligned-read BAMs, GBR, Illumina, low coverage.",
        human_input_count=len(SAMPLES),source_urls=[source(s) for s in SAMPLES],sequence_md5=M5,reference_bases=63025520,
        reference_source=CHR20,reference_alt_name="20",reference_md5_confirmed_in_each_source_BAM=True))
if __name__=="__main__":setup(Path(sys.argv[1]).resolve())
