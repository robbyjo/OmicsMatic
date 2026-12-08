"""Restore the GPLv3 binary and the public HG002 graph alignments and verify reference generations."""
from concurrent.futures import ThreadPoolExecutor
from pathlib import Path
import gzip
import hashlib
import json
import os
import shutil
import subprocess as sp
import sys
import tarfile
import urllib.request
PIN="7cd3be55cd67566d23d9272600e484edc72edbf8"
EXE=Path.home()/".local/opt/omicsmatic/reviewer/0.2.7/bin/REViewer"
RELEASE={"REViewer.gz":("https://github.com/Illumina/REViewer/releases/download/v0.2.7/REViewer-v0.2.7-linux_x86_64.gz","7b77536f6c3cda16e08f53eba44d3329bb9bc44356f04644a765b6fc79fdbd31"),"source.tgz":("https://codeload.github.com/Illumina/REViewer/tar.gz/"+PIN,"6ef22dc450446b56ecf4c5d2742011b9a614663ba7fb79715410245754efa423")}
HG=Path.home()/".local/share/omicsmatic/study-results/expansionhunter/original-20261208/hg002-eh5-75c4ab46f711414e.tar"
PROFILES=["HG002-seeking","HG002-streaming","HG002-cram","HG002-path","HG002-sex-default-control"]
LOCI=["AR","CACNA1A","CSTB","DMPK","GIPC1","HTT"]
def sha(f):
    with Path(f).open("rb") as raw:return hashlib.file_digest(raw,"sha256").hexdigest()
def save(p,v):p.write_text(json.dumps(v,indent=2)+"\n")
def restore_ref(task):
    d,ref=task;name=ref["object"].split("/")[-1];p=d/name
    if not p.exists():sp.run(["gcloud","storage","cp",ref["object"]+"#"+ref["generation"],p],check=True)
    assert sha(p)==ref["sha256"] and p.stat().st_size==ref["bytes"]
    return p
def setup(r,prior_refs):
    releases=r/"release";releases.mkdir(parents=True,exist_ok=True)
    for n,(url,h) in RELEASE.items():
        p=releases/n
        if not p.exists():urllib.request.urlretrieve(url,p)
        assert sha(p)==h
    with tarfile.open(releases/"source.tgz") as src:
        for member in src:
            if not member.isfile():continue
            parts=Path(member.name).parts;assert parts[0]=="REViewer-"+PIN and ".." not in parts
            p=r/"source"/Path(*parts[1:]);p.parent.mkdir(parents=True,exist_ok=True)
            b=src.extractfile(member).read()
            if p.exists():assert p.read_bytes()==b
            else:p.write_bytes(b)
    assert "GNU GENERAL PUBLIC LICENSE" in (r/"source/LICENSE.txt").read_text()
    b=gzip.decompress((releases/"REViewer.gz").read_bytes());EXE.parent.mkdir(parents=True,exist_ok=True)
    if EXE.exists():assert EXE.read_bytes()==b
    else:EXE.write_bytes(b);EXE.chmod(0o755)
    ver=sp.check_output([EXE,"--version"],stderr=sp.STDOUT,text=True).strip();assert ver=="REViewer v0.2.7"
    assert sha(HG)=="747f5cf64809930816438d08a115e168de69e73293cd2a17d8f3fdd602225421"
    inp=r/"inputs";inp.mkdir(exist_ok=True)
    with tarfile.open(HG) as tar:
        for n in ["human/catalog.json","human/truth-repeat.vcf.rows","human/truth-tier1.bed.rows","human/truth-small.json"]+[f"direct/{a}/{n}" for a in PROFILES for n in ["genotypes.vcf","genotypes_realigned.bam","genotypes.json"]]:
            p=inp/n;p.parent.mkdir(parents=True,exist_ok=True);body=tar.extractfile(n).read()
            if p.exists():assert p.read_bytes()==body
            else:p.write_bytes(body)
    for profile in PROFILES:
        d=inp/"direct"/profile;sorted_bam=d/"sorted.bam"
        if not sorted_bam.exists():sp.run(["samtools","sort","--no-PG","-o",sorted_bam,d/"genotypes_realigned.bam"],check=True)
        if not Path(str(sorted_bam)+".bai").exists():sp.run(["samtools","index",sorted_bam],check=True)
    refs=r/"references";refs.mkdir(exist_ok=True)
    tables=[v for v in json.loads(prior_refs.read_text())["references"] if v["object"].endswith(".fa.gz")]
    assert len(tables)==4
    with ThreadPoolExecutor(4) as pool:paths=list(pool.map(restore_ref,[(refs,v) for v in tables]))
    ref=refs/"genome.fa"
    if not ref.exists():
        with ref.open("wb") as f:
            for p in paths:
                with gzip.open(p,"rb") as chrom:shutil.copyfileobj(chrom,f)
    if not Path(str(ref)+".fai").exists():sp.run(["samtools","faidx",ref],check=True)
    save(r/"ORIGINAL-RUNTIME.json",dict(status="PASS",release="0.2.7",commit=PIN,license="GPL-3.0",third_party_notice="COPYRIGHT.txt",source_url=RELEASE["source.tgz"][0],release_binary_url=RELEASE["REViewer.gz"][0],executable_sha256=sha(EXE),install="$HOME/.local/opt/omicsmatic/reviewer/0.2.7/bin/REViewer",version_banner=ver,reference_contigs=[p.name.split(".")[0] for p in paths],samtools=sp.check_output(["samtools","--version"],text=True,errors="replace").splitlines()[0],previous_HG002_archive_sha256=sha(HG),scope="Five original ExpansionHunter 5.0.0 profiles for the measured public NIST HG002 genome. Four GRCh38 sequence references read back from their exact previously verified GCS generations."))
if __name__=="__main__":
    os.umask(0o077);setup(Path(sys.argv[1]).resolve(),Path(sys.argv[2]).resolve())
