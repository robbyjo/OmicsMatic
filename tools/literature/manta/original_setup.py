"""Restore the original released Manta 1.4.0 software and qualified human comparison inputs."""
import argparse
import gzip
import hashlib
import json
import os
from pathlib import Path
import shutil
import subprocess as sp
import tarfile
import urllib.request

TAG="a7eaafedd8bb67589b8ab3efa65fdc2c1caa7e79"
RELEASE={"manta-1.4.0.centos6_x86_64.tar.bz2":"e9547c0e0d503a2a148826f56891c321165d6f6c7d3ab678527e930f8e0aba41","manta-1.4.0.release_src.tar.bz2":"4f8f827485e3ad9a12318bfcbf62fa622263378767514eb938bc02ad5ad74f10"}
BASE="https://github.com/Illumina/manta/releases/download/v1.4.0/"
HUMAN="$HOME/.local/share/omicsmatic/study-results/delly/HCC1954/hcc1954-original-0bce364b532266bb.tar"
PANEL="$HOME/.local/share/omicsmatic/evidence/delly/hcc1954-phase3-normal-panel-20261208/study-results.tar"
REF="gs://fhs-data/joehanes/omicsmatic/references/delly/0.7.6/hg19.chr21.fa.gz#1796712933708928"

def sha(p):
    with p.open("rb") as f:return hashlib.file_digest(f,"sha256").hexdigest()

def license_evidence(rt):
    expected={"LICENSE.txt":"8ceb4b9ee5adedde47b31e975c1d90c73ad27b6b165a1dcd80c7c545eb65b903","COPYRIGHT.txt":"fa7f57f46c5600f14703ad9bfc11d3e5add8bf715c94a3e6cb34e344a22da336"}
    for name,digest in expected.items():assert sha(rt/"share"/name)==digest
    return expected

def restore(archive,digest,dest,names):
    path=Path(os.path.expandvars(archive));assert sha(path)==digest
    with tarfile.open(path) as tf:
        for member in names:
            assert tf.getmember(member).isfile()
            target=dest/Path(member).name
            if not target.exists():
                with target.open("xb") as out,tf.extractfile(member) as source:shutil.copyfileobj(source,out)
    return {Path(n).name:sha(dest/Path(n).name) for n in names}
def main():
    a=argparse.ArgumentParser();a.add_argument("root",type=Path);a.add_argument("--python2",type=Path,required=True);o=a.parse_args();os.umask(0o077);r=o.root.resolve()
    dst=r/"references";dst.mkdir(parents=True,exist_ok=True)
    for name,h in RELEASE.items():
        f=dst/name
        if not f.exists():urllib.request.urlretrieve(BASE+name,f)
        assert sha(f)==h
    rt=Path.home()/".local/opt/omicsmatic/manta/1.4.0";rt.parent.mkdir(parents=True,exist_ok=True)
    if not rt.exists():
        archive=next(iter(RELEASE))
        with tarfile.open(dst/archive) as tf:tf.extractall(rt.parent,filter="data")
        (rt.parent/"manta-1.4.0.centos6_x86_64").rename(rt)
    py=o.python2.resolve()
    assert sp.check_output([py,rt/"bin/configManta.py","--version"],stderr=sp.STDOUT,text=True).strip()=="1.4.0"
    alias=rt.parent/"python2.7"
    if not alias.exists():alias.symlink_to(py)
    assert alias.resolve()==py
    human=r/"human";human.mkdir(exist_ok=True)
    names=[f"human/HCC1954{s}_WGS_210.chr21.bam{end}" for s in ["T","N"] for end in ["",".bai"]]+["human/windows.bed"]
    inputs=restore(HUMAN,"35b93049393dfcfa211ec3e78646c8285e829677d419a3b55b2c04135278784b",human,names)
    normals=[f"alignments/{s}.bam{end}" for s in ["HG00096","HG00097"] for end in ["",".bai"]]
    inputs.update(restore(PANEL,"abc8db2e2258e7ac9b7db292a0ec7177c3d1550e54610c6a5a62e97ad22ec55c",human,normals))
    fa=human/"hg19.chr21.fa";gz=dst/"hg19.chr21.fa.gz"
    if not gz.exists():sp.run(["gcloud","storage","cp",REF,gz],check=True)
    assert sha(gz)=="1953ac4ea94b65885bb619bea88a9a0c5c3ad7a98302b3de71be319995c6f8e7"
    if not fa.exists():
        with gzip.open(gz,"rb") as a,fa.open("wb") as b:shutil.copyfileobj(a,b)
    assert sha(fa)=="33f1357172a6265bb6fb82c7368e7e7efca11c303ca2e6cc25d70f6b44c5821a"
    sp.run(["samtools","faidx",fa],check=True)
    with (human/"windows.bed.gz").open("wb") as out:sp.run(["bgzip","-c",human/"windows.bed"],stdout=out,check=True)
    sp.run(["tabix","-f","-p","bed",human/"windows.bed.gz"],check=True)
    (human/"normals.tsv").write_text("path\nHG00096.bam\nHG00097.bam\n")
    report=dict(status="PASS",tag=TAG,source=BASE,release_archives=RELEASE,license="GPL-3.0-or-later",binary_location="$HOME/.local/opt/omicsmatic/manta/1.4.0",config_sha256=sha(rt/"bin/configManta.py"),python2=sp.check_output([py,"--version"],stderr=sp.STDOUT,text=True).strip(),system_reference=REF,measured_inputs=inputs,cohort="Official TCGA Benchmark 4 HCC1954/HCC1954BL, independent public 10x assay of same cell line, two independent low-coverage Phase 3 participants")
    report["license_files"]=license_evidence(rt)
    (r/"ORIGINAL-RUNTIME.json").write_text(json.dumps(report,indent=2)+"\n")
if __name__=="__main__":main()
