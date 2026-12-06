"""Build or verify the unmodified NanoSeq 3.5.5 original binaries and their Ubuntu x86-64 runtime."""
import argparse
import hashlib
import json
import os
from pathlib import Path
import platform
import shutil
import subprocess
import tarfile
from original_references import REV, obtain, SOURCES


def invoke(argv,cwd=None,env=None):
    return subprocess.check_output(list(map(str,argv)),cwd=cwd,env=env,stderr=subprocess.STDOUT,text=True)


def restore_source(archive,out):
    with tarfile.open(archive) as tar:
        tar.extractall(out,filter="data")
    return out/("NanoSeq-"+REV)


def install(refs,prefix,work):
    """Use a new, user-owned prefix. Matching system build dependencies must already be available."""
    if platform.machine()!="x86_64":raise ValueError("This pinned Ubuntu gzstream library requires x86_64")
    work.mkdir();prefix.mkdir(parents=True)
    src=restore_source(refs/"NanoSeq-3.5.5.tar.gz",work)
    gz=work/"gzstream"
    deb=next(refs.glob("libgzstream-dev_*.deb"))
    invoke(["dpkg-deb","-x",deb,gz])
    for part in ["include","lib","share/licenses/gzstream"]:(prefix/part).mkdir(exist_ok=True,parents=True)
    shutil.copyfile(gz/"usr/include/gzstream.h",prefix/"include/gzstream.h")
    shutil.copyfile(gz/"usr/lib/x86_64-linux-gnu/libgzstream.a",prefix/"lib/libgzstream.a")
    shutil.copyfile(gz/"usr/share/doc/libgzstream-dev/copyright",prefix/"share/licenses/gzstream/copyright")
    cache=src/"install_tmp";cache.mkdir()
    for origin,dest in [("libdeflate-v1.12.tar.gz","libdeflate.tar.gz"),("htslib-1.14.tar.bz2","htslib.tar.bz2")]:
        shutil.copyfile(refs/origin,cache/dest)
    for marker in ["libdeflateGet.success","htslibGet.success","gzstream.success"]:(cache/marker).touch()
    env=dict(os.environ,NANOSEQ_VERSION="3.5.5")
    with (work/"setup.log").open("xb") as log:
        subprocess.run(["bash","setup.sh",str(prefix)],cwd=src,env=env,stdout=log,stderr=subprocess.STDOUT,check=True)
    perl=work/"perl"
    for name in ["libfile-which-perl","libcapture-tiny-perl"]:
        invoke(["dpkg-deb","-x",next(refs.glob(name+"_*.deb")),perl])
        shutil.copytree(perl/"usr/share/doc"/name,prefix/"share/licenses"/name)
    shutil.copytree(perl/"usr/share/perl5",prefix/"lib/perl5",dirs_exist_ok=True)
    rlib=prefix/"lib/R";rlib.mkdir()
    r_env=dict(env,R_LIBS_USER=str(rlib))
    for package in ["epitools_0.5-10.1","deepSNV-1.58.0","segmented_2.3-0","seqinr_4.2-44"]:
        with (work/(package+".log")).open("xb") as log:
            subprocess.run(["R","CMD","INSTALL","-l",str(rlib),str(refs/(package+".tar.gz"))],
                           env=r_env,stdout=log,stderr=subprocess.STDOUT,check=True)
    for name,key,sub,real in [("Rscript","R_LIBS_USER","lib/R","/usr/bin/Rscript"),("perl","PERL5LIB","lib/perl5","/usr/bin/perl")]:
        script=prefix/"bin"/name
        script.write_text('#!/bin/sh\nroot=$(CDPATH= cd -- "$(dirname -- "$0")/.." && pwd)\nexport '+key+'="$root/'+sub+'${'+key+':+$'+key+'}"\nexec '+real+' "$@"\n')
        script.chmod(0o755)
    shutil.copyfile(src/"LICENSE",prefix/"share/licenses/NanoSeq-AGPL-3.0")


def main():
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument("--refs",required=True,type=Path);p.add_argument("--prefix",required=True,type=Path)
    p.add_argument("--work",required=True,type=Path);p.add_argument("--out",type=Path,required=True)
    p.add_argument("--install",action="store_true")
    a=p.parse_args();prefix=a.prefix.resolve();w=a.work.resolve();refs=a.refs.resolve();obtain(refs)
    w.mkdir(parents=True,exist_ok=True)
    if a.install:install(refs,prefix,w/"build")
    check=w/"official-tests";check.mkdir(parents=True)
    src=restore_source(refs/"NanoSeq-3.5.5.tar.gz",check)
    env=dict(os.environ,PREFIX=str(prefix),PATH=str(prefix/"bin")+":"+os.environ["PATH"],NANOSEQ_VERSION="3.5.5")
    tests={}
    for i,program in enumerate(["dsa","variantcaller","bamaddreadbundles","randomreadinbundle"],1):
        out=invoke(["bash","run"+str(i)],cwd=src/"test",env=env)
        if "Ok" not in out or "Failed!" in out:raise ValueError("Original source self-test failed: "+program)
        tests[program]={"fixture_driver":"test/run"+str(i),"exit":0,"expected_output_comparison":True}
    packages=["deepSNV","vcfR","GenomicRanges","Rsamtools","MASS","seqinr","epitools","data.table","gridExtra","grid","Biostrings"]
    probe='cat("R",as.character(getRversion()),sep="\\t");cat("\\n");for(x in c('+','.join(json.dumps(k) for k in packages)+')) cat(x,"\\t",packageDescription(x)$Version,"\\n",sep="")'
    r=dict(line.split("\t") for line in invoke([prefix/"bin/Rscript","--vanilla","-e",probe],env=env).strip().splitlines())
    ver=invoke([prefix/"bin/perl","-MFile::Which","-MCapture::Tiny","-e",'print "$File::Which::VERSION $Capture::Tiny::VERSION"'],env=env).strip()
    files=["bamaddreadbundles","randomreadinbundle","dsa","variantcaller","statistics","gridsearch","bamcov","runNanoSeq.py","indelCaller_step1.pl","indelCaller_step2.pl","indelCaller_step3.R","nanoseq_results_plotter.R","efficiency_nanoseq.pl","efficiency_nanoseq.R","variantcaller.R","tabix","bgzip","Rscript","perl"]
    hashes={k:hashlib.sha256((prefix/"bin"/k).read_bytes()).hexdigest() for k in files}
    for sub in ("perl","R","python"):
        for f in (src/sub).iterdir():
            if f.is_file() and f.name in hashes and hashes[f.name]!=hashlib.sha256(f.read_bytes()).hexdigest():raise ValueError("Upstream script differs")
    receipt=dict(status="PASS",source_version="3.5.5",source_revision=REV,source_license="AGPL-3.0",python_driver_embedded_version="3.5.4",
                 linux_machine=platform.machine(),original_tests=tests,binaries_and_scripts=hashes,
                 htslib="1.14",libdeflate="1.12",samtools=invoke(["samtools","--version-only"]).strip(),
                 bcftools=invoke(["bcftools","--version-only"]).strip(),r_packages=r,perl_module_versions=ver,
                 build_note="The release gzstream source URL returned 404. Used the static archive/header from checksum-verified Ubuntu libgzstream-dev, and the unmodified NanoSeq setup for all seven original executables.")
    with a.out.open("x") as f:json.dump(receipt,f,indent=2);f.write("\n")


if __name__=="__main__":main()
