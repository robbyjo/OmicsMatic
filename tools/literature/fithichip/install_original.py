#!/usr/bin/env python3
# SPDX-License-Identifier: GPL-3.0-or-later
"""Install pinned original FitHiChIP sources and optional isolated Linux dependencies."""
import argparse
import hashlib
import os
from pathlib import Path
import platform
import shutil
import subprocess
import sys
import tarfile
import tempfile
import urllib.request

RELEASES={
    "publication-era":("0ea1ac21be870908c672316ffbb630189dc6fae2","0f9f0cb342c6b5f30f7eed523bd7618f654c33a69e8fc49a4dc886a6401c6714"),
    "11.0":("d12860422a1e3bc9965220b1c7de78b0c88f7fa3","c1d75ede8d7dc8f09af06a31558aca61b9cca64f4ad37ba67854cfb5af81f638"),
}
HIC="de77ff9cc9dd927989e661f74454aeac24a61791"
HICSHA="859f175e90dfef4ddd19e880936131276f4eb407fdb86943dc03126c77945187"
SCHEMA=("https://genome.ucsc.edu/goldenPath/help/examples/interact/interact.as","32a1a53db52bb05b3679f71e590e9e50ca5d810682bd408e7da0de63e665bef1")
UBUNTU_FDRTOOL=(
    "https://archive.ubuntu.com/ubuntu/pool/universe/r/r-cran-fdrtool/r-cran-fdrtool_1.2.17-1_amd64.deb",
    "978b443c117abcd2e78b5525332f82fe155409facc3b99c346e970de043cf4be",
)
R_SOURCE={
    "fdrtool":("https://cran.r-project.org/src/contrib/Archive/fdrtool/fdrtool_1.2.17.tar.gz","3452601adbead9be4820794e3af2666f710fdf9b801186df565b80b43629c5dd"),
    "ragg":("https://cran.r-project.org/src/contrib/ragg_1.5.2.tar.gz","1dad21034a403e84a835c90260a1d9d8dc43c8d100f7fe63dd01d5e928b28f16"),
}


def checked(url,target,expected,supplied=None):
    src=supplied or target
    if not supplied:
        try:
            with urllib.request.urlopen(url,timeout=180) as remote,target.open("wb") as out:
                shutil.copyfileobj(remote,out)
        except OSError:
            if "/src/contrib/ragg_" not in url:
                raise
            with urllib.request.urlopen(url.replace("/src/contrib/","/src/contrib/Archive/ragg/"),timeout=180) as remote,target.open("wb") as out:
                shutil.copyfileobj(remote,out)
    h=hashlib.sha256()
    with src.open("rb") as f:
        for block in iter(lambda:f.read(1048576),b""):
            h.update(block)
    if h.hexdigest()!=expected:
        raise ValueError(f"Unexpected SHA-256 for {src.name}")
    return src


def extract(path,dest,keep):
    with tarfile.open(path) as source:
        for entry in source:
            pieces=Path(entry.name).parts[1:]
            if not pieces or ".." in pieces or not entry.isfile():
                continue
            rel=Path(*pieces)
            if not keep(rel.as_posix()):
                continue
            out=dest/rel
            out.parent.mkdir(parents=True,exist_ok=True)
            with source.extractfile(entry) as payload,out.open("xb") as stream:
                shutil.copyfileobj(payload,stream)
            out.chmod(0o755 if entry.mode & 0o111 else 0o644)


def main():
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument("--prefix",type=Path,required=True)
    p.add_argument("--release",choices=RELEASES,default="publication-era")
    p.add_argument("--source-archive",type=Path,help="Optional original GitHub tar.gz from the specified commit")
    p.add_argument("--interact-schema",type=Path,help="Optional pinned UCSC interact.as")
    p.add_argument("--source-only",action="store_true",help="Install pinned application sources and schema only")
    p.add_argument("--micromamba",type=Path,help="Create the pinned Linux x86-64 Python/MACS2/Cooler environment")
    p.add_argument("--install-r",action="store_true",help="Install missing R/Bioconductor prerequisites in the private prefix; repair graphics if required")
    a=p.parse_args()
    if sys.platform!="linux":
        raise ValueError("The original workflow requires Linux")
    prefix=a.prefix.resolve()
    prefix.mkdir(parents=True,exist_ok=False)
    src=prefix/"source";src.mkdir()
    pin,digest=RELEASES[a.release]
    with tempfile.TemporaryDirectory(prefix="fithichip-install-") as td:
        temp=Path(td)
        ar=checked("https://codeload.github.com/ay-lab/FitHiChIP/tar.gz/"+pin,temp/"source.tar.gz",digest,a.source_archive)
        extract(ar,src,lambda path:path in ("LICENSE","Release_Notes.txt","FitHiChIP_HiCPro.sh") or path.startswith(("src/","Analysis/")))
        schema=checked(SCHEMA[0],temp/"interact.as",SCHEMA[1],a.interact_schema)
        shutil.copyfile(schema,src/"interact.as")
        print("Original source:",src)
        if a.source_only:return
        env=os.environ.copy()
        rbin=shutil.which("R")
        rscript=shutil.which("Rscript")
        if not rbin or not rscript:
            raise ValueError("Install R and Rscript or configure their PATH first")
        bindir=prefix/"bin";bindir.mkdir()
        lib=prefix/"r-library";lib.mkdir()
        env.update(R_LIBS_USER=str(lib),OMP_NUM_THREADS="1",OPENBLAS_NUM_THREADS="1")
        if a.micromamba:
            if platform.machine().lower() not in ("x86_64","amd64"):
                raise ValueError("Dependency lock requires x86-64 Linux. Provide installed tools on other architectures")
            lock=Path(__file__).with_name("original-linux-64.lock")
            if hashlib.sha256(lock.read_bytes()).hexdigest()!="5a2c8ce265b730fe5ee4e7531d915bd0b6706e1e660db510b2062c90760f5f0f":
                raise ValueError("Missing or changed exact conda package lock")
            env["MAMBA_ROOT_PREFIX"]=str(temp/"mamba")
            runtime=prefix/"python-tools"
            subprocess.run([str(a.micromamba),"create","--no-rc","-y","-p",str(runtime),"-f",str(lock)],env=env,check=True)
            for name in ("python3","macs2","cooler","bedToBigBed"):
                (bindir/name).symlink_to(runtime/"bin"/name)
        for exe,original in (("R",rbin),("Rscript",rscript)):
            (bindir/exe).symlink_to(original)
        if a.release=="publication-era" and not shutil.which("HiC-Pro"):
            ar=checked("https://codeload.github.com/nservant/HiC-Pro/tar.gz/"+HIC,temp/"hicpro.tar.gz",HICSHA)
            extract(ar,prefix/"hicpro",lambda path:path in ("LICENSE","bin/HiC-Pro"))
            (bindir/"HiC-Pro").symlink_to(prefix/"hicpro/bin/HiC-Pro")
        env["PATH"]=str(bindir)+os.pathsep+env["PATH"]
        for name in ("python3","macs2","cooler","bedToBigBed","bedtools","samtools","bgzip","tabix"):
            if not shutil.which(name,path=env["PATH"]):
                raise ValueError(f"Missing {name}. Supply the corresponding system or --micromamba installation")
        if a.install_r:
            install=('options(repos=c(CRAN="https://cloud.r-project.org"));'
                     'p<-c("optparse","data.table","ggplot2");m<-p[!vapply(p,requireNamespace,logical(1),quietly=TRUE)];'
                     'if(length(m))install.packages(m,lib=Sys.getenv("R_LIBS_USER"));'
                     'b<-c("GenomicRanges","IRanges");m<-b[!vapply(b,requireNamespace,logical(1),quietly=TRUE)];'
                     'if(length(m)){if(!requireNamespace("BiocManager",quietly=TRUE))install.packages("BiocManager");'
                     'BiocManager::install(m,lib=Sys.getenv("R_LIBS_USER"),ask=FALSE,update=FALSE)}')
            subprocess.run([rscript,"--vanilla","-e",install],env=env,check=True)
            for name,expr in (("fdrtool",'stopifnot(requireNamespace("fdrtool",quietly=TRUE))'),
                              ("ragg",'ggplot2::ggsave(tempfile(fileext=".png"),ggplot2::ggplot(),width=1,height=1,units="in")')):
                if subprocess.run([rscript,"--vanilla","-e",expr],env=env,capture_output=True).returncode:
                    # R >= 4.5 removed the legacy Calloc macro used by the 1.2.17 source.
                    # Ubuntu's original binary calls the supported R allocator ABI.
                    modern=subprocess.run([rscript,"--vanilla","-e",
                        'quit(status=if(getRversion()>="4.5.0") 0L else 1L)'],env=env).returncode==0
                    ubuntu=Path("/etc/os-release").is_file() and any(
                        line.split("=",1)[1].strip('"')=="ubuntu"
                        for line in Path("/etc/os-release").read_text().splitlines() if line.startswith("ID="))
                    if name=="fdrtool" and modern and ubuntu and platform.machine()=="x86_64" and shutil.which("dpkg-deb"):
                        url,expected=UBUNTU_FDRTOOL
                        data=checked(url,temp/"fdrtool.deb",expected)
                        subprocess.run(["dpkg-deb","-x",str(data),str(temp/"ubuntu")],check=True)
                        shutil.copytree(temp/"ubuntu/usr/lib/R/site-library/fdrtool",lib/"fdrtool")
                    else:
                        url,expected=R_SOURCE[name]
                        data=checked(url,temp/url.rsplit("/",1)[1],expected)
                        subprocess.run([rbin,"CMD","INSTALL","--library="+str(lib),str(data)],env=env,check=True)
        check=('stopifnot(all(vapply(c("optparse","data.table","fdrtool","ggplot2","GenomicRanges","IRanges"),requireNamespace,logical(1),quietly=TRUE)));'
               'ggplot2::ggsave(tempfile(fileext=".png"),ggplot2::ggplot(),width=1,height=1,units="in")')
        subprocess.run([rscript,"--vanilla","-e",check],env=env,check=True)
        subprocess.run(["python3","-c","import networkx"],env=env,check=True)
        print(f"Use --source-dir {src} --bin-dir {bindir} --r-library {lib} --release {a.release}")


if __name__=="__main__":
    try:main()
    except (ValueError,OSError,subprocess.SubprocessError) as exc:
        print(f"SKIP3. FitHiChIP setup could not complete: {exc}. Use an existing compatible Linux installation or install these prerequisites before retrying in a new prefix. See docs/literature/fithichip/ORIGINAL.md.",file=sys.stderr)
        sys.exit(3)
