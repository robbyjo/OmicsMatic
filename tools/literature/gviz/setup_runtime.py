"""Install source-pinned Gviz into a private R library and verify actual plotTracks rendering."""
import argparse
import json
import os
from pathlib import Path
import shlex
import shutil
import subprocess
import sys
from tempfile import TemporaryDirectory

from references import ASSETS, verify

PACKAGES={"1.38.4":["Gviz_1.38.4.tar.gz"],
          "1.46.1":["Gviz_1.46.1.tar.gz","InteractionSet_1.30.0.tar.gz","GenomicInteractions_1.36.0.tar.gz"]}


def bind(home,rscript):
    bindir=home/"bin"
    bindir.mkdir(exist_ok=True)
    wrapper=bindir/"Rscript"
    wrapper.write_text('#!/bin/sh\nset -eu\nbase=$(CDPATH= cd -- "$(dirname -- "$0")/.." && pwd -P)\n'
                       'export R_LIBS="$base/library${R_LIBS:+:$R_LIBS}"\nexec '+shlex.quote(str(rscript))+' "$@"\n')
    wrapper.chmod(0o755)


def probe(home,version):
    exe=home/"bin/Rscript"
    if not exe.is_file():
        raise FileNotFoundError("Restore the pinned archives and run setup_runtime.py --install --sources DIR first.")
    flags=[ASSETS[n]["package"]+"="+ASSETS[n]["version"] for n in PACKAGES[version]]
    script="""args=commandArgs(TRUE); lib=normalizePath(args[1]); for(arg in args[-1]){
        f=strsplit(arg,"=",fixed=TRUE)[[1]]; stopifnot(requireNamespace(f[1],quietly=TRUE),
            as.character(packageVersion(f[1]))==f[2],normalizePath(find.package(f[1]))==file.path(lib,f[1]))}
        f=tempfile(fileext=".png"); png(f,width=420,height=260,type="cairo")
        Gviz::plotTracks(list(Gviz::GenomeAxisTrack(),Gviz::AnnotationTrack(start=20,end=30,
         chromosome="chr1",genome="hg19",name="fixture")),chromosome="chr1",from=1,to=50)
        grDevices::dev.off(); stopifnot(file.info(f)$size>500); unlink(f); cat(R.version.string,"\\n")"""
    proc=subprocess.run([exe,"--vanilla","-e",script,str(home/"library"),*flags],text=True,capture_output=True,timeout=180)
    if proc.returncode:
        raise RuntimeError(proc.stderr[-3000:])
    return {"Gviz":version,"packages":flags,"source_sha256":{n:ASSETS[n]["sha256"] for n in PACKAGES[version]},
            "R":proc.stdout.splitlines()[-1].strip(),"plotTracks_png_verified":True}


def install(args):
    home=(args.home or Path.home()/".local/opt/omicsmatic/gviz"/args.version).absolute()
    if home.is_symlink():
        raise ValueError("Choose a non-symlink installation directory.")
    if home.exists() or not args.install:
        return probe(home,args.version)
    if not args.sources:
        raise ValueError("Supply the directory containing the verified source archives with --sources.")
    r=shutil.which("R"); rs=shutil.which("Rscript")
    if not r or not rs:
        raise FileNotFoundError("Install R with Rscript and the Bioconductor dependencies, then retry.")
    home.parent.mkdir(exist_ok=True,parents=True)
    with TemporaryDirectory(dir=home.parent,prefix=".gviz-") as temp:
        stage=Path(temp)/"runtime";lib=stage/"library";lib.mkdir(parents=True)
        env=dict(os.environ,R_LIBS=str(lib)+os.pathsep+os.environ.get("R_LIBS",""))
        for n in PACKAGES[args.version]:
            source=(args.sources/n).resolve();verify(source,ASSETS[n])
            subprocess.run([r,"CMD","INSTALL","--no-multiarch","--library="+str(lib),source],env=env,check=True)
        bind(stage,rs)
        status=probe(stage,args.version)
        (stage/"RUNTIME.json").write_text(json.dumps(status,indent=2)+"\n")
        try: stage.rename(home)
        except OSError:
            if not home.is_dir(): raise
            return probe(home,args.version)
        return status


if __name__=="__main__":
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument("--version",choices=PACKAGES,required=True);p.add_argument("--home",type=Path)
    p.add_argument("--install",action="store_true");p.add_argument("--sources",type=Path)
    try: print(json.dumps(install(p.parse_args()),indent=2))
    except FileNotFoundError as e: print("SKIP3: "+str(e),file=sys.stderr);sys.exit(3)
    except (RuntimeError,ValueError,OSError,subprocess.SubprocessError) as e: print("FAIL2: "+str(e),file=sys.stderr);sys.exit(2)
