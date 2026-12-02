"""Install CRAN softImpute 1.4-3 into a private R library using verified release archives."""
import argparse
import hashlib
import json
import os
from pathlib import Path
import shutil
import subprocess
from tempfile import TemporaryDirectory
from urllib.request import urlopen

VERSION = "1.4-3"
RELEASE = {
    "win.binary": ("bin/windows/contrib/4.6/softImpute_1.4-3.zip", "7080d323afc23bdaf199df8601a836ca43034c6bc489eca354e3c3e5f0645e37"),
    "source": ("src/contrib/softImpute_1.4-3.tar.gz", "3695447450e7b37980886d092135191d35ba1d719bcdd3a88164fd04c81eceb4"),
}
PROBE = "a<-commandArgs(TRUE);.libPaths(c(a[1],.libPaths()));p<-find.package('softImpute',lib.loc=a[1]);stopifnot(as.character(packageVersion('softImpute',lib.loc=a[1]))=='1.4.3');loadNamespace('softImpute',lib.loc=a[1]);cat(R.version.string)"


def main():
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument("--rscript",default="Rscript")
    p.add_argument("--library",type=Path,required=True)
    p.add_argument("--report",type=Path,required=True)
    p.add_argument("--allow-install",action="store_true")
    p.add_argument("--source",action="store_true",help="Compile the verified CRAN source, including on Windows with Rtools installed.")
    a=p.parse_args()
    lib,report=a.library.resolve(),a.report.resolve()
    if lib==report or lib in report.parents or report in lib.parents:p.error("Select separate library and report directories")
    report.mkdir(parents=True,exist_ok=True)
    result={"package":"softImpute","release":VERSION,"library":str(lib)}
    try:
        r=shutil.which(a.rscript)
        if not r:raise ValueError("Rscript is unavailable")
        def run(expr,*args):
            return subprocess.run([r,"--vanilla","-e",expr,*map(str,args)],capture_output=True,text=True,timeout=600)
        def checked(expr,*args):
            job=run(expr,*args)
            if job.returncode:raise ValueError((job.stdout+job.stderr)[-2500:])
            return job.stdout
        if lib.exists():
            checked(PROBE,lib)
        else:
            if not a.allow_install:raise ValueError("The installation was not enabled")
            kind="win.binary" if os.name=="nt" and not a.source else "source"
            if kind=="win.binary":checked("stopifnot(getRversion()>='4.6',getRversion()<'4.7')")
            rel,expected=RELEASE[kind]
            lib.parent.mkdir(parents=True,exist_ok=True)
            with TemporaryDirectory(dir=lib.parent,prefix="softimpute-install-") as stage:
                stage=Path(stage);archive=stage/Path(rel).name
                with urlopen("https://cloud.r-project.org/"+rel,timeout=120) as src,archive.open("xb") as dest:shutil.copyfileobj(src,dest)
                if hashlib.sha256(archive.read_bytes()).hexdigest()!=expected:raise ValueError("CRAN archive checksum differs")
                private=stage/"library";private.mkdir()
                checked("a<-commandArgs(TRUE);stopifnot(requireNamespace('Matrix',quietly=TRUE));install.packages(a[1],lib=a[2],repos=NULL,type=a[3])",archive,private,kind)
                checked(PROBE,private)
                private.rename(lib)
            result.update(archive_sha256=expected,source="https://cloud.r-project.org/"+rel)
        result.update(status="available",action="Supply --rscript and --library when running softimpute.")
        exit_code=0
    except (OSError,ValueError,subprocess.SubprocessError) as exc:
        result.update(status="skipped-dependency-unavailable",reason=str(exc),action="Install R with Matrix. Use R 4.6.x for the pinned Windows binary or select --source with a compatible compiler toolchain. Rerun with --allow-install and a fresh --library. Skip R fits if installation is unavailable.")
        exit_code=3
    (report/"dependency-status.json").write_text(json.dumps(result,indent=2)+"\n",encoding="utf8")
    (report/"WARNINGS.md").write_text("# SoftImpute "+result["status"]+"\n\n"+result.get("reason","")+"\n\n"+result["action"]+"\n",encoding="utf8")
    print(json.dumps(result))
    return exit_code


if __name__=="__main__":raise SystemExit(main())
