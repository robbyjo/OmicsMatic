"""Install the pinned IRanges 2.40.0 and GenomicRanges 1.58.0 packages privately using R 4.4.2."""
import argparse
import hashlib
import json
import os
from pathlib import Path
import shutil
import subprocess
import tempfile
import urllib.request


def sha(path):
    with path.open("rb") as f:
        return hashlib.file_digest(f,"sha256").hexdigest()


def main():
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument("--r",type=Path,required=True,help="R 4.4.2 bin/R (Linux x86-64)")
    p.add_argument("--out",type=Path,required=True,help="New private R library directory")
    p.add_argument("--source-cache",type=Path,help="Read previously downloaded verified source archives; offline")
    a=p.parse_args()
    out=a.out.absolute()
    if out.exists() or not out.parent.is_dir():
        p.error("--out must be new, under an existing writable parent")
    r=a.r.absolute()
    version=subprocess.check_output([r,"--vanilla","--slave","-e","cat(as.character(getRversion()))"],text=True)
    if version.strip()!="4.4.2":
        p.error("Supply R 4.4.2 for this historical reference build")
    lock=json.loads(Path(__file__).with_name("runtime-lock.json").read_text(encoding="utf8"))
    with tempfile.TemporaryDirectory(prefix=".iranges-install-",dir=out.parent) as name:
        work=Path(name)
        lib=work/"library"
        lib.mkdir()
        env={**os.environ,"R_LIBS_USER":str(lib),"R_LIBS_SITE":str(work/"no-site-library"),"MAKEFLAGS":"-j4"}
        for entry in lock["packages"]:
            filename=entry["package"]+"_"+entry["version"]+".tar.gz"
            src=a.source_cache/filename if a.source_cache else work/filename
            if not a.source_cache:
                with urllib.request.urlopen(entry["url"],timeout=90) as stream,src.open("xb") as dest:
                    shutil.copyfileobj(stream,dest)
            if src.stat().st_size!=entry["bytes"] or sha(src)!=entry["sha256"]:
                raise ValueError("Archive pin mismatch: "+filename)
            subprocess.run([r,"CMD","INSTALL","--library="+str(lib),"--no-docs","--no-html",
                            "--no-multiarch",str(src.absolute())],env=env,check=True)
        names=",".join('"'+x["package"]+'"' for x in lock["packages"])
        expected=",".join('"'+x["version"]+'"' for x in lock["packages"])
        expr=f'p=c({names}); stopifnot(identical(unname(vapply(p,function(x) as.character(packageVersion(x)),character(1))),c({expected}))); x=GenomicRanges::GRanges("chr1",IRanges::IRanges(1L,2L));stopifnot(length(IRanges::findOverlaps(x,x))==1L)'
        subprocess.run([r,"--vanilla","--slave","-e",expr],env=env,check=True)
        (lib/"IRANGES-INSTALL.json").write_text(json.dumps({"r":version,"packages":lock["packages"]},indent=2)+"\n")
        if out.exists():
            raise FileExistsError(out)
        lib.rename(out)
    print("Validated the pinned IRanges and GenomicRanges library at",out)


if __name__=="__main__":
    main()
