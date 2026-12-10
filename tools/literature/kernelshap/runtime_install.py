#!/usr/bin/env python3
"""Install the study's original CRAN kernelshap with exact source archives in a new private R library."""
import argparse
import hashlib
from pathlib import Path
import shutil
import subprocess
import sys
import tempfile
import tarfile
import urllib.error
import urllib.request

PACKAGES = {
    "codetools_0.2-20": "3be6f375ec178723ddfd559d1e8e85bfeee04a5fbaf9f53f2f844e1669fea863",
    "iterators_1.0.14": "cef3075a0930e1408c764e4da56bbadd4f7d14315809df8f38dd51f80ccc677b",
    "foreach_1.5.2": "56338d8753f9f68f262cf532fd8a6d0fe25a71a2ff0107f3ce378feb926bafe4",
    "globals_0.20.0": "7f59b223a63defb79749d40b6fa89071707b953bd6afd5718d088a712a4b39a7",
    "listenv_1.1.0": "08ce62df335de0a623c289fcb6e26f883445581377b5c405dbb449c840311760",
    "parallelly_1.50.0": "a2f32b304f82d9d175084070e1937f5a845b3effd59f83cb341830b355bc6c7e",
    "future_1.83.0": "88e6562d9905266eaecda60b7f1360f0cb58e18cfd85042d68ea7f4d4633bb16",
    "future.apply_1.21.0": "4142c0d68cc247099b32d558d84fa8f6406b5f44f661494820ed5758484444e5",
    "doFuture_1.4.0": "cf1be2dc703ce363108fc6895172ec1abd6b501ec9bd69f598a433c884226084",
    "kernelshap_0.9.1": "40bf27daf89d10771e2541853baa56377455141b5187186cf239878f268b359c",
}

def restore(stem, args, target):
    name = stem + ".tar.gz"
    dest = target / name
    if args.archive:
        with tarfile.open(args.archive) as t:
            item = t.getmember(name)
            if not item.isfile():
                raise ValueError("Invalid source member: " + name)
            with t.extractfile(item) as f, dest.open("xb") as out:
                shutil.copyfileobj(f, out)
    else:
        base = "https://cran.r-project.org/src/contrib/"
        for path in (name, "Archive/" + stem.split("_")[0] + "/" + name):
            try:
                with urllib.request.urlopen(base+path, timeout=120) as f, dest.open("xb") as out:
                    shutil.copyfileobj(f, out)
                break
            except urllib.error.HTTPError as err:
                if err.code != 404:
                    raise
    if hashlib.sha256(dest.read_bytes()).hexdigest() != PACKAGES[stem]:
        raise ValueError("SHA-256 mismatch for " + name)
    return dest

def main():
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("--rscript", default="Rscript")
    p.add_argument("--prefix", type=Path, required=True)
    src = p.add_mutually_exclusive_group(required=True)
    src.add_argument("--archive", type=Path, help="Exact project TAR of unchanged CRAN source packages")
    src.add_argument("--download", action="store_true")
    args = p.parse_args()
    if not shutil.which(args.rscript):
        print("SKIP3. Supply --rscript from a working R setup with its compilation toolchain.", file=sys.stderr)
        return 3
    lib = args.prefix.resolve()
    if lib.exists() or args.prefix.is_symlink():
        raise ValueError("Choose a new, empty --prefix")
    lib.parent.mkdir(parents=True, exist_ok=True)
    with tempfile.TemporaryDirectory(prefix=".kernelshap-src-", dir=lib.parent) as temp:
        srcfiles = [restore(pkg,args,Path(temp)) for pkg in PACKAGES]
        lib.mkdir()
        try:
            expr = '''a<-commandArgs(TRUE); .libPaths(c(a[1],.libPaths()))
                for(f in a[-1]) {
                    pkg<-sub("_.*","",basename(f))
                    install.packages(f,repos=NULL,type="source",lib=a[1])
                    stopifnot(file.exists(file.path(a[1],pkg,"DESCRIPTION")))
                }'''
            subprocess.run([args.rscript,"--vanilla","-e",expr,str(lib),*map(str,srcfiles)],check=True)
            verify = '''a<-commandArgs(TRUE); .libPaths(c(a[1],.libPaths()))
                for(i in a[-1]) {
                    s<-strsplit(i,"_",fixed=TRUE)[[1]]; d<-packageDescription(s[1],lib.loc=a[1])
                    stopifnot(d$Version==s[2],requireNamespace(s[1],quietly=TRUE))
                }
                bg<-data.frame(x=c(0,2)); z<-kernelshap::kernelshap(1,X=bg,bg_X=bg,
                    pred_fun=function(object,newdata)newdata$x,verbose=FALSE)
                stopifnot(identical(as.vector(z$S),c(-1,1)),z$baseline==1)
                cat(R.version.string,"/ kernelshap",as.character(packageVersion("kernelshap")),"/ smoke PASS\\n")'''
            subprocess.run([args.rscript,"--vanilla","-e",verify,str(lib),*PACKAGES],check=True)
        except (OSError,subprocess.CalledProcessError) as err:
            shutil.rmtree(lib)
            print("SKIP3. Private R package build/load failed. Check the preceding R output, install the R development toolchain, and retry.",err,file=sys.stderr)
            return 3
    print("Use --r-library",lib,"--rscript",args.rscript)
    return 0

if __name__=="__main__":
    try:
        sys.exit(main())
    except (OSError,ValueError,KeyError,tarfile.TarError) as err:
        print("FAIL2. "+str(err)+". Verify the source archive and choose a new --prefix.",file=sys.stderr)
        sys.exit(2)
