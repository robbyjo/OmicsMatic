"""Install and probe an authenticated CRAN RANN source release in a new private R library."""
import argparse
import hashlib
from pathlib import Path
import shutil
import subprocess
import sys
import tempfile
import urllib.request

PINS = {"2.6.2":"6ef7d5b555ab6b051da86896aeb4d18e8174b22dbe2fc1543888d3b88d9b9772",
        "2.6.3":"df64fe85e4ea0431bd10a33807dca1294d665aef7d5d27ed71527ab7c6ca4b65"}
INSTALL = """
a <- commandArgs(TRUE)
utils::install.packages(a[2],lib=a[1],repos=NULL,type="source")
"""
CHECK = """
a <- commandArgs(TRUE)
.libPaths(c(a[1],.libPaths()))
stopifnot(as.character(packageVersion("RANN"))==a[2],normalizePath(find.package("RANN"))==normalizePath(file.path(a[1],"RANN")))
r <- RANN::nn2(matrix(0:3,ncol=1),matrix(c(0,10),ncol=1),k=3,searchtype="radius",radius=1)
stopifnot(identical(as.integer(r$nn.idx[1,]),c(1L,2L,0L)),all(r$nn.idx[2,]==0L),all(r$nn.dists[2,]==sqrt(.Machine$double.xmax)))
cat("PASS", a[2], as.character(getRversion()), "fixed-radius boundary and missing slots",sep=" | ")
"""

def main():
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("--version", choices=PINS, default="2.6.2")
    p.add_argument("--rscript", default="Rscript")
    p.add_argument("--prefix", type=Path, required=True)
    g = p.add_mutually_exclusive_group(required=True)
    g.add_argument("--download", action="store_true")
    g.add_argument("--archive", type=Path)
    args = p.parse_args()
    lib = args.prefix.resolve()
    if lib.exists(): p.error("--prefix must be new")
    r = shutil.which(args.rscript)
    if not r:
        print("SKIP3. Install R or supply its --rscript before retrying.",file=sys.stderr)
        return 3
    with tempfile.TemporaryDirectory(prefix="rann-source-") as tmp:
        name = f"RANN_{args.version}.tar.gz"
        file = args.archive.resolve() if args.archive else Path(tmp)/name
        if args.download:
            suffixes = (f"src/contrib/{name}",f"src/contrib/Archive/RANN/{name}")
            if args.version=="2.6.2": suffixes=suffixes[::-1]
            errors=[]
            for suffix in suffixes:
                try:
                    with urllib.request.urlopen("https://cran.r-project.org/"+suffix,timeout=90) as src, file.open("wb") as dst:
                        shutil.copyfileobj(src,dst)
                    break
                except OSError as e:
                    errors.append(str(e))
            else:
                print("SKIP3. Download unavailable. Restore the archived source using ORIGINAL-REFERENCES.json and --archive. "
                      +" / ".join(errors),file=sys.stderr)
                return 3
        if not file.is_file() or hashlib.sha256(file.read_bytes()).hexdigest()!=PINS[args.version]:
            print("FAIL2. Restore the exact "+name+" with SHA-256 "+PINS[args.version]+".",file=sys.stderr)
            return 2
        lib.mkdir(parents=True)
        for code,arg in ((INSTALL,str(file)),(CHECK,args.version)):
            result=subprocess.run([r,"--vanilla","-e",code,str(lib),arg])
            if result.returncode or not (lib/"RANN"/"DESCRIPTION").is_file():
                print("SKIP3. Check the R build output. Supply a writable private library, installed R development "
                      "headers and a compatible C++ compiler, or an existing RANN library; retry in a new --prefix.",file=sys.stderr)
                return 3
    return 0

if __name__=="__main__":
    try: sys.exit(main())
    except PermissionError as error:
        print(f"SKIP3. Installation or execution was denied: {error}. Choose an allowed Rscript and writable library.",file=sys.stderr)
        sys.exit(3)
