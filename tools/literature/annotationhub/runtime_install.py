#!/usr/bin/env python3
"""Install P227's source-pinned Bioconductor 3.10 annotation stack in a new private library."""
import argparse
import hashlib
import os
from pathlib import Path
import platform
import shutil
import subprocess
import sys
import tempfile
import urllib.error
import urllib.request

BIOC = "https://bioconductor.org/packages/3.10/bioc/src/contrib/"
ARCHIVE = "https://mghp.osn.xsede.org/bir190004-bucket01/archive.bioconductor.org/packages/3.10/bioc/src/contrib/"
CRAN = "https://cran.r-project.org/src/contrib/Archive/"
SOURCES = [
    ("dplyr_0.8.5", CRAN + "dplyr/", "5750d3bf4bda7b5448e08af264ed183b4f7bd0c59a9d828fe9dd399b14590218"),
    ("dbplyr_1.4.4", CRAN + "dbplyr/", "a80179ab033fa0b7d6e0049ebf6168ad0230050a84c9842d417f197b4a0117ec"),
    ("BiocGenerics_0.32.0", BIOC, "360399fc2431328a185c395a2dff68dcb0a771e0cbc6db15a953f92f08f1e8da"),
    ("BiocFileCache_1.10.2", BIOC, "4649b00d391c275a1315664862f0d4d4224a9ab766e2aa7c2efb1b5f92853b4a"),
    ("AnnotationHub_2.18.0", BIOC, "f52060d81776ff42607831b2c51705e9e39574d01dc9f108c2c87c89e61a72a7"),
    ("tximport_1.14.2", BIOC, "c00636f5ff88b4ac3d17d1b29773e313045a13f6e4f0941b78f56bfbe0077eab"),
]

def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--prefix", type=Path, required=True)
    base = parser.add_mutually_exclusive_group(required=True)
    base.add_argument("--rscript", help="Existing R 3.6 with the full historical dependencies and build toolchain")
    base.add_argument("--micromamba", help="Create the pinned Linux x86-64 dependency environment with this executable")
    src = parser.add_mutually_exclusive_group(required=True)
    src.add_argument("--download", action="store_true")
    src.add_argument("--sources", type=Path, help="Directory of the exact six source .tar.gz files")
    args = parser.parse_args()
    prefix = args.prefix.resolve()
    if args.prefix.is_symlink() or prefix.exists():
        raise ValueError("Choose a new private --prefix")
    executable = shutil.which(args.rscript or args.micromamba)
    if not executable:
        print("SKIP3. Supply a working --rscript or --micromamba executable.", file=sys.stderr)
        return 3
    if args.micromamba and (platform.system(),platform.machine()) != ("Linux","x86_64"):
        print("SKIP3. Use --rscript on this platform or install the explicit environment on Linux x86-64.",file=sys.stderr)
        return 3
    prefix.parent.mkdir(parents=True,exist_ok=True)
    with tempfile.TemporaryDirectory(prefix=".annotationhub-source-",dir=prefix.parent) as temporary:
        files = []
        for stem, url, expected in SOURCES:
            name = stem + ".tar.gz"
            path = (args.sources / name) if args.sources else Path(temporary) / name
            if args.download:
                with urllib.request.urlopen((ARCHIVE if url == BIOC else url) + name, timeout=120) as response, path.open("xb") as out:
                    shutil.copyfileobj(response,out)
            if hashlib.sha256(path.read_bytes()).hexdigest() != expected:
                raise ValueError("SHA-256 mismatch for " + name)
            files.append(str(path.resolve()))
        prefix.mkdir()
        built = False
        try:
            env = os.environ.copy()
            if args.micromamba:
                lock = Path(__file__).with_name("runtime-linux-64.lock")
                env["MAMBA_ROOT_PREFIX"] = str(Path(temporary) / "package-cache")
                subprocess.run([executable,"create","--yes","--prefix",str(prefix/"r"),"--file",str(lock)],check=True,env=env)
                rscript = str(prefix/"r"/"bin"/"Rscript")
            else:
                rscript = executable
            rbin = Path(rscript).resolve().parent
            env["PATH"] = str(rbin) + os.pathsep + env.get("PATH","")
            env["R_LIBS_USER"] = str(prefix / "library")
            env.setdefault("MAKEFLAGS","-j2")
            (prefix/"library").mkdir()
            subprocess.run([rscript,"--vanilla","-e",'stopifnot(getRversion() >= "3.6", getRversion() < "3.7")'],env=env,check=True)
            for path in files:
                subprocess.run([str(rbin/"R"),"CMD","INSTALL","-l",env["R_LIBS_USER"],path],env=env,check=True)
            expression = '''for(stem in commandArgs(TRUE)) {
                s<-strsplit(stem,"_",fixed=TRUE)[[1]]
                stopifnot(requireNamespace(s[1],quietly=TRUE), as.character(packageVersion(s[1]))==s[2])
            }
            suppressPackageStartupMessages(library(BiocFileCache))
            c<-BiocFileCache(tempfile(),ask=FALSE)
            f<-bfcnew(c,rname="functional check",ext=".txt");writeLines("ok",f)
            stopifnot(identical(as.character(bfcinfo(c)$rname),"functional check"),file.exists(bfcrpath(c,rids=names(f))))
            cat(R.version.string,"/ source package and cache lookup PASS\\n")'''
            subprocess.run([rscript,"--vanilla","-e",expression,*[row[0] for row in SOURCES]],check=True,env=env)
            built = True
        except (OSError,subprocess.CalledProcessError) as error:
            print("SKIP3. Source build or fresh cache lookup failed. Check the compiler and pinned R dependencies above.",error,file=sys.stderr)
            return 3
        finally:
            if not built:
                shutil.rmtree(prefix)
    print("Use --rscript",rscript,"--r-library",env["R_LIBS_USER"])
    return 0

if __name__ == "__main__":
    try:
        sys.exit(main())
    except (PermissionError, urllib.error.URLError) as error:
        print("SKIP3.",error,"Select a writable private prefix, supply the verified archives with --sources, or point the application to an existing R installation.",file=sys.stderr)
        sys.exit(3)
    except (ValueError, OSError) as error:
        print("FAIL2.",error,"Check the source archive paths, hashes and destination.",file=sys.stderr)
        sys.exit(2)
