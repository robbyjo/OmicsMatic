"""Check or install the private MSstats 4.8.7 release without modifying shared R libraries."""
import argparse
import hashlib
import json
import os
from pathlib import Path
import shutil
import subprocess
import sys
from tempfile import TemporaryDirectory
from urllib.error import URLError
from urllib.request import urlopen


BIOC = "https://bioconductor.org/packages/3.17/bioc/src/contrib/"
MIRROR = "https://ftp.gwdg.de/pub/misc/bioconductor/packages/3.17/bioc/src/contrib/"
PINNED = {
    "log4r": ("0.4.3", "dfe3d49d35a8d8f3ad63f156d18e860540a01bd0af0e343cbab3e31a2cf5904c",
              ["https://cran.r-project.org/src/contrib/Archive/log4r/",
               "https://cloud.r-project.org/src/contrib/Archive/log4r/"]),
    "marray": ("1.78.0", "7a16d05da929c055cdb82398698ccd9aa289d6e52782799d455b85670fe90efd", [MIRROR, BIOC]),
    "MSstatsConvert": ("1.10.5", "6c2027d321ab733d1f9f4715c906d18df4aadf6c141390c99d6b46b8bed342ab", [MIRROR, BIOC]),
    "MSstats": ("4.8.7", "72bd14fc0926852930bba35ae0c47613d2af870c33b123279cff012d3be51b97", [MIRROR, BIOC]),
}
# Imported, build-time and bridge dependencies outside the four pinned source packages.
REQUIRED = ["checkmate", "data.table", "ggplot2", "ggrepel", "gplots", "jsonlite", "limma",
            "lme4", "MASS", "preprocessCore", "Rcpp", "RcppArmadillo", "statmod", "stringi", "survival"]
CHECK = r'''
args <- commandArgs(TRUE)
lib <- normalizePath(args[1L], mustWork = TRUE)
.libPaths(c(lib, .libPaths()))
names <- c("log4r", "marray", "MSstatsConvert", "MSstats")
expected <- args[2:5]
for (i in seq_along(names)) {
    pkg <- names[i]
    if (!requireNamespace(pkg, quietly = TRUE)) stop("Missing or unloadable R package ", pkg)
    if (pkg %in% c("MSstats", "MSstatsConvert") && as.character(packageVersion(pkg)) != expected[i])
        stop("Expected ", pkg, " ", expected[i], "; found ", as.character(packageVersion(pkg)))

}
stopifnot(is.function(MSstats::dataProcess), is.function(MSstats::groupComparison))
env <- new.env(parent = emptyenv())
data("DDARawData", package = "MSstats", envir = env)
stopifnot(nrow(env$DDARawData) == 2070, length(unique(env$DDARawData$ProteinName)) == 6)
cat("R\t", R.version.string, "\n", sep = "")
for (pkg in names) cat("path:", pkg, "\t", normalizePath(find.package(pkg)), "\n", sep = "")
for (pkg in c(names, args[-(1:5)]))
    cat(pkg, "\t", as.character(packageVersion(pkg)), "\n", sep = "")
'''
PREREQUISITES = r'''
args <- commandArgs(TRUE)
lib <- args[1L]; .libPaths(c(lib,.libPaths()))
pkgs <- args[-c(1,2)]
missing <- pkgs[!vapply(pkgs,requireNamespace,logical(1),quietly=TRUE)]
if (length(missing) && args[2] == "install") {
    if (!requireNamespace("BiocManager", quietly=TRUE))
        install.packages("BiocManager",lib=lib,repos="https://cloud.r-project.org")
    BiocManager::install(missing,lib=lib,ask=FALSE,update=FALSE,dependencies=NA)
    missing <- pkgs[!vapply(pkgs,requireNamespace,logical(1),quietly=TRUE)]
}
if (length(missing)) stop("Missing R dependencies: ", paste(missing, collapse=", "),
                         ". Restore them or rerun setup with --install-dependencies.")
'''


def run_r(executable, code, library, *args):
    env = dict(os.environ, R_LIBS_USER=str(library))
    return subprocess.run([executable, "--vanilla", "-e", code, str(library), *args],
                          env=env, text=True, stdout=subprocess.PIPE, check=True).stdout


def check(rscript, library):
    if not library.is_dir():
        raise FileNotFoundError(f"Private R library missing at {library}. Run the install subcommand or choose --library.")
    output = run_r(rscript, CHECK, library, *(spec[0] for spec in PINNED.values()), *REQUIRED)
    return dict(line.split("\t", 1) for line in output.splitlines() if "\t" in line)


def package_archive(name, spec, download_dir, archives):
    version, digest, mirrors = spec
    filename = f"{name}_{version}.tar.gz"
    if archives:
        path = archives / filename
        if not path.is_file():
            raise FileNotFoundError(f"Restore the missing archive {path} or omit --archives to fetch it.")
    else:
        path = download_dir / filename
        errors = []
        for mirror in mirrors:
            try:
                with urlopen(mirror + filename, timeout=60) as response, path.open("wb") as out:
                    shutil.copyfileobj(response, out)
                break
            except (OSError, URLError) as exc:
                errors.append(str(exc))
        else:
            raise OSError(f"Could not download {filename}: {' / '.join(errors)}. Supply checked files using --archives.")
    if hashlib.sha256(path.read_bytes()).hexdigest() != digest:
        raise ValueError(f"{filename} failed SHA-256 verification. Restore the exact release before running an analysis.")
    return path


def install(args, rscript, library):
    if library.exists():
        return check(rscript, library)
    library.parent.mkdir(parents=True, exist_ok=True)
    with TemporaryDirectory(prefix=".msstats-setup-", dir=library.parent) as directory:
        scratch = Path(directory)
        staged = scratch / "library"
        staged.mkdir()
        install_r = Path(run_r(rscript, 'cat(file.path(R.home("bin"), "R"))', staged))
        env = dict(os.environ, R_LIBS_USER=str(staged))
        run_r(rscript, PREREQUISITES, staged, "install" if args.install_dependencies else "check", *REQUIRED)
        for name, spec in PINNED.items():
            path = package_archive(name, spec, scratch, args.archives)
            subprocess.run([str(install_r), "CMD", "INSTALL", "--library=" + str(staged), str(path)],
                           env=env, check=True)
        check(rscript, staged)
        # A successful concurrent installer owns its complete, nonempty target.
        try:
            staged.rename(library)
        except OSError:
            if not library.is_dir():
                raise
        return check(rscript, library)


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("operation", choices=("check", "install"))
    parser.add_argument("--rscript", default="Rscript")
    parser.add_argument("--library", type=Path,
                        default=Path.home()/".local"/"opt"/"omicsmatic"/"msstats"/"4.8.7"/"library")
    parser.add_argument("--archives", type=Path, help="Directory with all four exact source archives for offline installation")
    parser.add_argument("--install-dependencies", action="store_true",
                        help="Install missing prerequisite packages into this private library using BiocManager")
    args = parser.parse_args()
    if args.operation == "check" and (args.archives or args.install_dependencies):
        parser.error("--archives and --install-dependencies apply to install")
    rscript = shutil.which(args.rscript)
    if not rscript:
        print(f"SKIPPED: Rscript {args.rscript!r} is unavailable. Install R or pass --rscript PATH.", file=sys.stderr)
        return 3
    library = args.library.expanduser().absolute()
    try:
        packages = install(args, rscript, library) if args.operation == "install" else check(rscript, library)
    except ValueError as exc:
        print("ERROR:", exc, file=sys.stderr)
        return 2
    except (OSError, subprocess.CalledProcessError) as exc:
        print("SKIPPED: MSstats runtime unavailable.", exc,
              "Inspect the dependency/compiler output. Choose a new writable private library and restore the pinned sources.",
              file=sys.stderr)
        return 3
    package_paths = {key.removeprefix("path:"): value for key, value in packages.items() if key.startswith("path:")}
    versions = {key: value for key, value in packages.items() if not key.startswith("path:")}
    print(json.dumps(dict(status="ready", library=str(library), rscript=rscript, versions=versions,
                          resolved_package_paths=package_paths)))
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
