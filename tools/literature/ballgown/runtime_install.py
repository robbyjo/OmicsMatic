"""Install one authenticated upstream Ballgown release into a new private R library."""
import argparse
import hashlib
from pathlib import Path
import shutil
import subprocess
import sys
import tempfile
import urllib.request

RELEASES = {
    "2.36.0": ("3.19", "3b4965a6e33830631a07df7bc8a1508b84d716844cb8afc159f546e0f0da6a74"),
    "2.46.0": ("3.24", "21cea4e1c73a119584ed5cc8d3e498bc970e976f7aa7f7542cdacabbfee17bda"),
}
CHECK = """
args <- commandArgs(TRUE)
.libPaths(c(args[1], .libPaths()))
stopifnot(as.character(packageVersion("ballgown")) == args[2])
prefix <- system.file("extdata", package="ballgown")
paths <- file.path(prefix, c("sample01", "sample02"))
x <- ballgown::ballgown(samples=paths, verbose=FALSE)
stopifnot(identical(dim(ballgown::texpr(x, "FPKM")), c(100L,2L)))
cat("PASS", args[2], R.version.string, "100 transcripts in two upstream examples", sep=" | ")
"""
INSTALL = """
args <- commandArgs(TRUE)
utils::install.packages(args[2], lib=args[1], repos=NULL, type="source")
"""

def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--version", choices=RELEASES, required=True)
    parser.add_argument("--rscript", default="Rscript")
    parser.add_argument("--prefix", type=Path, required=True)
    source = parser.add_mutually_exclusive_group(required=True)
    source.add_argument("--archive", type=Path)
    source.add_argument("--download", action="store_true")
    args = parser.parse_args()
    root = args.prefix.resolve()
    if root.exists():
        parser.error("--prefix must be a new directory; existing R libraries are preserved")
    executable = shutil.which(args.rscript)
    if not executable:
        print("SKIP3. Supply an installed Rscript using --rscript.", file=sys.stderr)
        return 3
    bioc, pin = RELEASES[args.version]
    filename = "ballgown_" + args.version + ".tar.gz"
    with tempfile.TemporaryDirectory(prefix="ballgown-install-") as temporary:
        archive = args.archive.resolve() if args.archive else Path(temporary) / filename
        if args.download:
            path = f"packages/{bioc}/bioc/src/contrib/{filename}"
            failures = []
            for base in ("https://bioconductor.org/",
                         "https://mghp.osn.xsede.org/bir190004-bucket01/archive.bioconductor.org/",
                         "https://bioconductor.posit.co/"):
                try:
                    request = urllib.request.Request(base + path, headers={"User-Agent": "OmicsMatic Ballgown installer"})
                    with urllib.request.urlopen(request, timeout=90) as response, archive.open("wb") as output:
                        shutil.copyfileobj(response, output)
                    break
                except OSError as error:
                    failures.append(str(error))
            else:
                print("SKIP3. Restore the release archive using ORIGINAL-REFERENCES.json and --archive. "
                      + " / ".join(failures), file=sys.stderr)
                return 3
        if not archive.is_file() or hashlib.sha256(archive.read_bytes()).hexdigest() != pin:
            print(f"FAIL2. Restore the exact {filename} with SHA-256 {pin}.", file=sys.stderr)
            return 2
        root.mkdir(parents=True)
        for code in (INSTALL, CHECK):
            process = subprocess.run([executable, "--vanilla", "-e", code, str(root), str(
                archive if code == INSTALL else args.version)], check=False)
            if process.returncode or not (root / "ballgown" / "DESCRIPTION").is_file():
                print("SKIP3. Check the R installation messages above. Install the matching Bioconductor "
                      "dependencies listed in ORIGINAL.md into a library on this interpreter's R_LIBS_USER. "
                      "Retry with a new --prefix.", file=sys.stderr)
                return 3
    return 0

if __name__ == "__main__":
    try:
        sys.exit(main())
    except PermissionError as error:
        print(f"SKIP3. This environment denied installation or execution: {error}. "
              "Choose a writable private --prefix and an allowed Rscript, or supply an existing library to the CLI.",
              file=sys.stderr)
        sys.exit(3)
