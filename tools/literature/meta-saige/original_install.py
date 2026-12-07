"""Restore the published Meta-SAIGE R sources and the authors' SKAT fork on Linux."""
import argparse
import hashlib
import json
import os
from pathlib import Path
import shutil
import subprocess
import tempfile
import zipfile


ARCHIVE = "META_SAIGE-v1.0.zip"
ARCHIVE_SHA = "9e9c69f6f5af62c0214397be3358574c052748bd4a3cfa915d27223cb9b8d477"
SKAT_ARCHIVE = "SKAT-0af21aa.tar.gz"
SKAT_SHA = "f3edbcb8c70ef65f4aa22d902b193bb2e3cb30b59622675b41bcf0e381707c98"
TAG = "83700615c97d1b0eb2603378af64b9a37c2e2465"
SKAT = "0af21aa712d2edab6e210c832f56a60b6aff3877"
ROOT = "leelabsg-META_SAIGE-8370061/"


def digest(path):
    with path.open("rb") as source:
        return hashlib.file_digest(source, "sha256").hexdigest()


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--inputs", type=Path, required=True)
    parser.add_argument("--prefix", type=Path, required=True, help="new Linux runtime directory")
    args = parser.parse_args()
    inputs, prefix = args.inputs.resolve(strict=True), args.prefix.absolute()
    if digest(inputs/ARCHIVE) != ARCHIVE_SHA or digest(inputs/SKAT_ARCHIVE) != SKAT_SHA:
        raise ValueError("source archive SHA-256 mismatch")
    if prefix.exists() or prefix.is_symlink():
        raise FileExistsError(prefix)
    prefix.parent.mkdir(parents=True, exist_ok=True)
    with tempfile.TemporaryDirectory(dir=prefix.parent) as staging:
        runtime = Path(staging)/"runtime"
        library = runtime/"r-library"
        library.mkdir(parents=True)
        with zipfile.ZipFile(inputs/ARCHIVE) as archive:
            sources = ["R/MetaSAIGE.R", "DESCRIPTION", "NAMESPACE", "README.md", "Dockerfile",
                       "inst/scripts/RV_meta_GC.R", "UKB_AllofUS Meta-analysis.md"]
            for name in sources:
                out = runtime/name
                out.parent.mkdir(parents=True, exist_ok=True)
                out.write_bytes(archive.read(ROOT+name))
        subprocess.run(["R", "CMD", "INSTALL", "-l", str(library), str(inputs/SKAT_ARCHIVE)], check=True)
        env = {**os.environ, "R_LIBS_USER": str(library)}
        expression = """
        pkgs <- c("SKAT","SPAtest","Matrix","data.table","dplyr","sqldf","argparser","RSpectra")
        stopifnot(as.character(packageVersion("SKAT")) == "2.3.2",
                  exists("Met_SKAT_Get_Pvalue_Hybrid", asNamespace("SKAT")))
        for (p in pkgs) {
            stopifnot(requireNamespace(p, quietly=TRUE))
            cat(p, as.character(packageVersion(p)), sep="\\t"); cat("\\n")
        }
        """
        versions = subprocess.check_output(["Rscript", "--vanilla", "-e", expression], env=env, text=True)
        hashes = {name: digest(runtime/name) for name in sources}
        receipt = dict(release="v1.0", package_version="0.0.1.0", source_commit=TAG,
                       source_archive_sha256=ARCHIVE_SHA, source_member_sha256=hashes,
                       skat_commit=SKAT, skat_archive_sha256=SKAT_SHA,
                       r_version=subprocess.check_output(["Rscript", "--version"], text=True).strip(),
                       r_packages=dict(line.split("\t") for line in versions.splitlines()),
                       original_workflow="inst/scripts/RV_meta_GC.R", rscript=shutil.which("Rscript"))
        (runtime/"ORIGINAL-RUNTIME.json").write_text(json.dumps(receipt, indent=2)+"\n")
        runtime.rename(prefix)


if __name__ == "__main__":
    main()
