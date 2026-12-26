# SPDX-License-Identifier: GPL-3.0-or-later
"""Provision a private Windows R 4.3.3 library for the clusterProfiler 4.10.1 route."""
import argparse
import hashlib
import json
import os
from pathlib import Path
import re
import shutil
import stat
import subprocess
import sys
import tarfile
import tempfile
from urllib.parse import urlsplit
from urllib.request import urlopen
import zipfile

DATA = ("GenomeInfoDbData", "GO.db", "HDO.db")
PINS = {"clusterProfiler": "4.10.1", "DOSE": "3.28.2", "fgsea": "1.28.0",
        "BiocParallel": "1.36.0", "jsonlite": "2.0.0", "qvalue": "2.34.0"}
MARKER = ".jlinalg-cp410-runtime.json"
LOCK = Path(__file__).with_name("packages.json")


def check(ok, message):
    if not ok:
        raise ValueError(message)


def read_lock():
    entries = json.loads(LOCK.read_text(encoding="utf-8-sig"))
    check(len(entries) == 109 and all(entries[k]["version"] == v for k, v in PINS.items())
          and set(DATA) <= entries.keys(), "Restore the complete clusterProfiler 4.10.1 package lock")
    for name, pkg in entries.items():
        url = urlsplit(pkg["url"])
        ext = ".tar.gz" if name in DATA else ".zip"
        check(re.fullmatch(r"[A-Za-z][A-Za-z0-9.]*", name)
              and re.fullmatch(r"[0-9]+(?:[.-][0-9]+)+", pkg["version"])
              and url.scheme == "https" and url.netloc in {"bioconductor.uib.no", "cran.r-project.org"}
              and Path(url.path).name == name + "_" + pkg["version"] + ext
              and isinstance(pkg["bytes"], int) and pkg["bytes"] > 0
              and re.fullmatch("[0-9a-f]{64}", pkg["sha256"])
              and (re.fullmatch("[0-9a-f]{32}", pkg["md5"] or "") or (not pkg["md5"] and name not in DATA)),
              "Invalid package lock entry for " + name)
    return entries


def acquire(pkg, cache, stage):
    """Read each archive once from the cache or HTTPS into a private verified copy."""
    target = stage / Path(urlsplit(pkg["url"]).path).name
    hashes = {"sha256": hashlib.sha256()}
    if pkg["md5"]:
        hashes["md5"] = hashlib.md5(usedforsecurity=False)
    with ((cache / target.name).open("rb") if cache else urlopen(pkg["url"], timeout=120)) as src:
        if not cache:
            check(urlsplit(src.geturl()).scheme == "https", "Require HTTPS for " + target.name)
        with target.open("xb") as out:
            while block := src.read(1024 * 1024):
                check(out.tell() + len(block) <= pkg["bytes"], "Oversized archive " + target.name)
                out.write(block)
                for digest in hashes.values():
                    digest.update(block)
            check(out.tell() == pkg["bytes"] and all(h.hexdigest() == pkg[k] for k, h in hashes.items()),
                  "Wrong length or digest for " + target.name)
    return target


def member(name, raw):
    parts = raw.removesuffix("/").split("/")
    check(parts[0] == name and all(p and not p.endswith((" ", "."))
          and not re.search(r'[\\:<>|"?*\x00-\x1f]', p)
          and not re.fullmatch(r"(?i)(?:CON|PRN|AUX|NUL|COM[1-9]|LPT[1-9])(?:\..*)?", p)
          for p in parts), "Unsafe archive path in " + name)
    return Path(*parts)


def unpack(name, archive, library):
    with zipfile.ZipFile(archive) as z:
        for item in z.infolist():
            dest = library / member(name, item.orig_filename)
            check(stat.S_IFMT(item.external_attr >> 16) in (0, stat.S_IFDIR, stat.S_IFREG)
                  and dest.resolve().is_relative_to(library / name), "Invalid ZIP member for " + name)
            if item.is_dir():
                dest.mkdir(parents=True, exist_ok=True)
            else:
                dest.parent.mkdir(parents=True, exist_ok=True)
                with z.open(item) as src, dest.open("xb") as out:
                    shutil.copyfileobj(src, out)
    check((library / name / "DESCRIPTION").is_file(), "Incomplete binary package " + name)


INSTALL = r"""
args <- commandArgs(trailingOnly=TRUE)
lib <- normalizePath(args[1], mustWork=TRUE)
.libPaths(c(lib, .Library), include.site=FALSE)
stopifnot(identical(normalizePath(.libPaths()[1]), lib))
expected <- read.delim("versions.tsv", header=FALSE, colClasses="character", quote="", comment.char="")
for (archive in args[-1]) {
    archive <- normalizePath(archive, winslash="/", mustWork=TRUE)
    install.packages(archive, repos=NULL, type="source", lib=.libPaths()[1], INSTALL_opts="--no-multiarch")
    if (!dir.exists(file.path(lib, sub("_.*", "", basename(archive))))) stop("Failed to install ", basename(archive))
}
for (i in seq_len(nrow(expected))) {
    pkg <- expected[i, 1]
    v <- as.character(packageVersion(pkg, lib.loc=lib))
    if (v != expected[i, 2]) stop("Unexpected version for ", pkg, " ", v)
    ns <- loadNamespace(pkg, lib.loc=lib)
    if (normalizePath(getNamespaceInfo(ns, "path")) != normalizePath(file.path(lib, pkg)))
        stop("Unexpected library for ", pkg)
}
cat("CP410_PACKAGE_CHECKS_PASSED\n")
"""


def provision(args, stage):
    check(os.name == "nt", "Use Windows with 64-bit R 4.3.3")
    rscript = args.rscript.resolve(strict=True)
    check(rscript.is_file(), "Supply the path to Rscript.exe")
    library = args.library.absolute()
    check(not os.path.lexists(library), "Choose a new --library directory")
    library = library.resolve()
    cache = args.cache.resolve(strict=True) if args.cache else None
    if cache:
        check(cache.is_dir() and not library.is_relative_to(cache), "Use a separate read-only archive cache")
    entries = read_lock()
    system = Path(os.environ["SystemRoot"])
    env = dict(os.environ, PATH=os.pathsep.join(map(str, (rscript.parent, system / "System32", system))),
               R_LIBS_USER=str(library), R_LIBS_SITE=str(library), TEMP=str(stage), TMP=str(stage),
               LC_ALL="C", LANG="C", TZ="UTC", TMPDIR=str(stage), OMP_NUM_THREADS="1", OPENBLAS_NUM_THREADS="1", MKL_NUM_THREADS="1")
    for key in ("R_HOME", "R_LIBS"):
        env.pop(key, None)

    def run(*options):
        result = subprocess.run([rscript, "--vanilla", *options], env=env, cwd=stage,
                                stdout=subprocess.PIPE, stderr=subprocess.STDOUT, errors="replace")
        if result.returncode:
            raise ValueError("Check R 4.3.3 and package prerequisites.\n" + result.stdout[-1800:])
        return result.stdout.strip()

    check(run("-e", "cat(as.character(getRversion()), R.version$arch)") == "4.3.3 x86_64",
          "Select the Windows x86_64 R 4.3.3 Rscript.exe")
    archives = {name: acquire(pkg, cache, stage) for name, pkg in entries.items()}
    for name in DATA:
        with tarfile.open(archives[name], "r:gz") as tar:
            for item in tar:
                member(name, item.name)
                check(item.isdir() or item.isfile(), "Invalid source member in " + name)
    versions = {name: pkg["version"].replace("-", ".") for name, pkg in entries.items()}
    with (stage / "versions.tsv").open("x", encoding="ascii") as f:
        for name, v in versions.items():
            print(name, v, sep="\t", file=f)
    with (stage / "install.R").open("x", encoding="ascii") as f:
        f.write(INSTALL)
    library.mkdir(parents=True)
    for name, archive in archives.items():
        if name not in DATA:
            unpack(name, archive, library)
    result = run(stage / "install.R", library, *(archives[name] for name in DATA))
    check(result.endswith("CP410_PACKAGE_CHECKS_PASSED"), "R did not confirm all namespaces and versions")
    check({p.name for p in library.iterdir()} == set(entries), "Unexpected entries in installed library")
    files = {}
    for path in sorted(library.rglob("*")):
        check(path.resolve() == path, "Unexpected link in library")
        if path.is_file():
            with path.open("rb") as src:
                files[path.relative_to(library).as_posix()] = hashlib.file_digest(src, "sha256").hexdigest()
    marker = dict(schema="jlinalg-cp410-runtime-v1", r_version="4.3.3", pins=PINS,
                  package_versions=versions, files=files)
    payload = json.dumps(marker, sort_keys=True, separators=(",", ":")).encode("ascii")
    check(files and len(payload) <= 64 * 1024 * 1024, "Invalid library inventory size")
    with (library / MARKER).open("xb") as f:
        f.write(payload)
    print(f"Verified {len(versions)} packages and {len(files)} files in {library}")


def main():
    parser = argparse.ArgumentParser(description=__doc__, allow_abbrev=False)
    parser.add_argument("--rscript", required=True, type=Path)
    parser.add_argument("--library", required=True, type=Path, help="New private directory")
    parser.add_argument("--cache", type=Path, help="Read all 109 original archives locally without downloading")
    parser.add_argument("--allow-install", action="store_true", help="Explicitly authorize installation")
    args = parser.parse_args()
    try:
        check(args.allow_install, "Supply --allow-install only if local policy permits installation")
        with tempfile.TemporaryDirectory(prefix="cp410-") as tmp:
            provision(args, Path(tmp).resolve())
    except (OSError, ValueError, KeyError, TypeError, tarfile.TarError, zipfile.BadZipFile) as exc:
        print("SKIP3. Analysis skipped.", exc, file=sys.stderr)
        print("Supply a verified library or correct the prerequisites and retry with a new --library. "
              "Do not use an incomplete installation.", file=sys.stderr)
        return 3
    return 0


if __name__ == "__main__":
    sys.exit(main())
