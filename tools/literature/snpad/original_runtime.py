"""Build snpAD 0.3.11 on Ubuntu 24.04 with original, unmodified C++ sources."""
import argparse
import hashlib
import json
import shutil
import subprocess
import tarfile
import urllib.request
from pathlib import Path


ARCHIVE_SHA = "9f068b5bfccd5f10b579d57ef56336e60e504b8304564d8808e9ca7b5802d371"
HEADERS = {
    "libpopt-dev": ("pool/main/p/popt/libpopt-dev_1.19+dfsg-1build1_amd64.deb",
                    "787d0a5962a1bc4b519791faf31cf16c3990f5d43cf850cd72f759f8c8afee51"),
    "libnlopt-cxx-dev": ("pool/universe/n/nlopt/libnlopt-cxx-dev_2.7.1-5build2_amd64.deb",
                         "c57a5fdae4593e426b2538a368ba77c4e09b8a992dd0df0f20d2b69b87b3eadf"),
}


def digest(path):
    with path.open("rb") as handle:
        return hashlib.file_digest(handle, "sha256").hexdigest()


def run(args, cwd=None):
    subprocess.run(list(map(str, args)), cwd=cwd, check=True)


def build(archive, work, destination):
    if digest(archive) != ARCHIVE_SHA:
        raise ValueError("Expected authenticated snpAD v0.3.11 source archive")
    work.mkdir(parents=True, exist_ok=False)
    with tarfile.open(archive) as handle:
        handle.extractall(work, filter="data")
    source = work / "snpAD-0.3.11"
    headers = work / "headers"
    for name, (relative, expected) in HEADERS.items():
        deb = work / Path(relative).name
        with urllib.request.urlopen("https://archive.ubuntu.com/ubuntu/" + relative, timeout=90) as response, deb.open("xb") as out:
            shutil.copyfileobj(response, out)
        if digest(deb) != expected:
            raise ValueError(f"{name} differs from the signed Ubuntu Noble package index")
        run(["dpkg-deb", "-x", deb, headers])
    include = "-I" + str(headers / "usr/include")
    compiler = ["g++", "-std=c++11", "-O3", include]
    popt = "-l:libpopt.so.0"
    caller = source / "snpAD"
    objects = {}
    for unit in ("Error", "Data", "MLHet_thread", "MLHet_thread_tstv", "MLHetRB_thread",
                 "log_add", "VCFfac", "VCFfac_GL", "FastaSlurp", "snpAD", "snpADCall"):
        objects[unit] = work / (unit + ".o")
        run([*compiler, "-pthread", "-DDEBUG", "-c", caller / (unit + ".cc"), "-o", objects[unit]])
    bins = work / "bin"
    bins.mkdir()
    run([*compiler, "-pthread", "-o", bins / "snpAD",
         *(objects[x] for x in ("snpAD", "Error", "Data", "MLHet_thread", "MLHet_thread_tstv", "MLHetRB_thread", "log_add")),
         "-lnlopt", "-lm", "-Wl,--no-as-needed", popt])
    run([*compiler, "-o", bins / "snpADCall",
         *(objects[x] for x in ("snpADCall", "Error", "VCFfac", "VCFfac_GL", "FastaSlurp", "log_add")), "-lm", popt])
    bam = source / "Bam2snpAD/src"
    run([*compiler, "-I/usr/include/bamtools", bam / "BamAliIt.cpp", bam / "BamTable.cpp",
         bam / "FastaSlurp.cpp", "-o", bins / "Bam2snpAD", popt, "-lbamtools", "-lz"])
    run([*compiler, bam / "snpADJoin.cc", bam / "SnpADFile.cc", "-o", bins / "snpADjoin"])
    for name in ("Bam2snpAD", "snpAD", "snpADCall"):
        observed = subprocess.check_output([bins / name, "--version"], text=True).strip()
        if observed != "snpAD 0.3.11":
            raise ValueError(f"{name} version {observed!r}")
    destination.mkdir(parents=True, exist_ok=False)
    shutil.copytree(bins, destination / "bin")
    # The original archive and notices allow anyone to verify the exact source.
    shutil.copytree(source, destination / "source")
    shutil.copy2(archive, destination / archive.name)
    metadata = {"release": "0.3.11", "archive_sha256": ARCHIVE_SHA,
                "binary_sha256": {p.name: digest(p) for p in sorted(bins.iterdir())},
                "header_packages": HEADERS, "system_packages": subprocess.check_output(
                    ["dpkg-query", "-W", "-f=${Package}=${Version}\n", "g++", "libbamtools-dev",
                     "libpopt0", "libnlopt-dev", "zlib1g-dev"], text=True).splitlines()}
    (destination / "RUNTIME.json").write_text(json.dumps(metadata, indent=2) + "\n")


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    for arg in ("archive", "work", "destination"):
        parser.add_argument(arg, type=lambda s: Path(s).resolve())
    build(**vars(parser.parse_args()))
