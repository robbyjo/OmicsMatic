"""Build the unchanged standalone academic ChromoCombine release in a private installation."""
import argparse
import hashlib
import json
import os
from pathlib import Path
import shutil
import subprocess
import tarfile
import urllib.request

URL = "https://people.maths.bris.ac.uk/~madjl/finestructure-old/chromocombine-0.0.4.tar.gz"
SHA = "24fb13ef17e333612df83c1d8f39c75c2c52a48d4cc2c520ba9b1179679fc86a"
SOURCE = "chromocombine-0.0.4"


def digest(path):
    with path.open("rb") as stream:
        return hashlib.file_digest(stream, "sha256").hexdigest()


def main():
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("--work", type=Path, required=True)
    p.add_argument("--prefix", type=Path, required=True)
    args = p.parse_args()
    if args.prefix.exists() or args.work.exists():
        raise ValueError("Use new private build and installation directories")
    os.umask(0o077)
    args.work.mkdir(parents=True)
    archive = args.work / (SOURCE + ".tar.gz")
    with urllib.request.urlopen(URL, timeout=90) as src, archive.open("xb") as out:
        shutil.copyfileobj(src, out)
    if digest(archive) != SHA:
        raise ValueError("ChromoCombine source checksum changed")
    with tarfile.open(archive) as bundle:
        for member in bundle.getmembers():
            path = Path(member.name)
            if path.is_absolute() or ".." in path.parts or path.parts[0] != SOURCE or not (member.isfile() or member.isdir()):
                raise ValueError("Unexpected archive member: " + member.name)
        bundle.extractall(args.work, filter="data")
    source = (args.work / SOURCE).resolve()
    hashes = {f.name: digest(f) for f in sorted(source.iterdir()) if f.suffix in (".cpp", ".h")}
    if "Attribution-NonCommercial-NoDerivs 3.0" not in (source / "COPYING").read_text(errors="replace"):
        raise ValueError("Unexpected historical licence")
    with (args.work / "configure.log").open("wb") as log:
        subprocess.run(["/bin/sh", "./configure"], cwd=source, check=True, stdout=log, stderr=subprocess.STDOUT)
    with (args.work / "make.log").open("wb") as log:
        subprocess.run(["make", "-j2"], cwd=source, check=True, stdout=log, stderr=subprocess.STDOUT)
    if any(digest(source / name) != h for name,h in hashes.items()):
        raise ValueError("Historical source was modified during the build")
    binary = source / "chromocombine"
    if not binary.is_file():
        raise ValueError("Original build produced no chromocombine binary")
    args.prefix.mkdir(mode=0o700, parents=True)
    dest = args.prefix / "bin"
    dest.mkdir(mode=0o700)
    shutil.copy2(binary, dest / "chromocombine")
    shutil.copy2(source / "COPYING", args.prefix / "COPYING")
    shutil.copy2(archive, args.prefix / archive.name)
    info = {"source_url": URL, "source_sha256": SHA, "source_bytes": archive.stat().st_size,
            "release": "0.0.4", "license": "CC BY-NC-ND 3.0", "license_sha256": digest(source / "COPYING"),
            "unmodified_source_sha256": hashes, "binary_sha256": digest(dest / "chromocombine"),
            "compiler": subprocess.check_output(["g++","--version"], text=True).splitlines()[0]}
    (args.prefix / "source-provenance.json").write_text(json.dumps(info, indent=2) + "\n")
    print(json.dumps(info))


if __name__ == "__main__":
    main()
