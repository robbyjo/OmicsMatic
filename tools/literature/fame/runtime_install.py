#!/usr/bin/env python3
"""Build the original sriramlab/FAME privately from a digest-verified source distribution."""
import argparse
import hashlib
import json
import os
from pathlib import Path, PurePosixPath
import shutil
import subprocess
import sys
import tarfile
import tempfile
import urllib.request
import zipfile

STUDY = "cfdd03f241400ff9dc045370540204013d65fb99"
TAG = "ff9398e6f9d339479ceeeb73e9935f36d2c0fb45"
EDITIONS = {
    "cfdd03f": (STUDY, "https://codeload.github.com/sriramlab/FAME/tar.gz/" + STUDY,
                {"a73f8e3d21008603aca1c2b318e150ef34130488100748821955dddec78a25e8",
                 "b595f6721505aa22f541d06131bc3cc7807989e6f16345d5bd6e8c48e4e99f0c"}),
    "1.0.0": (TAG, "https://zenodo.org/records/15814715/files/sriramlab/FAME-v1.0.0.zip",
              {"65e0d2c8c3c10444092ee39499afd04f135265afe7cef22fde68407052b0f201"})
}


def digest(path):
    with path.open("rb") as stream:
        result = hashlib.sha256()
        for block in iter(lambda: stream.read(1 << 20), b""):
            result.update(block)
        return result.hexdigest()


def extract(archive, target):
    def copy(name, stream):
        parts = PurePosixPath(name).parts
        if (len(parts) < 2 or not parts[0].startswith(("FAME-", "sriramlab-FAME-")) or
                any(p in ("/", "..") for p in parts) or
                parts[1] not in ("LICENSE", "CMakeLists.txt", "include", "src", "example") or
                any(p.startswith(".") for p in parts[1:])):
            return
        dest = target.joinpath(*parts[1:])
        dest.parent.mkdir(exist_ok=True, parents=True)
        with dest.open("xb") as output:
            shutil.copyfileobj(stream, output)

    if zipfile.is_zipfile(archive):
        with zipfile.ZipFile(archive) as src:
            for item in src.infolist():
                if not item.is_dir():
                    with src.open(item) as f:
                        copy(item.filename, f)
    else:
        with tarfile.open(archive, "r:gz") as src:
            for item in src:
                if item.isfile():
                    with src.extractfile(item) as f:
                        copy(item.name, f)
    if digest(target / "LICENSE") != "b5f8007073557a29c37e3f08919f9ff3cd55c02ef90ae849c7235307f2e63dcf":
        raise ValueError("Unexpected upstream license payload")


def main():
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("--version", choices=EDITIONS, default="cfdd03f")
    p.add_argument("--prefix", required=True, type=Path)
    group = p.add_mutually_exclusive_group(required=True)
    group.add_argument("--archive", type=Path)
    group.add_argument("--download", action="store_true")
    args = p.parse_args()
    pin, url, hashes = EDITIONS[args.version]
    prefix = args.prefix.absolute()
    if prefix.exists() or prefix.is_symlink():
        raise ValueError("Choose a new, unused --prefix")
    if not all(shutil.which(cmd) for cmd in ["cmake", "c++", "make"]):
        print("SKIP3. Install a C++ compiler, CMake, GNU make and Boost headers, then retry.", file=sys.stderr)
        return 3
    prefix.parent.mkdir(parents=True, exist_ok=True)
    with tempfile.TemporaryDirectory(prefix=".fame-build-", dir=prefix.parent) as td:
        tmp = Path(td)
        archive = args.archive
        if args.download:
            archive = tmp / "source.archive"
            req = urllib.request.Request(url, headers={"User-Agent": "OmicsMatic-FAME/1"})
            with urllib.request.urlopen(req, timeout=120) as r, archive.open("xb") as out:
                shutil.copyfileobj(r, out)
        archive_hash = digest(archive)
        if archive_hash not in hashes:
            raise ValueError("Wrong FAME archive SHA-256; restore the specified edition from ORIGINAL-REFERENCES.json")
        src, build, out = tmp / "source", tmp / "build", tmp / "install"
        src.mkdir()
        extract(archive, src)
        for cmd in [["cmake", "-S", str(src), "-B", str(build)],
                    ["cmake", "--build", str(build), "--parallel", "2"]]:
            result = subprocess.run(cmd, stdout=subprocess.PIPE, stderr=subprocess.STDOUT, text=True)
            if result.returncode:
                print(result.stdout[-8000:], file=sys.stderr)
                print("SKIP3. Build failed; install CMake, GNU make, C++ and Boost headers, then retry.", file=sys.stderr)
                return 3
        out.mkdir()
        exe = out / "GENIE_GxG"
        shutil.copy2(build / "GENIE_GxG", exe)
        example = src / "example"
        raw = tmp / "example.results"
        demo = subprocess.run([str(exe), "-g", str(example / "small"), "-p", str(example / "h2_0.5.pheno"),
                               "-gxgbin", "0", "-snp", "10", "-k", "10", "-jn", "10", "-o", str(raw),
                               "-annot", str(example / "single-bin/single.annot.small.txt")],
                              cwd=tmp, stdout=subprocess.PIPE, stderr=subprocess.STDOUT, text=True, timeout=120)
        import math
        lines = raw.read_text().splitlines() if raw.is_file() else []
        if demo.returncode or len(lines) != 3 or not all(
            len(row.split()) == 4 and row.split()[0] == f"sigma^2_{i}:" and row.split()[2] == "se:"
            and all(math.isfinite(float(row.split()[j])) for j in (1, 3)) for i, row in enumerate(lines)
        ):
            raise ValueError("Compiled FAME failed its original 200-person/100-SNP smoke test: " + demo.stdout[-1000:])
        sha = digest(exe)
        (out / "GENIE_GxG.source.tsv").write_text(pin + "\t" + sha + "\n", encoding="ascii")
        (out / "runtime.json").write_text(json.dumps({"version": args.version, "source_commit": pin,
            "source_url": url, "input_sha256": archive_hash, "binary_sha256": sha,
            "authored_single_bin_smoke": lines}, indent=2) + "\n")
        shutil.copy2(src / "LICENSE", out / "LICENSE")
        # Reserve exclusively. The prefix appears only after successful build and smoke test.
        prefix.mkdir()
        try:
            for product in out.iterdir():
                os.replace(product, prefix / product.name)
        except BaseException:
            for name in ("GENIE_GxG", "GENIE_GxG.source.tsv", "runtime.json", "LICENSE"):
                (prefix / name).unlink(missing_ok=True)
            prefix.rmdir()
            raise
        print(f"Installed {pin} with SHA-256 {sha} under {prefix}")
    return 0


if __name__ == "__main__":
    try:
        sys.exit(main())
    except (OSError, ValueError, subprocess.SubprocessError) as error:
        print("FAIL2. " + str(error) + ". Check the input archive and retry in a new prefix.", file=sys.stderr)
        sys.exit(2)
