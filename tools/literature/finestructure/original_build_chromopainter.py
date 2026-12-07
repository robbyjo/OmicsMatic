"""Build the unmodified standalone UCL ChromoPainterV2 release for private academic use."""

import argparse
import hashlib
import json
import shutil
import subprocess
from pathlib import Path


COMMIT = "8431f656c9074459a6c5c51939b3b269887ace69"
SOURCE_SHA = "f5181e4827f3b9931f881bf13ae632ba7e41c664f7a24dadd079eff4ae7578d3"
LICENSE_SHA = "9b96c51c8734085964e27df1416d0ecebbd6c0c6a13b5a87d84208fd310c00bc"


def sha(path):
    with path.open("rb") as stream:
        return hashlib.file_digest(stream, "sha256").hexdigest()


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("source", type=Path, help="Original release directory containing the C file and LICENCE.txt")
    parser.add_argument("prefix", type=Path, help="New private runtime directory")
    parser.add_argument("--compiler", default="gcc")
    args = parser.parse_args()
    original = args.source.resolve()
    for name, digest in (("ChromoPainterv2.c", SOURCE_SHA), ("LICENCE.txt", LICENSE_SHA)):
        if sha(original / name) != digest:
            raise ValueError(f"Unexpected pinned source digest for {name}")
    root = args.prefix.resolve()
    root.mkdir(mode=0o700, parents=True)
    (root / "source").mkdir()
    (root / "bin").mkdir()
    for name in ("ChromoPainterv2.c", "LICENCE.txt"):
        shutil.copyfile(original / name, root / "source" / name)
    binary = root / "bin" / "ChromoPainterv2"
    gcc = shutil.which(args.compiler)
    if not gcc:
        raise FileNotFoundError(args.compiler)
    subprocess.run([gcc, "-Wall", "-o", binary, "ChromoPainterv2.c", "-lm", "-lz"],
                   cwd=root / "source", check=True)
    help_run = subprocess.run([binary, "-h"], capture_output=True, text=True)
    help_text = help_run.stdout + help_run.stderr
    if help_run.returncode != 1 or "-iM" not in help_text or "-in" not in help_text:
        raise RuntimeError("The original ChromoPainterV2 help signature did not match")
    receipt = dict(source_commit=COMMIT, source_sha256=sha(root / "source" / "ChromoPainterv2.c"),
                   license_sha256=sha(root / "source" / "LICENCE.txt"), executable_sha256=sha(binary),
                   compiler=gcc, compiler_version=subprocess.check_output(
                       [gcc, "-dumpfullversion"], text=True).strip(),
                   compile_command="gcc -Wall -o ChromoPainterv2 ChromoPainterv2.c -lm -lz",
                   unchanged_since_parent_commit="9eb996ed5e7a9c5aa2c339edbf812deb48ac81af",
                   commit_only_change=[["ChromoPainterv2", "removed"]])
    (root / "ORIGINAL-BUILD.json").write_text(json.dumps(receipt, indent=2) + "\n")


if __name__ == "__main__":
    main()
