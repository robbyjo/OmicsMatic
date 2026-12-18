# SPDX-License-Identifier: GPL-3.0-or-later
"""Private Linux x86_64 P027 runtime. No changes to system packages."""
import argparse
import hashlib
import json
from pathlib import Path
import os
import platform
import shutil
import subprocess
import sys
import tarfile
import tempfile
import urllib.request
import zipfile


def check(condition, message):
    if not condition:
        raise ValueError(message)


def main():
    ap = argparse.ArgumentParser(description=__doc__)
    ap.add_argument("--prefix", type=Path, required=True)
    ap.add_argument("--allow-download", action="store_true")
    ap.add_argument("--archives", type=Path, help="Directory of already downloaded upstream archives")
    args = ap.parse_args()
    if sys.version_info < (3, 11):
        raise OSError("Use Python 3.11 or later")
    if not args.allow_download:
        raise PermissionError("Review runtimes.json and use --allow-download for archives and Cutadapt")
    if platform.system() != "Linux" or platform.machine() != "x86_64":
        raise OSError("Use Linux x86_64")
    for exe in ("perl", "java", "samtools", "gzip", "zcat", "python3"):
        if not shutil.which(exe):
            raise FileNotFoundError("Install " + exe)
    dest = args.prefix.absolute()
    if os.path.lexists(dest):
        raise FileExistsError(dest)
    pins = json.loads(Path(__file__).with_name("runtimes.json").read_text())
    with tempfile.TemporaryDirectory(dir=dest.parent) as folder:
        root = Path(folder) / "install"
        binaries = root / "bin"
        binaries.mkdir(parents=True)
        for key, entry in pins.items():
            name = Path(entry["name"]).name
            archive = (args.archives or Path(folder)) / name
            if not args.archives:
                with urllib.request.urlopen(entry["url"], timeout=180) as src, archive.open("xb") as out:
                    shutil.copyfileobj(src, out)
            with archive.open("rb") as f:
                check(hashlib.file_digest(f, "sha256").hexdigest() == entry["sha256"], "Archive mismatch " + name)
            if key == "bowtie2":
                with zipfile.ZipFile(archive) as z:
                    for exe in ("bowtie2", "bowtie2-build", "bowtie2-build-s", "bowtie2-build-l",
                                "bowtie2-align-s", "bowtie2-align-l", "bowtie2-inspect",
                                "bowtie2-inspect-s", "bowtie2-inspect-l"):
                        path = binaries / exe
                        path.write_bytes(z.read("bowtie2-2.5.1-linux-x86_64/" + exe))
                        path.chmod(0o755)
            else:
                with tarfile.open(archive) as t:
                    for item in t:
                        if not item.isfile():
                            continue
                        n = item.name
                        if n in ("bin/STAR", "bin/trim_galore") or n.startswith("opt/fastqc-0.11.8/"):
                            target = root / n
                        elif n == "share/picard-2.18.7-2/picard.jar":
                            target = root / "picard.jar"
                        else:
                            continue
                        check(target.resolve().is_relative_to(root), "Invalid path")
                        target.parent.mkdir(parents=True, exist_ok=True)
                        with target.open("xb") as f:
                            shutil.copyfileobj(t.extractfile(item), f)
                        target.chmod(0o755 if item.mode & 0o111 else 0o644)
        (binaries / "fastqc").symlink_to("../opt/fastqc-0.11.8/fastqc")
        subprocess.run([sys.executable, "-m", "pip", "install", "--no-cache-dir", "--disable-pip-version-check",
                        "--target", root / "cutadapt", "cutadapt==4.9"], check=True)
        wrapper = binaries / "cutadapt"
        wrapper.write_text('#!/bin/sh\nbase=$(dirname "$0")/../cutadapt\n'
                           'export PYTHONPATH="$base"\nexec "$base/bin/cutadapt" "$@"\n')
        wrapper.chmod(0o755)
        env = dict(os.environ, PATH=str(binaries) + os.pathsep + os.environ["PATH"])
        for exe, token in [("STAR", "2.7.9a"), ("bowtie2", "2.5.1"), ("fastqc", "0.11.8"),
                           ("trim_galore", "0.6.2"), ("cutadapt", "4.9")]:
            result = subprocess.run([exe, "--version"], env=env, stdout=subprocess.PIPE, stderr=subprocess.STDOUT)
            check(result.returncode == 0 and token.encode() in result.stdout, f"Check {exe} {result.stdout[:180]}")
        version = subprocess.run(["java", "-jar", root / "picard.jar", "MarkDuplicates", "--version"],
                                 stdout=subprocess.PIPE, stderr=subprocess.STDOUT).stdout
        check(b"2.18.7" in version, f"Check Picard and Java {version[:200]}")
        check(not os.path.lexists(dest), "Prefix already exists")
        root.rename(dest)
    print("Verified private installation", dest)


if __name__ == "__main__":
    try:
        main()
    except (OSError, subprocess.CalledProcessError) as exc:
        print("SKIP3. Supply a compatible private installation or restore download access.", exc, file=sys.stderr)
        sys.exit(3)
    except Exception as exc:
        print("FAIL2. Check archive hashes and runtime prerequisites.", exc, file=sys.stderr)
        sys.exit(2)
