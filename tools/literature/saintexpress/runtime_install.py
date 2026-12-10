#!/usr/bin/env python3
"""Install the upstream, unchanged SAINTexpress-spc 3.6.1 executable into a new private directory."""
import argparse
import hashlib
import io
import json
from pathlib import Path
import platform
import subprocess
import sys
import tempfile
import urllib.request
import zipfile

ARCHIVE = "SAINTexpress_v3.6.1__2015-05-03.zip"
ZIP_SHA = "5b14c10620194b76712a3d2be53b48ea9c5f526d37f58b6f7f4a1cf1e9f793bd"
ZIP_BYTES = 11921911
RELEASE = ARCHIVE[:-4]
BINARIES = {
    "Linux": ("Linux64/SAINTexpress-spc", "03b0d5c929bf9634c29fba2d25f13a89c9a7531a3d78e31c7066d4f78fe349a0"),
    "Windows": ("Windows64/SAINTexpress-spc.exe", "bff7530721c983d3a14123dc8b5d38b697026485f6e9a3da8d9fed27d9953b2b"),
}

def download():
    mirrors = ["downloads.sourceforge.net", "master.dl.sourceforge.net", "netix.dl.sourceforge.net"]
    urls = [f"https://{host}/project/saint-apms/{ARCHIVE}" for host in mirrors]
    urls.append(f"https://sourceforge.net/projects/saint-apms/files/{ARCHIVE}/download")
    failures = []
    for url in urls:
        try:
            request = urllib.request.Request(url, headers={"User-Agent": "curl/8.1"})
            with urllib.request.urlopen(request, timeout=45) as response:
                data = response.read(ZIP_BYTES + 1)
            if len(data) == ZIP_BYTES and hashlib.sha256(data).hexdigest() == ZIP_SHA:
                return data
            failures.append(f"{url}: unexpected archive digest")
        except OSError as exc:
            failures.append(f"{url}: {exc}")
    raise ValueError("; ".join(failures) + ". Restore ORIGINAL-REFERENCES.json's exact generation and use --archive.")

def main():
    parser = argparse.ArgumentParser(description=__doc__)
    source = parser.add_mutually_exclusive_group(required=True)
    source.add_argument("--archive", type=Path, help="local original SourceForge ZIP")
    source.add_argument("--download", action="store_true", help="download the exact public release")
    parser.add_argument("--prefix", required=True, type=Path, help="new output directory")
    args = parser.parse_args()
    system = platform.system()
    if system not in BINARIES or platform.machine().lower() not in {"x86_64", "amd64"}:
        raise ValueError("The release ships Linux x86-64 and Windows x64 binaries. Build the original source for other systems.")
    target = args.prefix.resolve()
    if target.exists():
        raise ValueError(f"Prefix already exists: {target}")
    data = args.archive.read_bytes() if args.archive else download()
    if len(data) != ZIP_BYTES or hashlib.sha256(data).hexdigest() != ZIP_SHA:
        raise ValueError("Original archive SHA-256 or length mismatch; restore the exact release.")
    member, digest = BINARIES[system]
    with zipfile.ZipFile(io.BytesIO(data)) as upstream:
        binary = upstream.read(f"{RELEASE}/Precompiled_binaries/{member}")
    if hashlib.sha256(binary).hexdigest() != digest:
        raise ValueError("Executable checksum differs from the original release.")
    target.parent.mkdir(parents=True, exist_ok=True)
    with tempfile.TemporaryDirectory(dir=target.parent, prefix=".saintexpress-") as tmp:
        stage = Path(tmp) / "runtime"
        stage.mkdir()
        exe = stage / Path(member).name
        exe.write_bytes(binary)
        exe.chmod(0o755)
        proc = subprocess.run([str(exe), "--version", "--help"], cwd=stage, capture_output=True, text=True, timeout=60)
        if proc.returncode or "SAINT express version 3.6.1" not in proc.stdout.splitlines() or "USAGE: SAINTexpress-spc " not in proc.stdout:
            raise ValueError(f"Upstream executable identity probe failed. Check the platform libraries: {proc.stderr.strip()}")
        receipt = dict(status="PASS", engine="SAINTexpress-spc", version="3.6.1", platform=system,
                       archive=ARCHIVE, archive_sha256=ZIP_SHA, member=member, binary_sha256=digest)
        (stage / "INSTALL.json").write_text(json.dumps(receipt, indent=2) + "\n", encoding="utf-8")
        if target.exists():
            raise ValueError(f"Prefix appeared during installation: {target}")
        stage.rename(target)
    print(target / Path(member).name)

if __name__ == "__main__":
    try:
        main()
    except (OSError, ValueError, KeyError, subprocess.SubprocessError, zipfile.BadZipFile) as exc:
        sys.exit(str(exc))
