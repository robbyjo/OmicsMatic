"""Install the checksum-pinned unmodified Linux x86-64 VerifyBamID2 2.0.1 release."""
import argparse
import gzip
import hashlib
import json
import os
from pathlib import Path
import platform
import shutil
import subprocess
import sys
import tempfile
import urllib.request

VERSION = "2.0.1"
COMMIT = "83a1c936ef2e1a8c9e78ed2d2e2d328adf0c6447"
URL = "https://github.com/Griffan/VerifyBamID/releases/download/2.0.1/VerifyBamID.Linux.x86-64.gz"
ARCHIVE_SHA = "74663b7f68b756788c4105714f987214d39cd09f57402f13e8711509bbd9ac59"
BINARY_SHA = "d7f90ed995ea756ed29cc962a6ed1cf9bf9eaf7eb7f5a46d1a3898c49621d1f1"


def digest(path):
    return hashlib.sha256(path.read_bytes()).hexdigest()


def verify(executable):
    if digest(executable) != BINARY_SHA:
        raise ValueError("Executable SHA-256 differs from the official unmodified release")
    result = subprocess.run([executable, "--help"], capture_output=True, text=True, timeout=30)
    if result.returncode != 1 or "Version:2.0.1" not in result.stderr + result.stdout:
        raise RuntimeError("Unexpected official --help banner or return status")


def install(prefix, archive):
    if platform.system() != "Linux" or platform.machine() not in {"x86_64", "amd64"}:
        print("SKIP3. This prebuilt release requires Linux x86-64. Run on a compatible Linux host.", file=sys.stderr)
        raise SystemExit(3)
    prefix = prefix.expanduser().resolve()
    prefix.parent.mkdir(parents=True, exist_ok=True)
    if prefix.exists():
        verify(prefix / "bin/VerifyBamID")
        return prefix / "bin/VerifyBamID"
    with tempfile.TemporaryDirectory(prefix=".verifybamid2-", dir=prefix.parent) as temp:
        stage = Path(temp)
        if archive is None:
            archive = stage / "download.gz"
            urllib.request.urlretrieve(URL, archive)
        if digest(archive) != ARCHIVE_SHA:
            raise ValueError("Compressed release SHA-256 differs from the verified asset")
        target = stage / "install/bin/VerifyBamID"
        target.parent.mkdir(parents=True)
        with gzip.open(archive, "rb") as src, target.open("xb") as dst:
            shutil.copyfileobj(src, dst)
        target.chmod(0o755)
        verify(target)
        receipt = {"version": VERSION, "tag_commit": COMMIT, "source": URL,
                   "archive_sha256": ARCHIVE_SHA, "binary_sha256": BINARY_SHA,
                   "license_banner": "MIT", "platform": "Linux x86-64"}
        (stage / "install/INSTALL.json").write_text(json.dumps(receipt, indent=2) + "\n")
        os.rename(stage / "install", prefix)
    return prefix / "bin/VerifyBamID"


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--prefix", type=Path, default=Path.home() / ".local/share/omicsmatic/verifybamid2/2.0.1")
    parser.add_argument("--archive", type=Path, help="Optional pre-downloaded official compressed release")
    args = parser.parse_args()
    print(install(args.prefix, args.archive))
