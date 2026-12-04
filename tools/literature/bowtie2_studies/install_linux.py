"""Install one checksum-pinned Linux x86_64 Bowtie 2 release in a private prefix."""
import argparse
import hashlib
import json
import os
import platform
import shutil
import subprocess
import sys
import tempfile
import urllib.request
import zipfile
from pathlib import Path

RECORD = Path(__file__).resolve().parents[3] / "docs/literature/bowtie2-studies/RUNTIMES.json"


def verify(prefix, pins, version):
    for name, expected in pins.items():
        binary = prefix / name
        if not binary.is_file() or binary.is_symlink() or hashlib.sha256(binary.read_bytes()).hexdigest() != expected["sha256"]:
            raise ValueError(f"Unexpected or missing executable {binary}")
        report = subprocess.check_output([binary,"--version"],text=True,stderr=subprocess.STDOUT,timeout=30)
        if not report.splitlines()[0].endswith(" version "+version):
            raise ValueError(f"Unexpected edition reported by {binary}")


def install(version, destination, allow_download):
    if sys.platform != "linux" or platform.machine() != "x86_64":
        raise ValueError("Use an authorized Linux x86_64 host for these release archives.")
    record = json.loads(RECORD.read_text())[version]
    if destination.is_symlink():
        raise ValueError("Choose a private installation directory without a symbolic link at the destination.")
    if destination.exists():
        verify(destination,record["executables"],version)
        return
    if not allow_download:
        raise ValueError("Supply the installed edition via --bowtie-home or rerun this installer with --allow-download where permitted.")
    destination.parent.mkdir(parents=True,exist_ok=True)
    with tempfile.TemporaryDirectory(prefix=".bowtie2-",dir=destination.parent) as tmp:
        work = Path(tmp)
        archive = work / "release.zip"
        with urllib.request.urlopen(record["source"],timeout=180) as response, archive.open("xb") as out:
            shutil.copyfileobj(response,out)
        with archive.open("rb") as source:
            digest = hashlib.file_digest(source,"sha256").hexdigest()
        if digest != record["archive_sha256"]:
            raise ValueError("Downloaded archive checksum differs. Verify the upstream release before retrying.")
        stage = work / "runtime"
        stage.mkdir(mode=0o700)
        with zipfile.ZipFile(archive) as bundle:
            for name in record["executables"]:
                matches = [p for p in bundle.namelist() if p.endswith("/"+name)]
                if len(matches) != 1:
                    raise ValueError(f"Missing or ambiguous archive member {name}")
                binary = stage / name
                with bundle.open(matches[0]) as src, binary.open("xb") as out:
                    shutil.copyfileobj(src,out)
                binary.chmod(0o750)
        verify(stage,record["executables"],version)
        try:
            os.rename(stage,destination)
        except OSError:
            if not destination.is_dir():
                raise
            verify(destination,record["executables"],version)


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--version",choices=sorted(json.loads(RECORD.read_text())),required=True)
    parser.add_argument("--environment",type=Path,required=True)
    parser.add_argument("--allow-download",action="store_true")
    args = parser.parse_args()
    try:
        install(args.version,args.environment.absolute(),args.allow_download)
        print(f"Verified Bowtie 2 {args.version} in {args.environment}")
    except (OSError,ValueError,subprocess.SubprocessError,zipfile.BadZipFile) as error:
        print(f"ANALYSIS SKIPPED — Bowtie 2 {args.version} is unavailable. {error}",file=sys.stderr)
        sys.exit(3)
