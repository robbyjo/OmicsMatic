"""Build a private, unmodified BWA runtime from a pinned release on Linux."""
import argparse
import hashlib
import json
import os
from pathlib import Path
import shutil
import subprocess
import sys
import tarfile
import tempfile
import urllib.request

RELEASES = {
    "0.7.17-r1188": ("v0.7.17", "980b9591b61c60042c4a39b9e31ccaad8d17ff179d44d347997825da3fdf47fd"),
    "0.7.19-r1273": ("v0.7.19", "cdff5db67652c5b805a3df08c4e813a822c65791913eccfb3cf7d528588f37bc"),
}


def install(args):
    dest = args.environment.absolute()
    if dest.exists() or dest.is_symlink():
        raise ValueError("Choose a new private runtime directory; the destination already exists")
    if sys.platform != "linux" or not args.allow_download or not args.allow_source_build:
        print("ANALYSIS SKIPPED. Use Linux and allow both download and source build, or supply an existing matching binary.", file=sys.stderr)
        return 3
    if not all(shutil.which(x) for x in ("gcc","make","ar")):
        print("ANALYSIS SKIPPED. Supply gcc, make, ar and zlib development headers, or an existing matching binary.", file=sys.stderr)
        return 3
    tag, digest = RELEASES[args.version]
    url = "https://codeload.github.com/lh3/bwa/tar.gz/refs/tags/" + tag
    dest.parent.mkdir(parents=True, exist_ok=True)
    with tempfile.TemporaryDirectory(prefix=".bwa-build-", dir=dest.parent) as temp:
        work = Path(temp)
        with urllib.request.urlopen(url, timeout=45) as stream:
            data = stream.read(2**20)
        if hashlib.sha256(data).hexdigest() != digest:
            raise ValueError("Tagged BWA archive checksum mismatch. Check the release and source URL.")
        archive = work/"source.tar.gz"
        archive.write_bytes(data)
        with tarfile.open(archive) as bundle:
            bundle.extractall(work, filter="data")
        src = work/("bwa-"+tag[1:])
        flags = "-O2 -Wall -Wno-unused-function -std=gnu11" + (" -fcommon" if tag=="v0.7.17" else "")
        command = ["make","-j2","CC=gcc","CFLAGS="+flags]
        build = subprocess.run(command, cwd=src, capture_output=True, timeout=600)
        if build.returncode:
            print(build.stderr.decode(errors="replace")[-3000:], file=sys.stderr)
            print("ANALYSIS SKIPPED. Correct the native compiler or zlib dependency and rerun the build.", file=sys.stderr)
            return 3
        binary = src/"bwa"
        probe = subprocess.run([binary], capture_output=True, timeout=15)
        if probe.returncode != 1 or ("Version: "+args.version).encode() not in probe.stderr.splitlines():
            raise ValueError("Built executable failed its exact-version probe")
        complete = work/"runtime"
        complete.mkdir(mode=0o700)
        shutil.copy2(binary,complete/"bwa")
        shutil.copy2(src/"COPYING",complete/"COPYING")
        (complete/"build.log").write_bytes(build.stdout + b"\n" + build.stderr)
        receipt = dict(version=args.version, archive=url, archive_sha256=digest,
                       binary_sha256=hashlib.sha256(binary.read_bytes()).hexdigest(), command=command,
                       compiler=subprocess.check_output(["gcc","--version"],text=True).splitlines()[0],
                       compiler_warnings=sum(b"warning:" in l for l in build.stderr.splitlines()))
        (complete/"build.json").write_text(json.dumps(receipt,indent=2)+"\n",encoding="utf-8")
        # Reserve the final directory exclusively; never replace another installation.
        dest.mkdir(mode=0o700)
        try:
            for name in ("bwa","COPYING","build.log","build.json"):
                os.replace(complete/name,dest/name)
        except OSError:
            print("INSTALL FAILED. Inspect the incomplete private runtime and retry with a new directory.", file=sys.stderr)
            raise
    if receipt["compiler_warnings"]:
        print(f"BUILD WARNING: {receipt['compiler_warnings']} compiler warnings. Review {dest/'build.log'} before changing the runtime or its build settings.", file=sys.stderr)
    print(json.dumps(receipt))
    return 0


if __name__ == "__main__":
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("--version",required=True,choices=RELEASES)
    p.add_argument("--environment",type=Path,required=True)
    p.add_argument("--allow-download",action="store_true")
    p.add_argument("--allow-source-build",action="store_true")
    try:
        sys.exit(install(p.parse_args()))
    except (OSError, subprocess.SubprocessError) as error:
        print("ANALYSIS SKIPPED. Repair the reported build or access problem and retry in a new directory.",error,file=sys.stderr)
        sys.exit(3)
    except (ValueError, tarfile.TarError) as error:
        print("INSTALL FAILED.",error,file=sys.stderr)
        sys.exit(2)
