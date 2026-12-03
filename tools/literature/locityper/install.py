"""Install a locked public Locityper Linux environment in a new prefix."""
import argparse
import hashlib
import json
import os
from pathlib import Path
import platform
import shutil
import subprocess
import sys
import tarfile
import tempfile
import urllib.request

MAMBA = "https://conda.anaconda.org/conda-forge/linux-64/micromamba-2.3.3-0.tar.bz2"
DIGEST = "e7274528ceb9c20d048a428d6c22d7e02e268f8ffb762c4c365422347c8b8ba2"
REVISION = "62085def7ea9016a806b9e24265e52433cf5fad9"
SOURCE_DIGEST = "4640f345dffdb179a52b1418438c59f744d82796f1fff32642af38c3e4b70969"


def acquire(work):
    archive = work / "micromamba.tar.bz2"
    with urllib.request.urlopen(MAMBA, timeout=90) as src, archive.open("wb") as dest:
        shutil.copyfileobj(src, dest)
    with archive.open("rb") as stream:
        if hashlib.file_digest(stream, "sha256").hexdigest() != DIGEST:
            raise ValueError("Micromamba archive checksum mismatch. Recheck the source.")
    binary = work / "micromamba"
    with tarfile.open(archive) as tar:
        member = tar.getmember("bin/micromamba")
        if not member.isfile():
            raise ValueError("Expected a regular micromamba executable")
        with tar.extractfile(member) as src, binary.open("xb") as dest:
            shutil.copyfileobj(src, dest)
    binary.chmod(0o700)
    return binary


def environment(manager, prefix, lock, work):
    spec = Path(__file__).with_name(lock)
    entries = spec.read_text().splitlines()[1:]
    expected = {r.rsplit("/", 1)[1].split("#")[0]: r.split("#")[1] for r in entries}
    subprocess.run([str(manager), "create", "-y", "--no-rc", "-p", str(prefix), "-f", str(spec)],
                   env=dict(os.environ, MAMBA_ROOT_PREFIX=str(work/"cache")), check=True)
    records = [json.loads(f.read_text()) for f in (prefix/"conda-meta").glob("*.json")]
    if {p["fn"]: p["sha256"] for p in records} != expected:
        raise ValueError("Installed conda package checksums differ from "+lock)


def legacy(manager, prefix, work):
    environment(manager, prefix, "legacy-deps.explicit", work)
    compiler = work / "rust"
    environment(manager, compiler, "rust-build.explicit", work)
    url = "https://codeload.github.com/tprodanov/locityper/tar.gz/"+REVISION
    archive = work / "source.tar.gz"
    with urllib.request.urlopen(url, timeout=90) as src, archive.open("wb") as dest:
        shutil.copyfileobj(src, dest)
    with archive.open("rb") as stream:
        if hashlib.file_digest(stream, "sha256").hexdigest() != SOURCE_DIGEST:
            raise ValueError("Legacy Locityper source checksum mismatch")
    with tarfile.open(archive) as tar:
        tar.extractall(path=work, filter="data")
    source = work / ("locityper-"+REVISION)
    shutil.copyfile(Path(__file__).with_name("legacy-Cargo.lock"), source/"Cargo.lock")
    subprocess.run([str(compiler/"bin/cargo"), "build", "--release", "--locked",
                    "--no-default-features", "-j", "2"], cwd=source,
                   env=dict(os.environ, CARGO_HOME=str(work/"cargo"), PATH=str(compiler/"bin")+os.pathsep+os.environ["PATH"]), check=True)
    shutil.copy2(source/"target/release/locityper", prefix/"bin/locityper")


def install(args):
    if not args.allow_install or (platform.system(), platform.machine()) != ("Linux", "x86_64"):
        print("SKIPPED. Use an authorized Linux x86_64 host with --allow-install, or supply an existing matching prefix to --home.", file=sys.stderr)
        return 3
    prefix = args.home.absolute()
    prefix.parent.mkdir(parents=True, exist_ok=True)
    with tempfile.TemporaryDirectory(dir=prefix.parent) as temp:
        work = Path(temp)
        manager = args.micromamba.resolve(strict=True) if args.micromamba else acquire(work)
        prefix.mkdir(mode=0o700)  # Exclusive. Never alter an existing prefix.
        try:
            if args.edition == "0.10.9":
                legacy(manager, prefix, work)
            else:
                environment(manager, prefix, "linux-64.explicit", work)
            actual = subprocess.check_output([str(prefix/"bin/locityper"), "--version"], text=True, stderr=subprocess.STDOUT)
            if "locityper v"+args.edition not in actual.splitlines():
                raise ValueError("Unexpected Locityper version")
        except BaseException:
            shutil.rmtree(prefix)
            raise
    print("Installed Locityper", args.edition, "in", prefix)
    return 0


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--home", type=Path, required=True)
    parser.add_argument("--edition", choices=("0.10.9", "0.18.0"), default="0.18.0")
    parser.add_argument("--allow-install", action="store_true")
    parser.add_argument("--micromamba", type=Path, help="Optional existing micromamba executable")
    try:
        sys.exit(install(parser.parse_args()))
    except (OSError, ValueError, KeyError, subprocess.SubprocessError, tarfile.TarError) as error:
        print("LOCITYPER INSTALL FAILED.", error, "Check the source, disk space, network and write permissions. Skip runtime analyses until installation succeeds.", file=sys.stderr)
        sys.exit(2)
