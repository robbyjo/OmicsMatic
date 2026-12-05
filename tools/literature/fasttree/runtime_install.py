"""Build the authors' unmodified serial FastTree 2.1.10 or 2.1.11 into a private installation."""
import argparse
import hashlib
import json
import os
from pathlib import Path
import platform
import shutil
import subprocess
from tempfile import TemporaryDirectory
from urllib.request import urlopen

COMMIT = "e374aac5a817b3a7a025e95ad2cf4b4c49c73323"
HASHES = {
    "2.1.10": "54cb89fc1728a974a59eae7a7ee6309cdd3cddda9a4c55b700a71219fc6e926d",
    "2.1.11": "9026ae550307374be92913d3098f8d44187d30bea07902b9dcbfb123eaa2050f",
}


def source_url(version):
    return f"https://raw.githubusercontent.com/morgannprice/fasttree/{COMMIT}/old/FastTree-{version}.c"


def digest(path):
    return hashlib.sha256(path.read_bytes()).hexdigest()


def install(version, base, sources=None):
    root = base / version
    marker = root / "RUNTIME.json"
    expected = HASHES[version]
    compiler = shutil.which("gcc")
    if not compiler:
        raise RuntimeError("Install GCC and the system C math library, then retry")
    if root.exists():
        if not marker.is_file():
            raise RuntimeError(f"Installation in progress or incomplete at {root}; inspect it and choose a new prefix")
        info = json.loads(marker.read_text())
        if (info["source_sha256"] != expected or digest(root / "bin/FastTree") != info["executable_sha256"]
                or digest(root / "source/FastTree.c") != expected):
            raise ValueError(f"Existing installation differs from its source or executable pin at {root}")
        return info
    base.mkdir(exist_ok=True, parents=True)
    root.mkdir()
    try:
        (root / "source").mkdir()
        (root / "bin").mkdir()
        source = root / "source/FastTree.c"
        if sources:
            shutil.copyfile(sources / f"FastTree-{version}.c", source)
        else:
            with urlopen(source_url(version), timeout=60) as upstream, source.open("xb") as dst:
                shutil.copyfileobj(upstream, dst)
        if digest(source) != expected:
            raise ValueError("Historical source SHA-256 mismatch")
        # No OPENMP or threaded startup, no architecture-specific dispatch.
        flags = ["-O3", "-finline-functions", "-funroll-loops"]
        binary = root / "bin/FastTree"
        with TemporaryDirectory(dir=root) as tmp:
            candidate = Path(tmp) / "FastTree"
            subprocess.run([compiler, *flags, str(source), "-lm", "-o", str(candidate)], check=True)
            check = subprocess.run([str(candidate), "-help"], capture_output=True, text=True, check=True)
            banner = (check.stdout + check.stderr).splitlines()[0]
            if f"FastTree {version} " not in banner:
                raise RuntimeError("Compiled executable did not identify the requested historical edition")
            candidate.replace(binary)
            manifest = dict(version=version, banner=banner, source=source_url(version), source_commit=COMMIT,
                            source_sha256=expected, executable_sha256=digest(binary), compiler=compiler,
                            compiler_version=subprocess.check_output([compiler, "--version"], text=True).splitlines()[0],
                            compiler_flags=flags, arch=platform.machine(), serial=True, source_modified=False)
            staged = Path(tmp) / "RUNTIME.json"
            staged.write_text(json.dumps(manifest, indent=2) + "\n", encoding="utf-8")
            staged.replace(marker)
        return manifest
    except Exception as error:
        raise RuntimeError(f"FastTree installation at {root} is incomplete. Inspect it, then retry in a fresh prefix.") from error


if __name__ == "__main__":
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("version", choices=HASHES)
    p.add_argument("--prefix", type=Path, default=Path.home() / ".local/opt/omicsmatic/fasttree")
    p.add_argument("--sources", type=Path, help="Directory containing pinned originals from the reference inventory")
    args = p.parse_args()
    print(json.dumps(install(args.version, args.prefix, args.sources), indent=2))
