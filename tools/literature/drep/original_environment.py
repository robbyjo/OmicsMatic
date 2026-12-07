"""Restore the qualified Linux dRep environment from the original PyPI source and explicit conda package records."""

import argparse
import hashlib
import json
import os
import subprocess
import tarfile
import tempfile
from pathlib import Path


def digest(path):
    with path.open("rb") as stream:
        return hashlib.file_digest(stream, "sha256").hexdigest()


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--lock", type=Path, required=True)
    parser.add_argument("--source", type=Path, required=True, help="Unmodified drep-2.6.2.tar.gz")
    parser.add_argument("--micromamba", type=Path, required=True)
    parser.add_argument("--prefix", type=Path, required=True, help="New private installation directory")
    args = parser.parse_args()
    lock = json.loads(args.lock.read_text())
    assert lock["platform"] == "linux-64" and digest(args.source) == lock["drep"]["pypi_sha256"]
    prefix = args.prefix.resolve()
    if prefix.exists():
        raise FileExistsError(prefix)
    prefix.parent.mkdir(mode=0o700, parents=True, exist_ok=True)
    with tempfile.TemporaryDirectory() as scratch:
        env = {**os.environ, "MAMBA_ROOT_PREFIX": str(Path(scratch) / "cache"),
               "PIP_CACHE_DIR": str(Path(scratch) / "pip"), "PYTHONNOUSERSITE": "1"}
        explicit = Path(scratch) / "packages.txt"
        packages = lock["packages"]
        explicit.write_text("@EXPLICIT\n" + "".join(p["url"] + "#" + p["md5"] + "\n" for p in packages))
        subprocess.run([args.micromamba.resolve(), "create", "-y", "--no-rc", "-p", prefix,
                        "-f", explicit], env=env, check=True)
        records = {r["name"]: r for p in (prefix / "conda-meta").glob("*.json")
                   for r in [json.loads(p.read_text())]}
        assert len(records) == len(packages)
        for p in packages:
            assert all(records[p["name"]][k] == p[k] for k in ("version", "build", "sha256"))
        env["PATH"] = str(prefix / "bin") + os.pathsep + env.get("PATH", "")
        subprocess.run([prefix / "bin/python", "-m", "pip", "install", "--no-deps", "--no-build-isolation",
                        args.source.resolve()], env=env, check=True)
        package = prefix / "lib/python3.9/site-packages"
        with tarfile.open(args.source) as archive:
            for name, expected in lock["drep"]["author_repository_files_equal_to_source_distribution"].items():
                assert hashlib.sha256(archive.extractfile("drep-2.6.2/" + name).read()).hexdigest() == expected
                if name.startswith("drep/"):
                    assert digest(package / name) == expected
        result = subprocess.run([prefix / "bin/dRep", "-h"], env=env, capture_output=True, text=True, check=True)
        assert "dRep v2.6.2" in result.stdout
        print(f"Verified dRep 2.6.2 with {len(packages)} pinned dependency packages")


if __name__ == "__main__":
    main()
