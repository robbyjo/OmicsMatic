"""Restore the qualified Linux x86-64 CPU-enabled ColabFold runtime into a new prefix."""
import argparse
import hashlib
import json
import os
from pathlib import Path
import subprocess
import tarfile

from original_weights import restore


def main():
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("--prefix", type=Path, required=True)
    p.add_argument("--refs", type=Path, required=True, help="Directory containing the original CPython archive.")
    p.add_argument("--cache", type=Path, required=True)
    p.add_argument("--micromamba", type=Path, required=True)
    p.add_argument("--without-weights", action="store_true")
    args = p.parse_args()
    destination = args.prefix.absolute()
    destination.mkdir(parents=True, exist_ok=False)
    cache = args.cache.absolute()
    cache.mkdir(parents=True, exist_ok=True)
    tools = Path(__file__).parent
    archive = args.refs / "cpython-3.10.18+20250712-x86_64-unknown-linux-gnu-install_only.tar.gz"
    with archive.open("rb") as stream:
        if hashlib.file_digest(stream, "sha256").hexdigest() != "6153ed29e70fdd9504501b7deee7e95f45810c9eaa681c492fedafc8c8a1f92b":
            raise ValueError("Wrong published Python binary archive.")
    with tarfile.open(archive) as tf:
        tf.extractall(destination, filter="data")
    python = destination / "python/bin/python3"
    env = os.environ.copy()
    env.update(PIP_CACHE_DIR=str(cache / "pip"), MAMBA_ROOT_PREFIX=str(cache / "mamba"))
    subprocess.run([str(python), "-m", "pip", "install", "--no-deps", "--require-hashes",
                    "-r", str(tools / "original_pip.txt")], env=env, check=True)
    amber = destination / "amber"
    # Explicit package URL closure. The CPU platform needs FFTW and the CPU plugin.
    subprocess.run([str(args.micromamba), "create", "-y", "--no-rc", "-p", str(amber),
                    "--file", str(tools / "original_conda.txt")], env=env, check=True)
    conda_expected = json.loads((tools / "original_conda_sha256.json").read_text())
    records = [json.loads(f.read_text()) for f in (amber / "conda-meta").glob("*.json")]
    actual = {}
    for record in records:
        distribution = cache / "mamba" / "pkgs" / record["fn"]
        with distribution.open("rb") as stream:
            actual[record["fn"]] = hashlib.file_digest(stream, "sha256").hexdigest()
    if actual != conda_expected:
        raise ValueError("Complete compressed OpenMM CPU dependency hashes differ from the lock.")
    site = "lib/python3.10/site-packages"
    for name in ("openmm","simtk","pdbfixer"):
        (destination / "python" / site / name).symlink_to(amber / site / name, target_is_directory=True)
    subprocess.run([str(python), "-I", "-c", "import openmm,pdbfixer; from colabfold.batch import main; "
                    "assert openmm.version.short_version=='7.7.0'; openmm.Platform.getPlatformByName('CPU')"],
                   env=env, check=True)
    if not args.without_weights:
        for family in ("ptm", "multimer_v3"):
            record = restore(family, cache, destination / "data")
            (destination / ("weights-" + family + ".json")).write_text(json.dumps(record, indent=2) + "\n")


if __name__ == "__main__":
    main()
