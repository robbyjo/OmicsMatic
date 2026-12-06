"""Verify both KIN distributions against the pinned source and export an explicit environment lock."""
import argparse
import hashlib
import importlib
import importlib.metadata as metadata
import json
from pathlib import Path
import subprocess
import sys

COMMIT = "730066c8d5da174692c5fc66b7a276147e3a705f"


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("source", type=Path)
    parser.add_argument("out", type=Path)
    parser.add_argument("lock", type=Path)
    args = parser.parse_args()
    prefix = Path(sys.prefix)
    packages, locks = {}, ["@EXPLICIT"]
    for path in sorted((prefix / "conda-meta").glob("*.json")):
        record = json.loads(path.read_text())
        packages[record["name"]] = record["version"]
        locks.append(record["url"] + "#" + record["md5"])
    for pkg, version in {"python": "3.8.15", "numpy": "1.21.1", "scipy": "1.8.0", "pandas": "1.3.1", "numba": "0.55.1",
                         "pysam": "0.19.0", "pybedtools": "0.9.0", "samtools": "1.15.1", "bcftools": "1.15.1"}.items():
        if packages[pkg] != version:
            raise ValueError("Dependency version differs: " + pkg)
    with args.lock.open("x") as lock:
        lock.write("\n".join(locks) + "\n")
    modules = {}
    for project, source_dir in [("KIN","kin"), ("KINgaroo","kingaroo")]:
        original = args.source / "pypackage" / source_dir / project
        installed = Path(importlib.import_module(project).__file__).parent
        digests = {}
        if metadata.version(project) != "0.1.0":
            raise ValueError("Unexpected package version")
        for path in sorted(original.rglob("*.py")):
            rel = path.relative_to(original)
            if path.read_bytes() != (installed / rel).read_bytes():
                raise ValueError("Installed source differs: " + str(rel))
            digests[str(rel)] = hashlib.sha256(path.read_bytes()).hexdigest()
        subprocess.run([str(prefix / "bin" / project), "--help"], check=True, stdout=subprocess.DEVNULL)
        modules[project] = dict(distribution_version=metadata.version(project), original_source_exact_sha256=digests)
    subprocess.run([sys.executable,"-m","pip","check"], check=True)
    result = dict(status="PASS", repository="https://github.com/DivyaratanPopli/Kinship_Inference", commit=COMMIT,
                  prefix=str(prefix), python=sys.version.split()[0], conda_packages=len(packages), explicit_lock_sha256=hashlib.sha256(args.lock.read_bytes()).hexdigest(),
                  modules=modules, dependencies={k:packages[k] for k in ["python","numpy","scipy","pandas","numba","pysam","pybedtools","samtools","bcftools","bedtools"]},
                  license="Repository LICENCE is GPL-3.0. Each installed Python package also contains its own MIT LICENSE, copyright Max Planck Institute for Evolutionary Anthropology (2022).",
                  version_note="The authors name their documented environment kin-3.1.3. At this pinned revision, both installed Python package metadata versions are 0.1.0.")
    with args.out.open("x") as out:
        json.dump(result, out, indent=2)
        out.write("\n")


if __name__ == "__main__":
    main()
