"""Run the two P235 Hifiasm source tags with original and native parental YAK2 inputs."""
import argparse
from collections import Counter
from concurrent.futures import ThreadPoolExecutor
import json
from pathlib import Path
import subprocess

from original_compare import command, sha

COMMITS = {"0.15.1": "80877b9d0d38bde563e10a5042b6a168786dfc5c",
           "0.15.2": "24e5453781db3682cbee9dbaff92090ba71b7c7d"}


def run(case, source, study, out):
    tag, kind = case
    binary = source / ("hifiasm-" + COMMITS[tag]) / "hifiasm"
    version = subprocess.run([str(binary), "--version"], stdout=subprocess.PIPE, stderr=subprocess.STDOUT)
    folder = out / (tag + "-" + kind)
    folder.mkdir()
    filename = "original.yak" if kind == "original" else "count/counts.yak"
    db = study / "P235-counts"
    command([binary, "-t4", "-o", folder / "asm", "-1", db / "HG00512" / filename,
             "-2", db / "HG00513" / filename, study / "P235-input/HG00514-HiFi.fq.gz"],
            folder / "hifiasm.log")
    products = {}
    for gfa in sorted(folder.glob("*.gfa")):
        if "noseq" in gfa.name:
            continue
        records = Counter()
        bases = 0
        for line in gfa.read_text().splitlines():
            fields = line.split("\t")
            records[fields[0]] += 1
            if fields[0] == "S" and fields[2] != "*":
                bases += len(fields[2])
        products[gfa.name] = dict(sha256=sha(gfa), rows=dict(records), segment_bases=bases)
    if not any("hap1" in name and p["segment_bases"] for name, p in products.items()) or not any(
            "hap2" in name and p["segment_bases"] for name, p in products.items()):
        raise ValueError("Both haplotype sequence GFA files must be nonempty")
    return dict(tag=tag, source_commit=COMMITS[tag], database=kind, reported_version=version.stdout.decode().strip(),
                version_probe_exit=version.returncode, products=products)


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    for key in ("source", "study", "out"):
        parser.add_argument("--" + key, type=Path, required=True)
    a = parser.parse_args()
    a.out.mkdir(exist_ok=False, parents=True)
    with ThreadPoolExecutor(max_workers=2) as executor:
        rows = list(executor.map(lambda c: run(c, a.source, a.study, a.out),
                                 [(v, k) for v in COMMITS for k in ("original", "native")]))
    for version in COMMITS:
        one, two = [r for r in rows if r["tag"] == version]
        if one["products"] != two["products"]:
            raise ValueError("Hifiasm GFA output differs between database producers")
    (a.out / "comparison.json").write_text(json.dumps(rows, indent=2) + "\n")
