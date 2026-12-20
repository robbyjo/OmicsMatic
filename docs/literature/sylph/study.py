#!/usr/bin/env python3
"""Check every nonzero P054 cluster/sample percentage against the published archive."""
import argparse
import csv
import hashlib
import json
from pathlib import Path
import re
import shutil
import subprocess
import tarfile
import tempfile

import numpy as np


def sha(path):
    with path.open("rb") as f:
        return hashlib.file_digest(f, "sha256").hexdigest()


def verify(matrix, groups, output):
    # Independent transcription of 03_genome_quantification.R through s2.
    # The R substitutions use regular expressions. Confirm that they agree with
    # the literal prefix/suffix rules for every observed identifier.
    with groups.open(encoding="utf8") as src:
        rows = list(csv.DictReader(src, delimiter="\t", quoting=csv.QUOTE_NONE))
    mapping = {r["bin"]: r["secondary_cluster"] for r in rows}
    assert len(rows) == len(mapping) == 19253
    clusters = sorted(set(mapping.values()))
    assert len(clusters) == 5518
    index = {name: i for i, name in enumerate(clusters)}
    genomes = set()
    parents = count = 0
    with matrix.open("rb") as src:
        header = src.readline().decode().rstrip("\r\n").split("\t")
        assert header[0] == "clade_name"
        prefix = "/projects/microflora_danica/data/sequencing/data_flat/trimmed/"
        names = [re.sub("_R1.fastq.gz", "", re.sub("^" + prefix, "", s)) for s in header[1:]]
        assert len(names) == len(set(names)) == 10507
        assert names == [s.removeprefix(prefix).removesuffix("_R1.fastq.gz") for s in header[1:]]
        totals = np.zeros((len(clusters), len(names)), dtype=np.float64)
        samples = np.zeros(len(names))
        for row in src:
            taxon, values = row.split(b"\t", 1)
            if b"t__" not in taxon:
                parents += 1
                continue
            ranks = taxon.decode().split("|")
            assert len(ranks) == 8
            genome = re.sub("t__", "", re.sub(".fa", "", ranks[7]))
            assert genome == ranks[7].removeprefix("t__").removesuffix(".fa")
            assert genome not in genomes
            genomes.add(genome)
            x = np.fromstring(values, dtype=np.float64, sep="\t")
            assert len(x) == len(names) and np.isfinite(x).all() and x.min() >= 0
            count += int((x > 0).sum())
            totals[index[mapping[genome]]] += x
            samples += x
    assert len(genomes) == 19246
    assert np.allclose(samples, totals.sum(axis=0), atol=1e-9, rtol=0)
    order = np.argsort(names)
    error = 0.
    cells = 0
    with (output / "clusters.tsv").open(encoding="utf8") as src:
        assert src.readline().strip() == "secondary_cluster\tSeqId\tdrep_abundance"
        for cluster, row in zip(clusters, totals):
            for j in order[row[order] > 0]:
                c, s, a = src.readline().split("\t")
                assert (c, s) == (cluster, names[j])
                value = float(a)
                assert np.isfinite(value) and value > 0
                error = max(error, abs(value - row[j]))
                cells += 1
        assert not src.readline() and error <= 1e-9
    with (output / "summary.tsv").open(encoding="utf8") as src:
        summary = {r["metric"]: int(r["value"]) for r in csv.DictReader(src, delimiter="\t")}
    expected = dict(samples=len(names), mapping_genomes=len(mapping), mapping_clusters=len(clusters),
                    clades=parents + len(genomes), parent_clades=parents, leaf_genomes=len(genomes),
                    unused_genomes=len(mapping) - len(genomes), positive_leaf_cells=count,
                    positive_clusters=int(np.any(totals > 0, axis=1).sum()),
                    positive_cluster_cells=cells, empty_samples=int((samples == 0).sum()))
    assert summary == expected, (summary, expected)
    return dict(counts=summary, max_absolute_error=error, percentages=[float(samples.min()), float(samples.max())],
                clusters_sha256=sha(output / "clusters.tsv"), summary_sha256=sha(output / "summary.tsv"))


def main():
    if not __debug__:
        raise RuntimeError("Run without -O for checked results")
    parser = argparse.ArgumentParser(description=__doc__)
    for arg in ("java", "jar", "archive", "out"):
        parser.add_argument("--" + arg, required=True, type=lambda s: Path(s).resolve())
    args = parser.parse_args()
    if args.out.exists():
        parser.error("Choose a new receipt file")
    pins = json.loads(Path(__file__).with_name("sources.json").read_bytes())["study"]
    assert sha(args.archive) == pins["sha256"]
    with tempfile.TemporaryDirectory() as folder:
        base = Path(folder)
        with tarfile.open(args.archive, "r|gz") as archive:
            wanted = {v["path"]: k for k, v in pins["members"].items()}
            for member in archive:
                if member.name in wanted:
                    name = wanted[member.name]
                    pin = pins["members"][name]
                    assert member.isfile() and member.size == pin["bytes"]
                    with archive.extractfile(member) as data, (base / name).open("xb") as dest:
                        shutil.copyfileobj(data, dest, length=1024 * 1024)
                    assert sha(base / name) == pin["sha256"]
        matrix = base / "MFD_SRnodrep_tax_relative_abundance.tsv"
        groups = base / "mags_shallow_all.tsv"
        out = base / "results"
        subprocess.run([args.java, "-XX:ActiveProcessorCount=2", "-Xmx1500m", "-jar", args.jar,
                        "sylph", "clusters", "--matrix", matrix, "--groups", groups, "--out", out],
                       cwd=base, check=True, timeout=1200)
        assert json.loads((out / "analysis-status.json").read_bytes())["status"] == "completed"
        result = verify(matrix, groups, out)
    result.update(status="verified", numpy=np.__version__, jar_sha256=sha(args.jar),
                  archive_sha256=pins["sha256"], verifier_sha256=sha(Path(__file__)))
    with args.out.open("x", encoding="utf8") as f:
        json.dump(result, f, indent=2, allow_nan=False)
        f.write("\n")


if __name__ == "__main__":
    main()
