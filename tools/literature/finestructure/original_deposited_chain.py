"""Compare the deposited seed-1 partitions to a fresh unmodified historical MCMC."""

import argparse
from collections import Counter
import json
import math
from pathlib import Path
import subprocess
import time
import xml.etree.ElementTree as ET

from original_data_compare import PREFIX, SOURCE, digest, partition, table


def chain(path, indices):
    root = ET.parse(path).getroot()
    it = root.findall("Iteration")
    groups = [partition(x, indices) for x in it]
    copies = [[0] * len(indices) for _ in indices]
    for obs in groups:
        for g in obs:
            for a in g:
                for b in g:
                    copies[a][b] += 1
    return it, groups, copies


def overlaps(counts, draws, archive):
    err = [abs(count / draws - obs) for row, given in zip(counts, archive)
           for count, obs in zip(row, given)]
    return {"cells": len(err), "identical": err.count(0),
            "max_absolute_error": max(err), "mean_absolute_error": math.fsum(err) / len(err)}


def summary(inputs, xml, elapsed=None):
    count_path = inputs / (PREFIX + "chunkcounts.out")
    historic = inputs / (PREFIX + "mcmc.xml")
    pubmatrix = inputs / (PREFIX + "meancoincidence.csv")
    assert all(digest(p) == SOURCE[k] for p, k in [(count_path, "chunkcounts.out"),
               (historic, "mcmc.xml"), (pubmatrix, "meancoincidence.csv")])
    _, ids, pubmat = table(pubmatrix, ",")
    indices = {key: k for k, key in enumerate(ids)}
    old, ogroups, oldpairs = chain(historic, indices)
    new, ngroups, newpairs = chain(xml, indices)
    historical_samples = [int(it.findtext("Number")) for it in old]
    fresh_samples = [int(it.findtext("Number")) for it in new]
    assert historical_samples == list(range(0, 100000, 100))
    assert fresh_samples == list(range(0, 100001, 100))
    header = ET.parse(xml).getroot().find("header")
    assert [int(header.findtext(k)) for k in ("burnin", "mcmclength", "skip")] == [100000, 100000, 100]
    assert overlaps(oldpairs, len(old), pubmat)["identical"] == len(ids)**2
    def canonical(groups):
        return {frozenset(g) for g in groups}
    aligned_pairs = [row.copy() for row in newpairs]
    for group in ngroups[-1]:
        for a in group:
            for b in group:
                aligned_pairs[a][b] -= 1
    textual_partition_matches = sum(x.findtext("Pop") == y.findtext("Pop") for x, y in zip(old, new))
    canonical_matches = sum(canonical(x) == canonical(y) for x, y in zip(ogroups, ngroups))
    return {"source_archive_draws": len(old), "fresh_draws": len(new), "matched_draw_numbers": len(old),
            "fresh_extra_last_draw": fresh_samples[-1], "source_draw_number_last": historical_samples[-1],
            "saved_partition_strings_identical": textual_partition_matches,
            "partitions_identical_as_unordered_groups_at_matching_draw": canonical_matches,
            "cluster_count_identical_at_matching_draw": sum(len(x) == len(y) for x, y in zip(ogroups, ngroups)),
            "original_cluster_count_distribution": dict(sorted(Counter(map(len, ogroups)).items())),
            "fresh_cluster_count_distribution": dict(sorted(Counter(map(len, ngroups)).items())),
            "all_fresh_draws_vs_published_coincidence": overlaps(newpairs, len(new), pubmat),
            "matching_draw_numbers_vs_published_coincidence": overlaps(aligned_pairs, len(old), pubmat),
            "fresh_xml_sha256": digest(xml), "elapsed_seconds": elapsed}


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("inputs", type=Path)
    parser.add_argument("--legacy-bin", type=Path)
    parser.add_argument("--existing-xml", type=Path, help="Reuse a completed direct study run")
    parser.add_argument("--work", type=Path, required=True, help="New directory")
    args = parser.parse_args()
    if bool(args.existing_xml) == bool(args.legacy_bin):
        parser.error("Supply one of --legacy-bin and --existing-xml")
    args.work.mkdir(mode=0o700)
    elapsed = None
    xml = args.existing_xml
    if xml is None:
        exe = args.legacy_bin.resolve()
        assert subprocess.check_output([str(exe), "-V"], text=True).startswith("finestructure 0.0.2 ")
        counts = (args.inputs / (PREFIX + "chunkcounts.out")).resolve()
        assert digest(counts) == SOURCE["chunkcounts.out"]
        (args.work / counts.name).symlink_to(counts)
        xml = args.work / (PREFIX + "xml")
        start = time.monotonic()
        with (args.work / "execution.log").open("w") as f:
            subprocess.run([str(exe), "-s", "1", "-x", "100000", "-y", "100000", "-z", "100",
                            counts.name, xml.name], cwd=args.work, stdout=f, stderr=subprocess.STDOUT, check=True)
        elapsed = time.monotonic() - start
    result = summary(args.inputs, xml, elapsed)
    (args.work / "historical.json").write_text(json.dumps(result, indent=2) + "\n", encoding="utf-8")


if __name__ == "__main__":
    main()
