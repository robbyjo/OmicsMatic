#!/usr/bin/env python3
# SPDX-License-Identifier: GPL-3.0-or-later
"""Verify P234 public summaries and Figure S3 counts separately, without downloading data."""
import argparse
import csv
import hashlib
import io
import json
from pathlib import Path
import shutil
import subprocess
import tarfile


def check(ok, reason):
    if not ok:
        raise ValueError(reason)


def read_archive(path, name, archive_hash, table_hash):
    raw = path.read_bytes()
    check(hashlib.sha256(raw).hexdigest() == archive_hash, "Check the Zenodo release and archive")
    with tarfile.open(fileobj=io.BytesIO(raw), mode="r:gz") as archive:
        target = name + "/Cells_Cultured_fibroblasts." + name + ".txt"
        data = archive.extractfile(target).read()
        check(hashlib.sha256(data).hexdigest() == table_hash, "Public table hash mismatch")
        return list(csv.DictReader(io.StringIO(data.decode("utf8")), delimiter="\t"))


def rows(path):
    with path.open(encoding="utf8") as stream:
        return list(csv.DictReader(stream, delimiter="\t"))


def run(args):
    root = args.work.resolve()
    java = shutil.which(str(args.java))
    check(java and args.jar.is_file(), "Provide Java and a packaged OmicsMatic jar")
    root.mkdir(exist_ok=False)
    core = [java, "-jar", str(args.jar.resolve()), "susie-tools", "calibrate", "--no-config", "--no-log"]
    clusters = read_archive(args.clusters, "clusters",
        "6b15d1ff7a766fa2300abc7322b1aa56dc529bbb144f771fd7a424c5e3d9a5f7",
        "f0ec1e8ffbcac776040e3f6461c176a82f7b5a197c19c925e059086dddea45a9")
    records = read_archive(args.susie, "susie",
        "e23ae0d00d52a046680d4285034d63b092ea3b42d48512dd1b8270c57613e8a1",
        "4af4e8146328089708ab0e6b8b4efb225b8c9600c69bc5ba9cfc5d11d10b18e3")
    check(len(clusters) == 861 and len(records) == 62593, "Wrong release")
    roster = []
    for c in clusters:
        key = c["cluster_id"]
        genes = key.split("_")
        check(len(genes) == int(c["num_genes"]), "Inconsistent gene count")
        for i, gene in enumerate(genes, 1):
            roster.extend([("eqtl", key+"_e_"+gene), ("pcqtl", key+"_pc"+str(i))])
    check(len(roster) == len(set(roster)) == 3744, "Unexpected phenotype list")
    with (root/"phenotypes.tsv").open("w", encoding="utf8", newline="") as stream:
        writer = csv.writer(stream, delimiter="\t", lineterminator="\n")
        writer.writerow(["type", "phenotype_id"])
        writer.writerows(roster)
    with (root/"sets.tsv").open("w", encoding="utf8", newline="") as stream:
        writer = csv.writer(stream, delimiter="\t", lineterminator="\n")
        writer.writerow(["arm", "type", "phenotype_id", "cs_id", "variant_id"])
        for r in records:
            writer.writerow(["original", r["qtl_type"], r["phenotype_id"], r["cs_id"], r["variant_id"]])
    subprocess.run([*core, "--phenotypes", "phenotypes.tsv", "--sets", "sets.tsv", "--null-method",
                    "original-only", "--out", "archive"], cwd=root, check=True)
    summary = rows(root/"archive/summary.tsv")
    check(len(summary) == 2 and not (root/"archive/fisher.tsv").exists(), "Archive contains no shuffled arm")
    types = ["eqtl", "pcqtl"]
    counts = []
    for item, kind in zip(summary, types):
        recs = [r for r in records if r["qtl_type"] == kind]
        ids = {r["phenotype_id"] for r in recs}
        cs = {(r["phenotype_id"], r["cs_id"]) for r in recs}
        check(item["arm"] == "original" and item["type"] == kind and int(item["phenotypes"]) == 1872
              and int(item["num_cs"]) == len(cs) and int(item["with_signal"]) == len(ids)
              and abs(float(item["frac_signal"])-len(ids)/1872) < 1e-15, "Discrepant public summary")
        counts.append(dict(type=kind, members=len(recs), with_signal=len(ids), sets=len(cs)))
    # Manually transcribed from the published figure, not inferred from the release.
    table = [[1809, 1673], [20, 18]]
    (root/"counts.tsv").write_bytes(b"original_eqtl\toriginal_pcqtl\tshuffled_eqtl\tshuffled_pcqtl\n"
                                    b"1809\t1673\t20\t18\n")
    subprocess.run([*core, "--counts", "counts.tsv", "--out", "figure"], cwd=root, check=True)
    row, = rows(root/"figure/fisher.tsv")
    check(float(row["p_two_sided"]) == 1. and float(row["odds_ratio"]) == (1809*18)/(20*1673),
          "Fisher test differs from Figure S3")
    check(not (root/"figure/summary.tsv").exists(), "Set counts alone do not give phenotype counts")
    return dict(status="PASS", archive=counts, cluster_count=len(clusters), phenotypes_per_type=1872,
                figure=table, fisher=row, difference=sum(table[0])-sum(x["sets"] for x in counts),
                historical_shuffles_replayed=False, discrepancy_explained=False)


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    for name in ("java", "jar", "susie", "clusters", "work", "out"):
        parser.add_argument("--"+name, type=Path, required=True)
    arguments = parser.parse_args()
    check(not arguments.out.exists(), "Provide a new output path")
    result = run(arguments)
    with arguments.out.open("x", encoding="utf8", newline="\n") as handle:
        json.dump(result, handle, indent=2, sort_keys=True)
        handle.write("\n")
