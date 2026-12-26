#!/usr/bin/env python3
# SPDX-License-Identifier: GPL-3.0-or-later
"""Independently compare eight vep-tools transcript-map runs with the human v39 GTF."""

import argparse
import csv
import gzip
import hashlib
import json
import re
from collections import Counter, defaultdict
from pathlib import Path

GTF_SHA256 = "bcb44a66c1cf567c8ebc941a12d3fe9565710d8aee10b0833a6f5b47d63c5c3a"
POLICIES = ("mane-canonical", "mane-appris-canonical", "mane-canonical-appris", "mane-consensus")
ATTRIBUTES = re.compile(r'(?:^|;\s*)(gene_id|transcript_id|gene_type|transcript_type|tag)\s+"([^"]+)"')
PRINCIPAL = tuple(f"appris_principal_{i}" for i in range(1, 6))
LABELS = {"MANE_Select": "MANE_SELECT", "Ensembl_canonical": "GENCODE_CANONICAL",
          **{tag: tag.upper() for tag in PRINCIPAL}}


def digest(path):
    h = hashlib.sha256()
    with path.open("rb") as source:
        for block in iter(lambda: source.read(1 << 20), b""):
            h.update(block)
    return h.hexdigest()


def stable(identifier):
    """Remove only the GENCODE version number, retaining a potential PAR copy suffix."""
    return re.sub(r"\.[0-9]+(?=(?:_PAR_Y)?$)", "", identifier)


def reference(path):
    if digest(path) != GTF_SHA256:
        raise ValueError("Restore the unmodified compressed human GENCODE v39 annotation GTF")
    genes = {}
    transcript_ids = set()
    coding = 0
    with gzip.open(path, "rb") as stream:
        for line in stream:
            if b"\ttranscript\t" not in line:
                continue
            fields = line.split(b"\t", 8)
            if fields[2] != b"transcript":
                continue
            attrs = defaultdict(list)
            for key, value in ATTRIBUTES.findall(fields[8].decode("utf8")):
                attrs[key].append(value)
            (gene,), (tx,), (gene_type,), (tx_type,) = (
                attrs[key] for key in ("gene_id", "transcript_id", "gene_type", "transcript_type")
            )
            if stable(tx) in transcript_ids:
                raise ValueError(f"Duplicate transcript or stable ID collision for {tx}")
            transcript_ids.add(stable(tx))
            genes.setdefault(gene, None)
            if gene_type == tx_type == "protein_coding":
                coding += 1
                if genes[gene] is None:
                    genes[gene] = defaultdict(set)
                for tag in set(attrs["tag"]) & LABELS.keys():
                    genes[gene][tag].add(tx)

    if len({stable(gene) for gene in genes}) != len(genes):
        raise ValueError("Stable gene IDs collide")
    if (len(genes), len(transcript_ids)) != (61533, 244939) or digest(path) != GTF_SHA256:
        raise ValueError("Incomplete or changed GENCODE v39 reference")
    return genes, {"genes": len(genes), "transcripts": len(transcript_ids),
                   "coding_transcripts_in_coding_genes": coding, "sha256": GTF_SHA256}


def decide(tags, policy):
    if tags is None:
        return "NO_CODING_TRANSCRIPT", "", ""
    if "MANE_Select" in tags:
        choice = "MANE_Select"
    else:
        canonical = "Ensembl_canonical" if "Ensembl_canonical" in tags else None
        principal = next((tag for tag in PRINCIPAL if tag in tags), None)
        if policy == "mane-canonical":
            choice = canonical
        elif policy == "mane-canonical-appris":
            choice = canonical or principal
        else:
            if policy == "mane-consensus" and canonical and principal:
                if len(tags[canonical]) != 1 or len(tags[principal]) != 1:
                    return "AMBIGUOUS", "", ""
                if tags[canonical] != tags[principal]:
                    return "DISAGREEMENT", "", ""
            choice = principal or canonical
    if choice is None:
        return "NO_TARGET", "", ""
    if len(tags[choice]) != 1:
        return "AMBIGUOUS", "", ""
    return "SELECTED", next(iter(tags[choice])), LABELS[choice]


def compare(path, expected, columns, extra=False):
    checksum = digest(path)
    remaining = set(expected)
    with path.open(encoding="utf8", newline="") as source:
        rows = csv.reader(source, delimiter="\t", strict=True)
        header = next(rows, [])
        if (header[:len(columns)] != columns or len(set(header)) != len(header)
                or (not extra and len(header) != len(columns))):
            raise ValueError(f"Unexpected {path.name} header")
        for row in rows:
            if len(row) != len(header):
                raise ValueError(f"Wrong column count in {path.name} at row {rows.line_num}")
            gene = row[0]
            if gene not in remaining:
                raise ValueError(f"Unexpected or repeated gene {gene} in {path.name}")
            remaining.remove(gene)
            actual = tuple(row[1:len(columns)])
            if actual != expected[gene]:
                raise ValueError(f"{path.name} {gene} has {actual}, expected {expected[gene]}")
    if remaining:
        raise ValueError(f"{len(remaining)} genes missing from {path.name}, including {min(remaining)}")
    if digest(path) != checksum:
        raise ValueError(f"{path.name} changed while being checked")
    return checksum


def check(folder, assignments, mode):
    if mode == "stable":
        assignments = {stable(g): (s, stable(t), p) for g, (s, t, p) in assignments.items()}
    selected = {g: (t, p) for g, (s, t, p) in assignments.items() if s == "SELECTED"}
    audit = compare(folder / "genes.tsv", assignments, ["gene", "status", "transcript", "priority"], True)
    targets = compare(folder / "targets.tsv", selected, ["gene", "transcript", "priority"])
    return {"genes": len(assignments), "targets": len(selected),
            "status_counts": Counter(s for s, _, _ in assignments.values()),
            "priority_counts": Counter(p for _, p in selected.values()),
            "sha256": {"genes.tsv": audit, "targets.tsv": targets}}


def sensitivity(baseline, alternate):
    changes = Counter()
    for gene, (status, tx, priority) in baseline.items():
        other_status, other_tx, other_priority = alternate[gene]
        if status == other_status == "SELECTED":
            if tx != other_tx:
                changes["different_transcript"] += 1
            elif priority != other_priority:
                changes["same_transcript_different_priority"] += 1
        elif status != other_status:
            changes["lost_selection" if status == "SELECTED" else
                    "gained_selection" if other_status == "SELECTED" else "changed_hold_reason"] += 1
    return dict(changes)


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--gtf", type=Path, required=True, help="gencode.v39.annotation.gtf.gz")
    parser.add_argument("--results", type=Path, required=True, help="Parent of all POLICY-IDMODE folders")
    args = parser.parse_args()
    genes, reference_counts = reference(args.gtf)
    baseline = {g: decide(tags, "mane-canonical") for g, tags in genes.items()}
    policies, differences = {}, {}
    for policy in POLICIES:
        calls = baseline if policy == "mane-canonical" else {g: decide(tags, policy) for g, tags in genes.items()}
        if policy != "mane-canonical":
            differences[policy] = sensitivity(baseline, calls)
        for mode in ("exact", "stable"):
            case = f"{policy}-{mode}"
            policies[case] = check(args.results / case, calls, mode)
    print(json.dumps({"reference": reference_counts, "policies": policies,
                      "changes_vs_mane_canonical": differences}, sort_keys=True, separators=(",", ":")))


if __name__ == "__main__":
    main()
