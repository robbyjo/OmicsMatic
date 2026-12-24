#!/usr/bin/env python3
# SPDX-License-Identifier: GPL-3.0-or-later
"""Audit the R051 UK Biobank pruning counts against the authors' public files, offline."""

import argparse
from collections import Counter
from hashlib import sha256
import json
from pathlib import Path
import sys
from xml.etree import ElementTree as ET


ARTICLE = "R051.xml"
MARKERS = "full_chr_qc_ld_table_noMHC.txt"
GROUPS = "chr1-22_noMHC_variant_rsid_pos_info_LDgroup.txt"
COMMIT = "9d04a76cdc4f6ed10ecb72c916f2a6c4f9df0da0"
BASE = f"https://raw.githubusercontent.com/yufugen/DC_GWAS/{COMMIT}/sex_bias_analysis/data/"
SOURCES = {
    ARTICLE: ("https://pmc-oa-opendata.s3.amazonaws.com/PMC12256796.1/PMC12256796.1.xml",
              "PMC12256796.1", "5968498f6482b60002fcaa7fd65a4b2ccca894eb091afde15841ad88cd0529b0"),
    MARKERS: (BASE + MARKERS, COMMIT, "40bd99e0020b6f275578af5f9124bd08233878c7e0386b6e418c1659a7b9ff47"),
    GROUPS: (BASE + GROUPS, COMMIT, "6b3e4ad60e1542d6e671377ef4e3ccb9e467ba81b0c7281c1d6811cf744b6522"),
}


def read_source(directory, name, provenance):
    url, version, expected = SOURCES[name]
    data = (directory / name).read_bytes()
    digest = sha256(data).hexdigest()
    if digest != expected:
        raise ValueError(f"SHA-256 mismatch for {name}. Restore the original bytes from {url}")
    provenance[name] = {"url": url, "version": version, "bytes": len(data), "sha256": digest}
    return data


def paper_counts(data):
    root = ET.fromstring(data)
    identifiers = {node.get("pub-id-type"): node.text for node in root.iter("article-id")}
    if identifiers.get("doi") != "10.1016/j.ajhg.2025.04.004":
        raise ValueError("Check the DOI of the R051 article")
    paragraphs = root.findall(".//body//p")
    matches = [(i, text) for i, node in enumerate(paragraphs, 1)
               if "--indep-pairwise" in (text := " ".join("".join(node.itertext()).split()))]
    if len(matches) != 1 or matches[0][0] != 46:
        raise ValueError("Check the pruning paragraph in R051 Methods")
    index, text = matches[0]
    if not all(item in text for item in ("PLINK 1.9", "--indep-pairwise 50 5 0.1", "4,380",
                                         "152,091", "1,693", "10,158", "six variants")):
        raise ValueError("Check the R051 pruning settings, variant totals and sampling counts")
    return {
        "doi": identifiers["doi"], "pmid": identifiers.get("pmid"), "body_paragraph": index,
        "software": "PLINK 1.9", "window_variants": 50, "step_variants": 5, "r2": 0.1,
        "genotype_samples": {"autosomes": "both sexes", "PAR": "both sexes", "non_PAR_X": "female"},
        "x_variants": 4380, "autosomal_variants": 152091, "total_variants": 4380 + 152091,
        "autosomal_ld_groups": 1693, "target_per_group": 6, "sampled_autosomal_variants": 10158,
    }


def audit(directory):
    provenance = {}
    paper = paper_counts(read_source(directory, ARTICLE, provenance))
    markers = set()
    marker_rows = 0
    for row in read_source(directory, MARKERS, provenance).decode("utf-8").splitlines():
        fields = row.split()
        if len(fields) != 1:
            raise ValueError(f"Expected one marker ID per row in {MARKERS}")
        markers.add(fields[0])
        marker_rows += 1

    records = iter(read_source(directory, GROUPS, provenance).decode("utf-8").splitlines())
    if next(records, "").split() != "chr rsid posCM posBP alt ref LDgroup".split():
        raise ValueError(f"Check the UK Biobank LD mapping header in {GROUPS}")
    mapped = set()
    sizes = Counter()
    for row in records:
        fields = row.split()
        if len(fields) != 7 or not fields[0].isdigit() or not 1 <= int(fields[0]) <= 22:
            raise ValueError(f"Expected seven columns and autosomal chromosome codes in {GROUPS}")
        marker, group = fields[1], fields[6]
        if marker in mapped:
            raise ValueError(f"Duplicate marker ID in {GROUPS}. Resolve ambiguity before counting groups")
        mapped.add(marker)
        sizes[group] += 1

    target = paper["target_per_group"]
    histogram = Counter(sizes.values())
    below = sum(n for size, n in histogram.items() if size < target)
    capacity = sum(min(size, target) * n for size, n in histogram.items())
    return {
        "schema_version": 1, "paper_id": "R051", "sources": provenance,
        "scope": "UK Biobank published marker inventory and autosomal LD groups only",
        "reported": paper,
        "released": {
            "marker_rows": marker_rows, "unique_markers": len(markers),
            "duplicate_marker_rows": marker_rows - len(markers),
            "autosomal_ld_rows": sum(sizes.values()), "unique_autosomal_ld_markers": len(mapped),
            "markers_in_both": len(markers & mapped),
            "marker_list_only": len(markers - mapped), "autosomal_ld_mapping_only": len(mapped - markers),
            "autosomal_ld_groups": len(sizes),
            "group_size_to_group_count": {str(k): histogram[k] for k in sorted(histogram)},
            "groups_below_six": below, "maximum_sampling_up_to_six": capacity,
            "shortfall_from_six_per_released_group": target * len(sizes) - capacity,
        },
        "released_minus_reported": {
            "unique_markers_vs_combined_total": len(markers) - paper["total_variants"],
            "autosomal_ld_markers_vs_autosomal_total": len(mapped) - paper["autosomal_variants"],
            "autosomal_ld_groups": len(sizes) - paper["autosomal_ld_groups"],
            "sampling_capacity_vs_sampled_autosomal_variants": capacity - paper["sampled_autosomal_variants"],
        },
        "limitations": [
            "The marker list lacks chromosome labels. Its unmatched IDs cannot be assigned to X.",
            "The LD table measures a downstream mapping stage. Differences cannot identify pruning errors.",
            "Sampling capacity uses all released mapping rows before trait-specific matching and missingness checks.",
            "No individual genotypes, LD pruning, random draw or association analysis was reproduced.",
        ],
    }


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--source", required=True, type=Path, help="Directory holding the three pinned public files")
    parser.add_argument("--out", required=True, type=Path, help="New JSON file in an existing directory")
    args = parser.parse_args()
    try:
        missing = [name for name in SOURCES if not (args.source / name).is_file()]
        if missing:
            print("SKIP3. Restore the missing public inputs under --source using these filenames.", file=sys.stderr)
            for name in missing:
                print(f"{name} from {SOURCES[name][0]} (SHA-256 {SOURCES[name][2]})", file=sys.stderr)
            return 3
        result = audit(args.source)
        report = json.dumps(result, indent=2, allow_nan=False) + "\n"
        with args.out.open("x", encoding="utf-8", newline="\n") as output:
            output.write(report)
    except (OSError, ValueError, ET.ParseError) as exc:
        print(f"FAIL2. {exc}. Check the pinned input files and choose a new writable --out path.", file=sys.stderr)
        return 2
    if any(result["released_minus_reported"].values()):
        print("WARNING. Released counts differ from the article. Review released_minus_reported and limitations.",
              file=sys.stderr)
    return 0


if __name__ == "__main__":
    sys.exit(main())
