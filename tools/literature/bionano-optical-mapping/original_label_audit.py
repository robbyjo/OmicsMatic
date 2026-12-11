"""Audit all site identities in public Bionano molecule-depth maps across human assembly versions."""

import argparse
import hashlib
import json
from collections import Counter
from pathlib import Path


def audit_map(path):
    keys, depths = hashlib.sha256(), hashlib.sha256()
    counts, lengths, zero_coverage = Counter(), {}, 0
    columns = None
    with path.open(encoding="utf-8") as stream:
        for line in stream:
            if line.startswith("#CMapId\t"):
                columns = {name: i for i, name in enumerate(line[1:].strip().split("\t"))}
            elif line.startswith("#"):
                continue
            else:
                if columns is None:
                    raise ValueError(f"Missing Bionano label header in {path}")
                fields = line.rstrip("\r\n").split("\t")
                mid, length, site, channel, position, coverage = (
                    fields[columns[name]] for name in
                    ["CMapId", "ContigLength", "SiteID", "LabelChannel", "Position", "Coverage"]
                )
                if mid in lengths and lengths[mid] != int(length):
                    raise ValueError(f"Multiple lengths for chromosome {mid}")
                lengths[mid] = int(length)
                counts[mid] += 1
                zero_coverage += float(coverage) == 0.0
                keys.update(("\t".join((mid, length, site, channel, position)) + "\n").encode("ascii"))
                depths.update((coverage + "\n").encode("ascii"))
    return {
        "per_site_key_columns": ["CMapId", "ContigLength", "SiteID", "LabelChannel", "Position"],
        "ordered_site_identity_sha256": keys.hexdigest(), "ordered_coverage_sha256": depths.hexdigest(),
        "per_site_rows": sum(counts.values()), "raw_zero_coverage_rows": zero_coverage,
        "chromosome_rows": counts, "chromosome_lengths": lengths,
    }


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("references", type=Path)
    parser.add_argument("output", type=Path)
    args = parser.parse_args()
    cohorts = {
        group.name: audit_map(group / "cnv_rcmap_exp.txt")
        for group in sorted(args.references.iterdir()) if (group / "cnv_rcmap_exp.txt").is_file()
    }
    result = {
        "groups": cohorts,
        "source_sample_names": {"hiPSC-S21-7D": "10-C", "hiPSC-S21-6D": "WT LMNB1_RFP", "hiPSC-S21-11D": "PSEN1 +/+"},
        "technical_comparison": "All three hiPSC profiles share GRCh37-DLE coordinates. OMKar uses GRCh38-DLE. These cell lines are a technical comparison panel. The original Solve normative database and any clinical interpretation were outside this comparison.",
    }
    args.output.write_text(json.dumps(result, indent=2) + "\n", encoding="utf-8")
