"""Inventory the fixed-corpus ggplot2 evidence and record the level of plotting detail."""
import argparse
import collections
import hashlib
import json
from pathlib import Path

# Explicit geometric evidence, multiple per paper when applicable. A figure topic
# alone does not establish which ggplot2 geometry produced its marks.
GEOMETRIES = {
    "P002": ["heatmap"], "P010": ["density contour"], "P013": ["heatmap", "violin", "box"],
    "P032": ["smoothed curve"], "P033": ["sequence tile bar"],
    "P041": ["map"], "P054": ["map"], "P058": ["scatter"], "P064": ["heatmap"],
    "P073": ["box"], "P096": ["smoothed curve"], "P102": ["map"], "P114": ["box"],
    "P129": ["scatter", "interval", "line", "smoothed curve"],
    "P133": ["volcano"], "P156": ["volcano"], "P171": ["line"],
    "P189": ["enrichment dot plot"], "P248": ["map"],
}


def main():
    ap = argparse.ArgumentParser(description=__doc__)
    ap.add_argument("repo", type=Path)
    ap.add_argument("output", type=Path)
    args = ap.parse_args()
    base = args.repo / "docs/literature"
    record = base / "temr/COMPANION-TOOLS.json"
    source = json.loads(record.read_bytes())
    ledger = json.loads((base / "omics-2023-2026/papers.json").read_bytes())
    rows = []
    for paper in ledger:
        key = paper["paper_id"]
        if key not in source["tools"]["ggplot2"]:
            continue
        evidence = source["tools"]["ggplot2"][key]
        matches = [x for x in paper["tools"] if x["tool_id"] == "ggplot2"]
        credited = evidence["disposition"] != "another_package_citation_only"
        if len(matches) != int(credited):
            raise ValueError(f"Catalog/source attribution mismatch for {key}")
        row = dict(paper=key, doi=paper["doi"], source_disposition=evidence["disposition"],
                   reported_version=evidence["reported_version"], plotting_task=evidence["role"],
                   geometry=GEOMETRIES.get(key, []), anchors=evidence["source_anchors"],
                   study_source=paper["fulltext_url"])
        if matches:
            row["catalog_locator"] = matches[0]["evidence_locator"]
            row["catalog_evidence_sha256"] = matches[0]["evidence_paragraph_sha256"]
        rows.append(row)
    counts = collections.Counter(r["source_disposition"] for r in rows)
    detailed = sum(bool(r["geometry"]) for r in rows)
    output = {"scope":"Fixed 250-paper JATS and targeted author-script census. Geometry tags are conservative and can overlap.",
              "baseline": {"file":"docs/literature/temr/COMPANION-TOOLS.json","sha256":hashlib.sha256(record.read_bytes()).hexdigest()},
              "direct_visualization":counts["named_operation"]+counts["named_operation_code_only"],
              "named_without_plot":counts["package_list_only"],"citation_only_uncredited":counts["another_package_citation_only"],
              "papers_with_explicit_geometry_in_this_review":detailed,
              "direct_visualization_without_specific_geometry":counts["named_operation"]+counts["named_operation_code_only"]-detailed,
              "papers_per_geometry":dict(sorted(collections.Counter(x for r in rows for x in r["geometry"]).items())),
              "rows":rows}
    assert len(ledger)==250 and (output["direct_visualization"],output["named_without_plot"],output["citation_only_uncredited"])==(37,4,1)
    args.output.write_text(json.dumps(output,indent=2,ensure_ascii=False)+"\n",encoding="utf-8",newline="\n")

if __name__ == "__main__":
    main()
