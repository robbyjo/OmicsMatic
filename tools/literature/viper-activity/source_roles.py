"""Review the four P134 software labels in the fixed corpus."""
import argparse
import gzip
import hashlib
import json
from pathlib import Path
import re
import sys
from xml.etree import ElementTree

ROOT = Path(__file__).resolve().parents[3]
sys.path.insert(0, str(ROOT / "tools/literature"))
from collect_omics_review import paragraphs, words

PATTERNS = {
    "area": r"\baREA\b|(?i:analyt(?:ic|ical) rank[- ]based enrichment)",
    "viper": r"(?i:(?<![a-z])viper\b|virtual inference of protein)",
    "metaviper": r"(?i:meta[- ]?viper\b)",
    "aracne": r"(?i:\bARACNe(?:-AP)?\b|algorithm for (?:the )?reconstruction of accurate)",
}
ROLES = {
    "area": "Two-sided rank enrichment of directionally active or inactive proteins in independent human pancreatic cancer profiles.",
    "viper": "The R package supplied the Student t statistic used for baseline GLS and MOS expression contrasts; its protein-activity analyses are recorded separately.",
    "metaviper": "Inference of protein activity across pancreatic cancer profiles using cohort-specific regulatory networks.",
    "aracne": "ARACNe-AP inferred regulatory networks from human pancreatic cancer cohorts and single-cell profiles. The published TCGA network came from aracne.networks.",
}
VERSION = {"area": None, "viper": None, "metaviper": None, "aracne": None}


def sha(data):
    return hashlib.sha256(data).hexdigest()


def audit(cache):
    cohort = json.loads((ROOT / "docs/literature/omics-2023-2026/papers.json").read_bytes())
    identities, roles = [], {}
    full = {key: [] for key in PATTERNS}
    indexed = {key: {} for key in PATTERNS}
    for row in cohort:
        pid = row["paper_id"]
        xml = gzip.decompress((cache / (row["pmcid"] + ".xml.gz")).read_bytes())
        if sha(xml) != row["xml_sha256"]:
            raise ValueError("Fixed XML changed: " + pid)
        identities.append((pid, sha(xml)))
        article = ElementTree.fromstring(xml)
        text = words(article)
        paras = paragraphs(article)
        for label, pattern in PATTERNS.items():
            if re.search(pattern, text):
                full[label].append(pid)
                items = [p for p in paras if re.search(pattern, p["match_text"])]
                if items:
                    indexed[label][pid] = [p["paragraph_index"] for p in items]
            records = [entry for entry in row["tools"] if entry["tool_id"] == label]
            if records:
                if pid != "P134" or len(records) != 1:
                    raise ValueError("Review changed software attribution: " + pid)
                digest = records[0]["evidence_paragraph_sha256"]
                primary, = [p for p in paras if sha(p["text"].encode()) == digest]
                roles[label] = {"primary": {"index": primary["paragraph_index"], "section": primary["section"],
                                            "sha256": digest}, "role": ROLES[label], "reported_version": VERSION[label]}
    if len(cohort) != 250 or any(ids != ["P134"] for ids in full.values()) or set(roles) != set(PATTERNS):
        raise ValueError("An additional source candidate requires review")
    return {"status": "PASS", "screened": len(cohort), "direct": ["P134"], "papers": {"P134": {
        "pmcid": "PMC13553295", "doi": "10.1038/s41588-026-02714-8",
        "xml_sha256": dict(identities)["P134"], "roles": roles,
        "network_data_release_cited": "aracne.networks 1.14.0",
        "network_roles": {"bulk_inferred": ["CUMC", "ICGC", "UNC"], "bulk_reused": ["TCGA"],
                          "additional_single_cell_network": True, "targets_per_regulon_after_pruning": 50,
                          "single_cell_network_regulators_above_threshold": 506, "remaining_regulators": 1329},
        "figure_2g": {"results_method": "two-sided aREA", "caption_method": "two-sided GSEA, 1,000 permutations",
                      "source_page_figure": 5},
        "supplement_sha256": "8073d2bc0d0d240bc47366df4926b678323b5a4c5070a814b5cea38a2b21d266",
        "supplementary_tables_sha256": "ec05e24e2b5f9c384cb7b806f78607bd662bd93940d98b10fb8c1aef0a95d4ec"
    }}, "fulltext_candidates": full, "indexed_mentions": indexed,
        "xml_corpus_sha256": sha(json.dumps(identities, separators=(",", ":")).encode()),
        "screening": "Canonical aREA capitalization or expanded analytical rank enrichment name; case-insensitive ARACNe, metaVIPER and standalone VIPER or expanded names. Reviewed indexed narrative paragraphs and screened the complete XML text, including references."}


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--xml-cache", type=Path, required=True)
    parser.add_argument("--out", type=Path, required=True)
    args = parser.parse_args()
    value = json.dumps(audit(args.xml_cache), indent=2) + "\n"
    if args.out.exists() and args.out.read_bytes() != value.encode():
        raise ValueError("A differing prior audit exists")
    args.out.parent.mkdir(parents=True, exist_ok=True)
    args.out.write_bytes(value.encode())
