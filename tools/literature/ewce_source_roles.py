"""Verify direct EWCE usage across the fixed collection of 250 full texts."""
import argparse
import gzip
import hashlib
import json
from pathlib import Path
import re
import xml.etree.ElementTree as ET

from collect_omics_review import paragraphs

ROOT = Path(__file__).resolve().parents[2]
NAME = re.compile(r"\bEWCE\b|expression[- ]weighted cell[- ](?:type|class) enrichment", re.I)
CITATION = re.compile(r"10\.3389/fnins\.2016\.00016|identification of vulnerable cell types in major brain disorders", re.I)


def sha(data):
    return hashlib.sha256(data).hexdigest()


def audit(cache):
    papers = json.loads((ROOT / "docs/literature/omics-2023-2026/papers.json").read_bytes())
    corpus, uses = {}, {}
    for paper in papers:
        pid = paper["paper_id"]
        xml = gzip.decompress((cache / (paper["pmcid"] + ".xml.gz")).read_bytes())
        corpus[pid] = sha(xml)
        if corpus[pid] != paper["xml_sha256"]:
            raise ValueError("Full text changed for " + pid)
        root = ET.fromstring(xml)
        matches = [p for p in paragraphs(root) if NAME.search(p["text"])]
        refs = [r.get("id") for r in root.findall(".//ref-list/ref") if CITATION.search(" ".join(r.itertext()))]
        if not matches and not refs:
            continue
        if pid != "P035" or refs != ["CR52"] or [p["paragraph_index"] for p in matches] != [23, 46, 47, 54, 83]:
            raise ValueError("Review changed article evidence for " + pid)
        methods = matches[1]["text"]
        if not all(x in methods for x in ("100,000", "cell types", "brain region")) or "1.16.0" not in matches[3]["text"]:
            raise ValueError("Study settings or version changed")
        uses[pid] = dict(doi=paper["doi"], pmcid=paper["pmcid"], references=refs, reported_version="1.16.0",
                         role="Tested enrichment of psychiatric factor target genes in adult and fetal brain cell types with 100,000 size-matched gene sets; the authors adjusted across cell types and target lists within region and dataset.",
                         evidence=[dict(paragraph_index=p["paragraph_index"], section=p["section"],
                                        paragraph_sha256=sha(p["text"].encode())) for p in matches])
    if len(corpus) != 250 or set(uses) != {"P035"}:
        raise ValueError("Reviewed corpus or direct uses changed")
    return dict(status="PASS", articles_checked=len(corpus), xml_corpus_sha256=sha(json.dumps(corpus, sort_keys=True).encode()),
                applied=uses, new_tool_observations=0)


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--xml-cache", type=Path, required=True)
    parser.add_argument("--write", action="store_true")
    args = parser.parse_args()
    destination = ROOT / "docs/literature/ewce/SOURCE-ROLES.json"
    output = (json.dumps(audit(args.xml_cache), indent=2) + "\n").encode()
    if args.write:
        destination.parent.mkdir(exist_ok=True, parents=True)
        destination.write_bytes(output)
    if destination.read_bytes() != output:
        raise SystemExit("Published source-role evidence differs")
