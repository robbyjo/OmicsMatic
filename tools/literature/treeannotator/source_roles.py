"""Verify TreeAnnotator evidence against the immutable full texts for the fixed 250-paper cohort."""
import argparse
import gzip
import hashlib
import json
from pathlib import Path
import re
import sys
import xml.etree.ElementTree as ET

ROOT = Path(__file__).resolve().parents[3]
sys.path.insert(0, str(ROOT / "tools/literature"))
from collect_omics_review import paragraphs

NAME = re.compile(r"\btree[\s-]*annotator(?![A-Za-z])", re.I)
ANCHORS = {"P002": 39, "P041": 87}
VERSIONS = {"P002": "2.6.7", "P041": "2.6.0"}
DEST = ROOT / "docs/literature/treeannotator/PAPERS-SOURCE-ROLES.json"


def audit(cache):
    papers = json.loads((ROOT / "docs/literature/omics-2023-2026/papers.json").read_bytes())
    matches = {}
    for paper in papers:
        raw = gzip.decompress((cache / (paper["pmcid"] + ".xml.gz")).read_bytes())
        if hashlib.sha256(raw).hexdigest() != paper["xml_sha256"]:
            raise ValueError("Full-text checksum mismatch: " + paper["paper_id"])
        xml = ET.fromstring(raw)
        body = paragraphs(xml)
        hits = [dict(paragraph_index=p["paragraph_index"], section=p["section"],
                     paragraph_sha256=hashlib.sha256(p["text"].encode()).hexdigest())
                for p in body if NAME.search(p["text"]) or NAME.search(p["section"])]
        refs = [r.get("id") for r in xml.findall(".//ref-list/ref") if NAME.search("".join(r.itertext()))]
        if hits or refs:
            pid = paper["paper_id"]
            matches[pid] = dict(pmcid=paper["pmcid"], doi=paper["doi"], xml_sha256=paper["xml_sha256"],
                                paragraphs=hits, references_naming_tool=refs)
            if pid in ANCHORS:
                anchor, = [h for h in hits if h["paragraph_index"] == ANCHORS[pid]]
                if not any(VERSIONS[pid] in par["text"] and "beast" in par["text"].lower() for par in body):
                    raise ValueError("Reported BEAST suite version changed: " + pid)
                row, = [r for r in paper["tools"] if r["tool_id"] == "treeannotator"]
                if anchor["paragraph_sha256"] != row["evidence_paragraph_sha256"]:
                    raise ValueError("Reviewed anchor changed: " + pid)
                matches[pid].update(primary_index=ANCHORS[pid], reported_companion_beast=VERSIONS[pid],
                                    reported_standalone_treeannotator_version=None)
    if len(papers) != 250 or set(matches) != set(ANCHORS):
        raise ValueError("Check attribution for additional or missing papers: " + ", ".join(matches))
    return dict(articles_checked=len(papers), reviewed_uses=list(ANCHORS), matches=matches)


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--xml-cache", type=Path, required=True)
    parser.add_argument("--write", action="store_true")
    args = parser.parse_args()
    content = (json.dumps(audit(args.xml_cache), indent=2) + "\n").encode()
    if args.write:
        DEST.parent.mkdir(parents=True, exist_ok=True)
        DEST.write_bytes(content)
    if content != DEST.read_bytes():
        raise SystemExit("Full-text evidence differs from the recorded sources")
