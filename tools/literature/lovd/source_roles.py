"""Check the LOVD literature anchors against every full-text file in the fixed cohort."""
import argparse
import gzip
import hashlib
import json
import re
import sys
import xml.etree.ElementTree as ET
from pathlib import Path

ROOT = Path(__file__).resolve().parents[3]
sys.path.insert(0, str(ROOT / "tools/literature"))
from collect_omics_review import paragraphs, words

NAME = re.compile(r"\b(?:LOVD(?:[23](?:\.0)?)?|Leiden Open Variation Database)\b", re.I)
METHOD = re.compile(r"10\.1038/s41431-021-00959-x|10\.1002/humu\.21438", re.I)
PRIMARY = {"P206": 5, "P232": 18}
DEST = ROOT / "docs/literature/lovd/PAPERS-SOURCE-ROLES.json"


def audit(cache):
    papers = json.loads((ROOT / "docs/literature/omics-2023-2026/papers.json").read_bytes())
    matches = {}
    for paper in papers:
        raw = gzip.decompress((cache / (paper["pmcid"] + ".xml.gz")).read_bytes())
        if hashlib.sha256(raw).hexdigest() != paper["xml_sha256"]:
            raise ValueError("Full-text checksum mismatch for " + paper["paper_id"])
        xml = ET.fromstring(raw)
        refs = {ref.get("id") for ref in xml.findall(".//ref-list/ref")
                if NAME.search(words(ref)) or METHOD.search(words(ref))}
        sections = []
        for paragraph in paragraphs(xml):
            if NAME.search(paragraph["text"]) or NAME.search(paragraph["section"]):
                sections.append(dict(paragraph_index=paragraph["paragraph_index"], section=paragraph["section"],
                                     paragraph_sha256=hashlib.sha256(paragraph["text"].encode()).hexdigest()))
        if sections or refs:
            pid = paper["paper_id"]
            applied = pid in PRIMARY
            if applied:
                anchor, = [s for s in sections if s["paragraph_index"] == PRIMARY[pid]]
                row, = [r for r in paper["tools"] if r["tool_id"] == "lovd"]
                if anchor["paragraph_sha256"] != row["evidence_paragraph_sha256"]:
                    raise ValueError("Reviewed LOVD paragraph changed for " + pid)
            matches[pid] = dict(doi=paper["doi"], pmcid=paper["pmcid"], xml_sha256=paper["xml_sha256"],
                                paragraphs=sections, references=sorted(refs), primary_index=PRIMARY.get(pid))
    if len(papers) != 250 or not PRIMARY.keys() <= matches.keys():
        raise ValueError("The fixed cohort or reviewed source anchors are incomplete")
    return dict(articles_checked=len(papers), reviewed_uses=sorted(PRIMARY), matches=matches)


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--xml-cache", type=Path, required=True)
    parser.add_argument("--write", action="store_true")
    args = parser.parse_args()
    result = (json.dumps(audit(args.xml_cache), indent=2, ensure_ascii=False) + "\n").encode()
    if args.write:
        DEST.parent.mkdir(parents=True, exist_ok=True)
        DEST.write_bytes(result)
    if result != DEST.read_bytes():
        raise SystemExit("Reviewed full-text evidence differs")
