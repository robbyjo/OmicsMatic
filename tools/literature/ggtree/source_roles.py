"""Check ggtree source roles in the 250 original articles and P041's published Supplementary Note 7."""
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
from supplementary_pdf_evidence import describe

PRIMARY = {"P037": 64, "P235": 6}
NAME = re.compile(r"(?<![A-Za-z])ggtree(?![A-Za-z])", re.I)
DEST = ROOT / "docs/literature/ggtree/PAPERS-SOURCE-ROLES.json"
REFERENCE = ROOT / "docs/literature/treeannotator/STUDY-REFERENCES.json"


def audit(xml_cache, supplement):
    catalog = json.loads((ROOT/"docs/literature/omics-2023-2026/papers.json").read_bytes())
    roles, citations = {}, {}
    for paper in catalog:
        pid = paper["paper_id"]
        raw = gzip.decompress((xml_cache/(paper["pmcid"]+".xml.gz")).read_bytes())
        if hashlib.sha256(raw).hexdigest() != paper["xml_sha256"]:
            raise ValueError("Article checksum mismatch at "+pid)
        xml = ET.fromstring(raw)
        refs = [r.get("id") for r in xml.findall(".//ref-list/ref") if NAME.search("".join(r.itertext()))]
        if refs:
            citations[pid] = refs
        body = [q for q in paragraphs(xml) if NAME.search(q["text"]) or NAME.search(q["section"])]
        if body:
            if pid not in PRIMARY:
                raise ValueError("Review additional main-text usage at "+pid)
            index = PRIMARY[pid]
            anchor, = [q for q in body if q["paragraph_index"] == index]
            event, = [row for row in paper["tools"] if row["tool_id"] == "ggtree"]
            digest = hashlib.sha256(anchor["text"].encode()).hexdigest()
            if digest != event["evidence_paragraph_sha256"] or "3.2.1" not in anchor["text"]:
                raise ValueError("The reviewed paper use or package release changed at "+pid)
            roles[pid] = dict(source_kind="article-xml", pmcid=paper["pmcid"], doi=paper["doi"], xml_sha256=paper["xml_sha256"],
                              primary_index=index, section=anchor["section"], paragraph_sha256=digest, reported_package_version="3.2.1")
        if pid == "P041":
            ref, = [r for r in json.loads(REFERENCE.read_bytes())["objects"] if r["name"] == "P041-supp.pdf"]
            pdf = describe(supplement, ref["source_url"], 1, 25, "ggtree")
            if pdf["source_identity"]["sha256"] != ref["sha256"] or not ref["full_generation_readback_verified"]:
                raise ValueError("P041 supplementary PDF differs from its verified source generation")
            from pypdf import PdfReader
            text = PdfReader(supplement, strict=True).pages[24].extract_text(extraction_mode="plain")
            if not re.search(r"tree\s+visualisation\s+was\s+carried\s+out\s+using\s+ggtree",text,re.I):
                raise ValueError("Prior source no longer supports the plotted-tree use")
            roles[pid] = dict(source_kind="supplementary-pdf", pmcid=paper["pmcid"], doi=paper["doi"], xml_sha256=paper["xml_sha256"],
                              section="Supplementary Note 7, Mitochondrial Genetic Structure and Diversity, physical PDF page 25 (printed page 24)",
                              evidence_pdf=pdf, reference_uri=ref["uri"], generation=ref["generation"], reported_package_version=None)
    if len(catalog) != 250 or set(roles) != {"P037","P041","P235"}:
        raise ValueError("Source corpus or reviewed role set differs")
    return dict(articles_checked=len(catalog), applied_papers=roles, bibliography_mentions=citations,
                scope="Main-text screening plus the directly inspected mitochondrial methods supplement for P041.")


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--xml-cache", type=Path, required=True)
    parser.add_argument("--p041-supplement", type=Path, required=True)
    parser.add_argument("--write", action="store_true")
    args = parser.parse_args()
    raw = (json.dumps(audit(args.xml_cache,args.p041_supplement), indent=2) + "\n").encode()
    if args.write:
        DEST.parent.mkdir(parents=True, exist_ok=True)
        DEST.write_bytes(raw)
    if raw != DEST.read_bytes():
        raise SystemExit("Reviewed source roles differ")
