"""Verify archived XML identities and record each ColabFold use in the fixed literature review."""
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
from collect_omics_review import paragraphs, words

NAME = re.compile(r"\bcolab[\s-]*fold(?![a-z])", re.I)
ROLES = {
    "P017": {"version": None, "role": "Structure prediction and confidence-based catalogue annotation.",
             "scope": "Literature evidence only."},
    "P026": {"version": "1.5.2", "role": "Structural modelling of the study's protein complexes.",
             "scope": "Literature evidence only."},
    "P028": {"version": None, "role": "Three overlapping human apoB100 sequence fragments were predicted with AF2 in ColabFold and used to initialize subsequent cryo-EM and MD refinement.",
             "human_data": ["9E9R", "9EA7", "9EAG", "EMD-47801"], "figures": ["Extended Data Fig. 5", "Supplementary Fig. 2E"]},
    "P232": {"version": "1.5.5", "role": "Human JAG1–NOTCH2 complex prediction and individual JAG1 cysteine variant pTM measurements.",
             "human_data": ["4CBZ"], "homolog_reference": "5UK5 rat NOTCH1/JAG1",
             "figures": ["Fig. 4D–G", "Table S4"]},
}


def audit(cache):
    catalogue = json.loads((ROOT / "docs/literature/omics-2023-2026/papers.json").read_text(encoding="utf-8"))
    hits = {}
    for paper in catalogue:
        raw = gzip.decompress((cache / (paper["pmcid"] + ".xml.gz")).read_bytes())
        assert hashlib.sha256(raw).hexdigest() == paper["xml_sha256"]
        xml = ET.fromstring(raw)
        body = []
        all_paragraphs = paragraphs(xml)
        for row in all_paragraphs:
            if NAME.search(row["text"]):
                body.append(dict(paragraph_index=row["paragraph_index"], section=row["section"],
                                 paragraph_sha256=hashlib.sha256(row["text"].encode()).hexdigest()))
        cites = [r.get("id") for r in xml.findall(".//ref-list/ref") if NAME.search(" ".join(r.itertext()))]
        citation_contexts = []
        by_text = {r["text"]: r for r in all_paragraphs}
        for p in xml.findall(".//body//p"):
            referred = sorted(set(cites).intersection(ref for x in p.iter("xref") for ref in x.get("rid","").split()))
            if referred and words(p) in by_text:
                row=by_text[words(p)]
                citation_contexts.append(dict(paragraph_index=row["paragraph_index"],references=referred,
                                         paragraph_sha256=hashlib.sha256(row["text"].encode()).hexdigest()))
        if body or cites:
            hits[paper["paper_id"]] = dict(doi=paper["doi"], pmcid=paper["pmcid"], xml_sha256=paper["xml_sha256"],
                                          body=body, bibliography=cites,body_citation_contexts=citation_contexts)
    assert len(catalogue)==250 and {p for p,r in hits.items() if r["body"]}==set(ROLES)
    assert any(r["paragraph_index"]==25 for r in hits["P052"]["body_citation_contexts"])
    return dict(articles_checked=len(catalogue), applied=ROLES, matches=hits,
                additional_citation_linked={"P052":"The authors extracted structures from AlphaFold2 predictions and linked that clause to the ColabFold methods paper (ref. 42). The source does not identify who ran ColabFold or where the prediction files originated. The software-specific execution is unverified."})


if __name__ == "__main__":
    ap = argparse.ArgumentParser(description=__doc__)
    ap.add_argument("--xml-cache",required=True,type=Path)
    ap.add_argument("--write",action="store_true")
    args = ap.parse_args()
    target=ROOT/"docs/literature/colabfold/PAPERS-SOURCE-ROLES.json"
    value=(json.dumps(audit(args.xml_cache),indent=2,ensure_ascii=False)+"\n").encode()
    if args.write:
        target.parent.mkdir(exist_ok=True,parents=True)
        target.write_bytes(value)
    assert target.read_bytes()==value
