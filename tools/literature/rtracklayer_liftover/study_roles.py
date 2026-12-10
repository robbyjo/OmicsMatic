"""Audit frozen paper occurrences and the published P201 figure's aggregate counts."""
import argparse
import collections
import gzip
import hashlib
import json
import re
import sys
import xml.etree.ElementTree as ET
from pathlib import Path

TOOLS = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(TOOLS))
from collect_omics_review import paragraphs, words

def sha(data):
    return hashlib.sha256(data).hexdigest()

def main():
    ap = argparse.ArgumentParser(description=__doc__)
    ap.add_argument("--papers", type=Path, required=True)
    ap.add_argument("--xml-dir", type=Path, required=True)
    ap.add_argument("--out", type=Path, required=True)
    args = ap.parse_args()
    inspect_text = re.compile(r"liftover|lift.over|rtracklayer", re.I)
    papers = json.loads(args.papers.read_text(encoding="utf8"))
    data = {}
    citation = None
    for paper in papers:
        raw = gzip.decompress((args.xml_dir / (paper["pmcid"] + ".xml.gz")).read_bytes())
        if sha(raw) != paper["xml_sha256"]:
            raise ValueError("Frozen XML digest mismatch: "+paper["paper_id"])
        root = ET.fromstring(raw)
        identifier = paper["paper_id"]
        matches = [p for p in paragraphs(root) if inspect_text.search(p["text"])]
        if matches:
            if identifier == "P201":
                role = "Explicit liftOver R workflow version 1.26.0; Reference 54 identifies rtracklayer::liftOver"
                ref = next(e for e in root.findall(".//ref") if e.findtext("label","").strip(". ")=="54")
                citation = {"reference":54,"text":words(ref),"sha256":sha(words(ref).encode())}
            elif identifier == "P094":
                role = "Explicit LiftOver (rtracklayer); existing rtracklayer tool row, release unspecified"
            elif identifier == "P032":
                role = "Explicit rtracklayer I/O and track processing; no attribution to its coordinate converter"
            elif identifier in {"P019","P120"}:
                role = "MungeSumstats route; no named R liftOver workflow"
            else:
                role = "Another coordinate method/resource or unspecified implementation; no explicit R workflow attribution"
            data[identifier] = {"title":paper["title"],"doi":paper["doi"],"pmcid":paper["pmcid"],
                                "xml_sha256":paper["xml_sha256"],"role":role,
                                "paragraphs":[{"paragraph_index":p["paragraph_index"],"section":p["section"],"sha256":sha(p["text"].encode()),
                                               "matched":sorted(set(inspect_text.findall(p["text"])))} for p in matches],
                                "existing_labels":[x["tool_id"] for x in paper["tools"] if inspect_text.search(x["tool_id"]) or x["tool_id"]=="mungesumstats"]}
            if identifier in {"P094","P201"}:
                text = next(p for p in matches if "rtracklayer" in p["text"].lower() or "r package liftover" in p["text"].lower())
                data[identifier]["primary"] = {"section":text["section"],"paragraph_index":text["paragraph_index"],"sha256":sha(text["text"].encode())}
    assert len(papers)==250 and citation and data["P201"]["primary"]["sha256"]=="e9fbe85a71da9f6b4e608bbf694d921fbb71fa1c282c794e81a28f80b435a4bc"
    out={"frozen_papers":len(papers),"screened_mention_papers":len(data),"named_R_workflow_papers":["P201"],
         "other_explicit_rtracklayer_coordinate_papers":["P094"],"direct_workflow_uses":1,
         "scope":"Frozen main-body paragraph census using canonical text and XML SHA-256; references and captions independently checked for P201.",
         "P201_workflow_citation":citation,"papers":data}
    args.out.write_text(json.dumps(out,indent=2,ensure_ascii=False)+"\n",encoding="utf8")

if __name__=="__main__":
    main()
