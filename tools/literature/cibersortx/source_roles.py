"""Verify CIBERSORTx use and separate citation, availability and applied methods across the 250 papers."""
from pathlib import Path
import argparse
import gzip
import hashlib
import json
import re
import sys
import xml.etree.ElementTree as ET

ROOT=Path(__file__).resolve().parents[3]
sys.path.insert(0,str(ROOT/"tools/literature"))
from collect_omics_review import paragraphs

NAME=re.compile(r"(?<![A-Za-z0-9_])CIBER[ -]?SORTx?(?![A-Za-z0-9_])",re.I)
ANCHORS={"P046":31,"P148":58}
EXPECTED={"P046":[31,74,80],"P148":[22,31,58]}


def audit(cache):
    papers=json.loads((ROOT/"docs/literature/omics-2023-2026/papers.json").read_bytes())
    result={"articles_checked":len(papers),"applied_papers":{},"bibliography_mentions":{}}
    for p in papers:
        pid=p["paper_id"]
        raw=gzip.decompress((cache/(p["pmcid"]+".xml.gz")).read_bytes())
        if hashlib.sha256(raw).hexdigest()!=p["xml_sha256"]:
            raise ValueError("Original publication changed at "+pid)
        xml=ET.fromstring(raw)
        hits=[]
        for i,part in enumerate(paragraphs(xml),1):
            names=sorted(set(NAME.findall(part["text"])))
            if names:
                hits.append(dict(paragraph=i,section=part["section"],matched_names=names,
                                 sha256=hashlib.sha256(part["text"].encode()).hexdigest()))
        refs=[x.get("id") for x in xml.findall(".//ref-list/ref") if NAME.search("".join(x.itertext()))]
        if refs:
            result["bibliography_mentions"][pid]=refs
        if [h["paragraph"] for h in hits]!=EXPECTED.get(pid,[]):
            raise ValueError("Review new or missing CIBERSORT-family text at "+pid)
        if hits:
            row,=[r for r in p["tools"] if r["tool_id"]=="cibersort"]
            anchor,=[h for h in hits if h["paragraph"]==ANCHORS[pid]]
            if row["evidence_paragraph_sha256"]!=anchor["sha256"] or any(h["matched_names"]!=["CIBERSORTx"] for h in hits):
                raise ValueError("Paper label or evidence hash differs at "+pid)
            result["applied_papers"][pid]=dict(doi=p["doi"],pmcid=p["pmcid"],xml_sha256=p["xml_sha256"],
                paper_tool_name="CIBERSORTx",reported_software_release=None,methods_paragraph=anchor["paragraph"],
                method_text_sha256=anchor["sha256"],named_passages=hits)
    return result


if __name__=="__main__":
    ap=argparse.ArgumentParser(description=__doc__)
    ap.add_argument("--xml-cache",type=Path,required=True)
    ap.add_argument("--write",action="store_true")
    a=ap.parse_args()
    record=audit(a.xml_cache)
    dest=ROOT/"docs/literature/cibersortx/SOURCE-ROLES.json"
    if a.write: dest.write_bytes((json.dumps(record,indent=2)+"\n").encode())
    elif json.loads(dest.read_bytes())!=record: raise SystemExit("Source roles differ")
    print("Verified",record["articles_checked"],"articles and",len(record["applied_papers"]),"CIBERSORTx uses")
