"""Identify dRep use in the 250 hash-verified original articles and the original method citation."""
from argparse import ArgumentParser
import gzip
from hashlib import sha256
import json
from pathlib import Path
import re
import sys
import xml.etree.ElementTree as ET

ROOT=Path(__file__).resolve().parents[3]
sys.path.insert(0,str(ROOT/"tools/literature"))
from collect_omics_review import paragraphs

NAME=re.compile(r"\bdrep(?:\b|\d)|mrolm/drep",re.I)
METHOD=re.compile(r"10\.1038/ismej\.2017\.126|drep.{0,15}a tool for fast and accurate genomic comparisons",re.I)
LOCATIONS={"P037":([37],"CR42"),"P054":([79,84],"CR137")}
DETAIL={"P037":"The paper reports quality filtering and bulk dereplication across all participants. Only the released final assembly quality table is used for a numerical check.",
        "P054":"Medium- and high-quality environmental assemblies were dereplicated. dRep secondary cluster identifiers were added to GTDB r220 taxonomy for the downstream abundance catalog."}


def audit(cache):
    papers=json.loads((ROOT/"docs/literature/omics-2023-2026/papers.json").read_bytes())
    checks={}
    applied={}
    for paper in papers:
        pid=paper["paper_id"]
        raw=gzip.decompress((cache/(paper["pmcid"]+".xml.gz")).read_bytes())
        checks[pid]=sha256(raw).hexdigest()
        if checks[pid]!=paper["xml_sha256"]:raise ValueError("Source article differs: "+pid)
        doc=ET.fromstring(raw)
        refs=[r.get("id") for r in doc.findall(".//ref-list/ref") if METHOD.search(" ".join(r.itertext()))]
        if pid=="P002":
            if refs:raise ValueError("Source bibliography needs review")
            continue
        matches=[r for r in paragraphs(doc) if NAME.search(r["text"])]
        urls=[v for el in doc.iter() if el.tag in {"ext-link","uri"} for v in el.attrib.values() if "mrolm/drep" in v.lower()]
        if not (matches or refs or urls):continue
        if pid not in LOCATIONS:raise ValueError("Additional source role requires review: "+pid)
        positions,cite=LOCATIONS[pid]
        assert [r["paragraph_index"] for r in matches]==positions and refs==[cite]
        assert "2.6.2" in matches[0]["text"]
        evidence=[dict(paragraph_index=r["paragraph_index"],section=r["section"],paragraph_sha256=sha256(r["text"].encode()).hexdigest()) for r in matches]
        applied[pid]=dict(pmcid=paper["pmcid"],doi=paper["doi"],xml_sha256=checks[pid],role="applied",reported_version="2.6.2",
                          original_method_reference=cite,matched_text="dRep",evidence=evidence,interpretation=DETAIL[pid])
    if len(checks)!=250 or set(applied)!=set(LOCATIONS):raise ValueError("Fixed corpus differs")
    return dict(status="PASS",articles_checked=250,xml_corpus_sha256=sha256(json.dumps(checks,sort_keys=True).encode()).hexdigest(),
                original_method_doi="10.1038/ismej.2017.126",applied=applied,additional_citation_only={},new_tool_observations=0)


if __name__=="__main__":
    p=ArgumentParser(description=__doc__);p.add_argument("--xml-cache",type=Path,required=True);p.add_argument("--write",action="store_true");a=p.parse_args()
    result=(json.dumps(audit(a.xml_cache),indent=2)+"\n").encode()
    out=ROOT/"docs/literature/drep/SOURCE-ROLES.json"
    if a.write:out.parent.mkdir(exist_ok=True,parents=True);out.write_bytes(result)
    if out.read_bytes()!=result:raise SystemExit("Source role receipt differs")
