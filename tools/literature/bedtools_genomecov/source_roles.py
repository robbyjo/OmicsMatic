"""Verify the BEDTools names, legacy commands and paper-level primary anchors in the fixed cohort."""
import gzip
import hashlib
import json
from pathlib import Path
import re
import sys
import xml.etree.ElementTree as ET

ROOT=Path(__file__).resolve().parents[3]
sys.path.insert(0,str(ROOT/"tools/literature"))
from catalog_fixed_cohort import verify_fixed_cohort
from collect_omics_review import paragraphs

NAME=re.compile(r"(?<![\w])(?:bedtools2?|(?:intersect|merge|coverage|genomeCoverage|bamTo|fastaFrom|closest|shuffle|slop|window|subtract|multiIntersect|complement|sort|map|cluster|nuc|flank|pairTo|annotate)Bed|multiBamCov|bedToBam|bed12ToBed6|genomecov|makewindows|multicov|getfasta)(?![\w])",re.I)


def collect(cache):
    data=ROOT/"docs/literature/omics-2023-2026"
    papers=json.loads((data/"papers.json").read_bytes())
    verify_fixed_cohort(ROOT,data,papers)
    roles=json.loads(Path(__file__).with_name("paper_roles.json").read_bytes())
    records={}
    for p in papers:
        pid=p["paper_id"]
        xml=gzip.decompress((cache/(p["pmcid"]+".xml.gz")).read_bytes())
        if hashlib.sha256(xml).hexdigest()!=p["xml_sha256"]:raise ValueError("XML changed: "+pid)
        found=[]
        for q in paragraphs(ET.fromstring(xml)):
            if not NAME.search(q["match_text"]):continue
            found.append(dict(paragraph_index=q["paragraph_index"],section=q["section"],paragraph_sha256=hashlib.sha256(q["text"].encode()).hexdigest()))
        if bool(found)!=(pid in roles):raise ValueError("Changed source membership: "+pid)
        if not found:continue
        u=next((x for x in p["tools"] if x["tool_id"]=="bedtools"),None)
        if not u and pid!="P124":raise ValueError("Missing existing observation: "+pid)
        a=next(x for x in found if x["paragraph_index"]==(u["evidence_paragraph_index"] if u else 55))
        if u and a["paragraph_sha256"]!=u["evidence_paragraph_sha256"]:raise ValueError("Changed source anchor: "+pid)
        records[pid]=dict(roles[pid],pmcid=p["pmcid"],doi=p["doi"],xml_sha256=p["xml_sha256"],primary=a,paragraphs=found,
                          attribution="depth-operation-command-unspecified" if pid=="P111" else "methods")
    total=sum(len(r["paragraphs"]) for r in records.values())
    if len(records)!=44 or total!=76:raise ValueError("Unexpected BEDTools paper or paragraph census")
    return dict(checked_papers=len(papers),named_papers=len(records),named_paragraphs=total,papers=records)
