"""Check all SAMtools mentions against the immutable 250-paper XML cohort."""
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

NAME=re.compile(r"(?<![A-Za-z0-9_])samtools(?![A-Za-z0-9_])",re.I)
URL=re.compile(r"https?://\S+",re.I)


def collect(cache):
    data=ROOT/"docs/literature/omics-2023-2026"
    papers=json.loads((data/"papers.json").read_bytes())
    verify_fixed_cohort(ROOT,data,papers)
    roles=json.loads(Path(__file__).with_name("paper_roles.json").read_bytes())
    records={}
    excluded=[]
    for paper in papers:
        pid=paper["paper_id"]
        raw=gzip.decompress((cache/(paper["pmcid"]+".xml.gz")).read_bytes())
        if hashlib.sha256(raw).hexdigest()!=paper["xml_sha256"]:raise ValueError("Changed XML for "+pid)
        matches=[]
        for item in paragraphs(ET.fromstring(raw)):
            sentence=item["match_text"]
            if not NAME.search(sentence):continue
            pointer=dict(paragraph_index=item["paragraph_index"],section=item["section"],
                         paragraph_sha256=hashlib.sha256(item["text"].encode()).hexdigest())
            if not NAME.search(URL.sub("",sentence)):
                excluded.append(dict(paper_id=pid,reason="BCFtools documentation hostname",**pointer))
                continue
            matches.append(pointer)
        if bool(matches)!=(pid in roles):raise ValueError("Changed SAMtools source membership: "+pid)
        if not matches:continue
        use=next((u for u in paper["tools"] if u["tool_id"]=="samtools"),None)
        primary=use["evidence_paragraph_index"] if use else matches[0]["paragraph_index"]
        anchor=next(m for m in matches if m["paragraph_index"]==primary)
        if use and anchor["paragraph_sha256"]!=use["evidence_paragraph_sha256"]:raise ValueError("Source anchor changed: "+pid)
        records[pid]=dict(roles[pid],pmcid=paper["pmcid"],doi=paper["doi"],xml_sha256=paper["xml_sha256"],
                          primary=anchor,paragraphs=matches,attribution="declared-software-only" if pid=="P082" else "methods")
    if set(records)!=set(roles) or len(roles)!=52 or [(p["paper_id"],p["paragraph_index"]) for p in excluded]!=[("P114",64),("P114",73)]:
        raise ValueError("Unexpected SAMtools source census")
    return dict(checked_papers=len(papers),named_papers=len(records),named_paragraphs=sum(len(r["paragraphs"]) for r in records.values()),
                excluded=excluded,papers=records)
