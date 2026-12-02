"""Resolve GraphPad, instrument, and BayesPrism mentions in the complete frozen corpus."""
import gzip
import hashlib
import json
from pathlib import Path
import re
import sys
import unicodedata
import xml.etree.ElementTree as ET

ROOT=Path(__file__).resolve().parents[3]
sys.path.insert(0,str(ROOT/"tools/literature"))
from catalog_fixed_cohort import verify_fixed_cohort
from collect_omics_review import paragraphs

EXCLUSIONS={("P040",51):"ABI Prism instrument",("P087",66):"BayesPrism R function new.prism"}
FIGURES={"P080":["Fig2","Fig3","Fig4","Fig5","Fig6","Fig9","Fig12"],"P158":["Fig1","Fig2","Fig3","Fig4"]}


def sha(data):
    return hashlib.sha256(data).hexdigest()


def collect(cache):
    data=ROOT/"docs/literature/omics-2023-2026"
    papers=json.loads((data/"papers.json").read_bytes())
    verify_fixed_cohort(ROOT,data,papers)
    roles=json.loads(Path(__file__).with_name("paper_roles.json").read_bytes())
    result={}
    exclusions=[]
    for paper in papers:
        pid=paper["paper_id"]
        raw=gzip.decompress((cache/(paper["pmcid"]+".xml.gz")).read_bytes())
        if sha(raw)!=paper["xml_sha256"]:raise ValueError("Frozen XML changed: "+pid)
        root=ET.fromstring(raw)
        evidence=[]
        for item in paragraphs(root):
            text=unicodedata.normalize("NFKC",item["text"])
            if not re.search(r"\b(?:GraphPad|Prism)\b",text,re.I):continue
            idx=item["paragraph_index"]
            pointer=dict(paragraph_index=idx,section=item["section"],paragraph_sha256=sha(item["text"].encode()))
            if (pid,idx) in EXCLUSIONS:
                exclusions.append(dict(paper_id=pid,reason=EXCLUSIONS[(pid,idx)],**pointer))
            else:evidence.append(pointer)
        uses=[u for u in paper["tools"] if u["tool_id"]=="graphpad_prism"]
        if bool(evidence)!=(pid in roles) or len(uses)!=int(pid in roles):
            raise ValueError("Unexpected GraphPad paper membership: "+pid)
        if not uses:continue
        use=uses[0]
        if not any(r["paragraph_sha256"]==use["evidence_paragraph_sha256"] and r["paragraph_index"]==use["evidence_paragraph_index"] for r in evidence):
            raise ValueError("Primary source anchor changed: "+pid)
        figures={}
        for fig in root.iter("fig"):
            key=fig.get("id")
            if key not in FIGURES.get(pid,[]):continue
            caption=" ".join("".join(fig.find("caption").itertext()).split())
            figures[key]=dict(label=fig.findtext("label"),caption_sha256=sha(caption.encode()))
        if set(figures)!=set(FIGURES.get(pid,[])):raise ValueError("Missing figure caption: "+pid)
        result[pid]=dict(roles[pid],pmcid=paper["pmcid"],doi=paper["doi"],xml_sha256=paper["xml_sha256"],
                         original_version_near_name=use["version_reported_near_name"],primary_index=use["evidence_paragraph_index"],
                         paragraphs=evidence,figures=figures)
    n=sum(len(r["paragraphs"]) for r in result.values())
    if len(result)!=47 or len(exclusions)!=2 or n+len(exclusions)!=75:raise ValueError("Changed GraphPad mention census")
    return dict(checked_papers=len(papers),named_papers=len(result),eligible_software_paragraphs=n,excluded_mentions=exclusions,papers=result)
