"""Check BWA names, edition evidence and the separate BWA-meth wrapper across 250 primary papers."""
import gzip
import hashlib
import json
from pathlib import Path
import re
import sys
import xml.etree.ElementTree as ET

ROOT = Path(__file__).resolve().parents[3]
sys.path.insert(0,str(ROOT/"tools/literature"))
from catalog_fixed_cohort import verify_fixed_cohort
from collect_omics_review import paragraphs

BWA = r"(?<![A-Za-z0-9_])(?:BWA(?![-_ ‐‑–—]?(?:METH|MEM(?:[-_ ‐‑–—]?[23]|E\b)))(?:[-_ ‐‑–—]?MEM)?(?![A-Za-z0-9_])|Burrows[\s‐‑‒–—−-]+Wheeler\s+align(?:er|ment(?:\s+tool)?))"
METH = r"(?<![A-Za-z0-9_])BWA[-_ ‐‑–—]?meth(?![A-Za-z0-9_])"


def collect(cache):
    data=ROOT/"docs/literature/omics-2023-2026"
    papers=json.loads((data/"papers.json").read_bytes())
    verify_fixed_cohort(ROOT,data,papers)
    roles=json.loads(Path(__file__).with_name("paper_roles.json").read_bytes())
    out={"bwa":{},"bwa-meth":{}}
    for p in papers:
        pid=p["paper_id"]
        xml=gzip.decompress((cache/(p["pmcid"]+".xml.gz")).read_bytes())
        assert hashlib.sha256(xml).hexdigest()==p["xml_sha256"],pid
        contexts=paragraphs(ET.fromstring(xml))
        collected=list(contexts)
        for tool,pattern in (("bwa",BWA),("bwa-meth",METH)):
            found=[]
            for q in collected:
                hit=re.search(pattern,q["match_text"],re.I)
                if hit:
                    found.append(dict(paragraph_index=q["paragraph_index"],section=q["section"],matched_text=hit.group(),
                                      paragraph_sha256=hashlib.sha256(q["text"].encode()).hexdigest()))
            assert bool(found)==(pid in roles and roles[pid]["tool_id"]==tool),(pid,tool)
            if not found:continue
            u=next((u for u in p["tools"] if u["tool_id"]==tool or (pid=="P174" and u["tool_id"]=="bwa")),None)
            primary=next(x for x in found if x["paragraph_index"]==u["evidence_paragraph_index"]) if u else found[0]
            if u:assert primary["paragraph_sha256"]==u["evidence_paragraph_sha256"],pid
            out[tool][pid]=dict(roles[pid],pmcid=p["pmcid"],doi=p["doi"],xml_sha256=p["xml_sha256"],primary=primary,paragraphs=found)
    assert len(out["bwa"])==42 and set(out["bwa-meth"])=={"P174"}
    return dict(checked_papers=len(papers),named_paragraphs=sum(len(r["paragraphs"]) for group in out.values() for r in group.values()),
                papers=out["bwa"],bwa_meth=out["bwa-meth"])
