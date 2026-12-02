"""Reconcile single-cell Harmony, instrument imaging and Harmony-PyTorch in the fixed cohort."""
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

NAME=r"(?<![\w])(?:Harmony(?:Matrix|Py|Integration)?|RunHarmony|run_harmony|harmony_integrate|(?:ArchR::)?addHarmony)(?![\w])"
GROUPS=("harmony","harmony-imaging","harmony-pytorch")


def collect(cache):
    d=ROOT/"docs/literature/omics-2023-2026"
    papers=json.loads((d/"papers.json").read_bytes())
    verify_fixed_cohort(ROOT,d,papers)
    roles=json.loads(Path(__file__).with_name("paper_roles.json").read_bytes())
    records={k:{} for k in GROUPS}
    for p in papers:
        pid=p["paper_id"]
        xml=gzip.decompress((cache/(p["pmcid"]+".xml.gz")).read_bytes())
        assert hashlib.sha256(xml).hexdigest()==p["xml_sha256"],pid
        found=[]
        contexts=[]
        for q in paragraphs(ET.fromstring(xml)):
            hit=re.search(NAME,q["match_text"],re.I)
            if not hit:continue
            contexts.append(q["match_text"])
            found.append(dict(paragraph_index=q["paragraph_index"],section=q["section"],matched_text=hit.group(),
                              paragraph_sha256=hashlib.sha256(q["text"].encode()).hexdigest()))
        assert bool(found)==(pid in roles),pid
        if not found:continue
        r=roles[pid];tool=r["tool_id"]
        if tool=="harmony-imaging":
            assert all(re.search("Phenix|Revvity|Perkin.?Elmer",q,re.I) for q in contexts),pid
        if tool=="harmony-pytorch":
            assert any("harmony-pytorch" in q.lower() for q in contexts),pid
        u=next((v for v in p["tools"] if v["tool_id"] in GROUPS),None)
        a=next(v for v in found if v["paragraph_index"]==u["evidence_paragraph_index"]) if u else found[0]
        if u:assert u["evidence_paragraph_sha256"]==a["paragraph_sha256"],pid
        records[tool][pid]=dict(r,pmcid=p["pmcid"],doi=p["doi"],xml_sha256=p["xml_sha256"],primary=a,paragraphs=found)
    assert [len(records[k]) for k in GROUPS]==[31,3,1]
    return dict(checked_papers=len(papers),named_papers=35,named_paragraphs=sum(len(r["paragraphs"]) for g in records.values() for r in g.values()),
                papers=records["harmony"],imaging=records["harmony-imaging"],pytorch=records["harmony-pytorch"])
