"""Audit name, method title and DOI across the original 250 catalogued papers."""
import argparse
import gzip
import hashlib
import json
from pathlib import Path
import re
import sys
import xml.etree.ElementTree as ET

BASE=Path(__file__).resolve().parents[3]
sys.path.insert(0,str(BASE/"tools/literature"))
from collect_omics_review import paragraphs

NAME=re.compile(r"\bRare[ -]?Effect\b", re.I)
REFERENCE=re.compile(r"\bRareEffect\b|s41588-026-02705-9|Rare variant effect estimation and polygenic risk prediction",re.I)
PASSAGES=[3,5,10,11,12,15,18,19,20,21,23,24,26,28,29,30,32,54,58]


def audit(cache):
    papers=json.loads((BASE/"docs/literature/omics-2023-2026/papers.json").read_bytes())
    hashes={}
    roles={}
    for paper in papers:
        pid=paper["paper_id"]
        xml=gzip.decompress((cache/(paper["pmcid"]+".xml.gz")).read_bytes())
        hashes[pid]=hashlib.sha256(xml).hexdigest()
        assert hashes[pid]==paper["xml_sha256"],pid
        article=ET.fromstring(xml)
        matches=[r for r in paragraphs(article) if NAME.search(r["text"])]
        cited=[r.get("id") for r in article.findall(".//ref-list/ref") if REFERENCE.search(" ".join(r.itertext()))]
        if matches or cited:
            assert pid=="P141" and [m["paragraph_index"] for m in matches]==PASSAGES and cited==[],pid
            roles[pid]=dict(role="Developed RareEffect and applied it to 100 UK Biobank exome traits for gene heritability, variant effect and polygenic score analyses.",
                doi=paper["doi"],pmcid=paper["pmcid"],source_sha256=hashes[pid],references=cited,
                passages=[dict(index=r["paragraph_index"],section=r["section"],sha256=hashlib.sha256(r["text"].encode()).hexdigest()) for r in matches])
    assert len(hashes)==250 and set(roles)=={"P141"}
    return dict(status="PASS",articles=len(hashes),catalog_tool_uses=sum(len(p["tools"]) for p in papers),
        xml_corpus_sha256=hashlib.sha256(json.dumps(hashes,sort_keys=True).encode()).hexdigest(),
        direct_applications=list(roles),source_roles=roles)


if __name__=="__main__":
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument("--xml-cache",type=Path,required=True)
    p.add_argument("--out",type=Path,required=True)
    a=p.parse_args()
    a.out.parent.mkdir(parents=True,exist_ok=True)
    a.out.write_text(json.dumps(audit(a.xml_cache),indent=2)+"\n")
