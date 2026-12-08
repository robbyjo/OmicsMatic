"""Classify every IBIS name or original-method citation in the frozen 250-paper corpus."""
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

TOOL=re.compile(r"\bIBIS\b",re.I)
SOURCE=re.compile(r"2020\.02\.012|Rapid,? phase.free detection of long identity.by.descent",re.I)

def audit(cache):
    papers=json.loads((BASE/"docs/literature/omics-2023-2026/papers.json").read_bytes())
    hashes,roles={},{}
    for paper in papers:
        pid=paper["paper_id"]
        blob=gzip.decompress((cache/(paper["pmcid"]+".xml.gz")).read_bytes())
        hashes[pid]=hashlib.sha256(blob).hexdigest()
        assert hashes[pid]==paper["xml_sha256"],pid
        root=ET.fromstring(blob)
        hits=[r for r in paragraphs(root) if TOOL.search(r["text"])]
        cites=[r.get("id") for r in root.findall(".//ref-list/ref") if SOURCE.search(" ".join(r.itertext()))]
        if not hits and not cites:continue
        if pid=="P054":
            assert len(hits)==1 and "ibis coassemble" in hits[0]["text"] and not cites
            role="Unrelated Bin Chicken coassembly executable named ibis."
        elif pid=="P078":
            assert len(hits)==1 and "opposing homozygotes" in hits[0]["text"] and cites==["CR23"]
            role="Direct benchmark comparator on downsampled ancient human genomes and high-coverage truth caller before visual curation."
        else:
            assert cites and not hits,(pid,cites)
            role="Cites the original method without an explicit IBIS name in reviewed prose."
        roles[pid]=dict(role=role,doi=paper["doi"],pmcid=paper["pmcid"],references=cites,
                        passages=[dict(index=x["paragraph_index"],section=x["section"],sha256=hashlib.sha256(x["text"].encode()).hexdigest()) for x in hits])
    assert len(hashes)==250 and {"P054","P078"}<=roles.keys()
    return dict(status="PASS",articles=len(hashes),catalog_tool_uses=sum(len(x["tools"]) for x in papers),
                xml_corpus_sha256=hashlib.sha256(json.dumps(hashes,sort_keys=True).encode()).hexdigest(),
                direct_applications=["P078"],source_roles=roles)

if __name__=="__main__":
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument("--xml-cache",required=True,type=Path)
    p.add_argument("--out",required=True,type=Path)
    a=p.parse_args()
    a.out.parent.mkdir(parents=True,exist_ok=True)
    a.out.write_text(json.dumps(audit(a.xml_cache),indent=2)+"\n")
