"""Resolve direct VEST4 analyses, family-only mentions and method citations in the fixed corpus."""
import argparse
import gzip
import hashlib
import json
import re
import sys
import xml.etree.ElementTree as E
from pathlib import Path

BASE=Path(__file__).resolve().parents[3]
sys.path.insert(0,str(BASE/"tools/literature"))
from collect_omics_review import paragraphs

NAME=re.compile(r"(?<![A-Za-z])VEST(?:[\s_-]?[1234])?(?![A-Za-z])|variant effect scoring tool",re.I)
METHOD=re.compile(r"10\.1186/1471-2164-14-S3-S3|variant effect scoring tool",re.I)

def audit(cache):
    papers=json.loads((BASE/"docs/literature/omics-2023-2026/papers.json").read_bytes());hashes={};roles={};extra={}
    for p in papers:
        pid=p["paper_id"];raw=gzip.decompress((cache/(p["pmcid"]+".xml.gz")).read_bytes());digest=hashlib.sha256(raw).hexdigest();hashes[pid]=digest
        assert digest==p["xml_sha256"]
        tree=E.fromstring(raw);items=paragraphs(tree);refs=[r.get("id") for r in tree.findall(".//ref-list/ref") if METHOD.search(" ".join(r.itertext()))]
        hits=[r for r in items if NAME.search(r["text"])]
        if not (hits or refs):continue
        def ident(r):return dict(index=r["paragraph_index"],section=r["section"],sha256=hashlib.sha256(r["text"].encode()).hexdigest())
        entry=dict(doi=p["doi"],pmcid=p["pmcid"],xml_sha256=digest,passages=[ident(r) for r in hits],original_method_citations=refs)
        if pid=="P103":
            entry.update(role="Applied VEST4 comparator scores to phenotype severity and case-versus-control tasks. Released S1, S4 and S5 contain actual VEST4 results or inputs.",method_source=ident(next(r for r in items if "dbNSFP (v.4.7)" in r["text"])))
            roles[pid]=entry
        elif pid=="P174":
            entry.update(role="Applied a dbNSFP VEST4 raw score to 11 missense variants. S2 gives the actual values and colors and S5 supplies the transcript scores and rank values.")
            roles[pid]=entry
        elif pid=="P091":
            assert all("REVEL" in r["text"] and "VEST," in r["text"] for r in hits)
            entry.update(role="Unversioned VEST is listed as a constituent of REVEL. The article establishes an application of REVEL and gives no separate VEST4 run.")
            extra[pid]=entry
        else:raise AssertionError(pid)
    assert len(hashes)==250 and set(roles)=={"P103","P174"} and set(extra)=={"P091"}
    return dict(status="PASS",articles=len(hashes),source_roles=roles,indirect_family_mentions=extra,
                xml_corpus_sha256=hashlib.sha256(json.dumps(hashes,sort_keys=True).encode()).hexdigest())

if __name__=="__main__":
    p=argparse.ArgumentParser();p.add_argument("--xml-cache",required=True,type=Path);p.add_argument("--out",required=True,type=Path)
    a=p.parse_args();a.out.parent.mkdir(exist_ok=True,parents=True);a.out.write_text(json.dumps(audit(a.xml_cache),indent=2)+"\n")
