"""Audit uses and citations of STAAR and relatives against the fixed 250-article collection."""
import argparse
import gzip
import hashlib
import json
from pathlib import Path
import re
import sys
import xml.etree.ElementTree as ET

ROOT=Path(__file__).resolve().parents[3]
sys.path.insert(0,str(ROOT/"tools/literature"))
from collect_omics_review import paragraphs

ROLES={
    "P106":"STAAR background and method citation, and a separately identified MetaSTAAR comparator.",
    "P127":"Original STAAR citation with separately named MetaSTAAR comparison or discussion.",
    "P141":"Lists STAAR among existing rare-variant association tests and cites Li et al.",
    "P154":"Directly ran STAAR 0.9.6 and used its omnibus P as the comparator in human gene discovery.",
    "P204":"Separate MetaSTAAR summary statistics and a STAARpipeline tools reference.",
    "P207":"Cites the 2020 STAAR method in the burden and functional annotation context.",
    "P231":"Prospective use of 5-prime-UTR scores in STAARpipeline proposed in the discussion.",
}
NAME=re.compile("STAAR",re.I)
REFERENCE=re.compile(r"STAAR|10\.1038/s41588-020-0676-4|Dynamic incorporation of multiple in silico functional annotations",re.I)


def main(a):
    papers=json.loads((ROOT/"docs/literature/omics-2023-2026/papers.json").read_bytes())
    checked={};roles={}
    for paper in papers:
        pid=paper["paper_id"]
        raw=gzip.decompress((a.xml_cache/(paper["pmcid"]+".xml.gz")).read_bytes())
        sha=hashlib.sha256(raw).hexdigest()
        if sha!=paper["xml_sha256"]:raise ValueError("Changed article "+pid)
        checked[pid]=sha
        article=ET.fromstring(raw)
        found=[r for r in paragraphs(article) if NAME.search(r["text"])]
        refs=[ref.get("id") for ref in article.findall(".//ref-list/ref") if REFERENCE.search(" ".join(ref.itertext()))]
        if found or refs:
            roles[pid]=dict(article_sha256=sha,doi=paper["doi"],source_role=ROLES[pid],method_references=refs,
                paragraphs=[dict(index=r["paragraph_index"],section=r["section"],sha256=hashlib.sha256(r["text"].encode()).hexdigest()) for r in found])
    assert len(checked)==250 and roles.keys()==ROLES.keys()
    answer=dict(status="PASS",articles=len(checked),catalog_tool_uses=sum(len(r["tools"]) for r in papers),direct_applications=["P154"],
                xml_corpus_sha256=hashlib.sha256(json.dumps(checked,sort_keys=True).encode()).hexdigest(),source_roles=roles)
    a.out.parent.mkdir(exist_ok=True,parents=True)
    a.out.write_text(json.dumps(answer,indent=2)+"\n",encoding="utf8")


if __name__=="__main__":
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument("--xml-cache",type=Path,required=True)
    p.add_argument("--out",type=Path,required=True)
    main(p.parse_args())
