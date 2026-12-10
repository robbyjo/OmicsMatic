"""Reconcile the UCSC bigWigMerge attribution against the frozen set of 250 full-text articles."""
import argparse
import gzip
import hashlib
import json
from pathlib import Path
import re
import sys
from xml.etree import ElementTree as ET

ROOT=Path(__file__).resolve().parents[3]
sys.path.insert(0,str(ROOT/"tools/literature"))
from collect_omics_review import paragraphs


def main():
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument("--xml-cache",type=Path,required=True)
    p.add_argument("--out",type=Path,required=True)
    a=p.parse_args()
    papers=json.loads((ROOT/"docs/literature/omics-2023-2026/papers.json").read_bytes())
    by_id={}
    mentions=[]
    match=re.compile(r"(?<![A-Za-z0-9])bigWigMerge(?![A-Za-z])",re.I)
    for paper in papers:
        raw=gzip.decompress((a.xml_cache/(paper["pmcid"]+".xml.gz")).read_bytes())
        sha=hashlib.sha256(raw).hexdigest()
        if sha!=paper["xml_sha256"]:raise ValueError("Frozen XML mismatch: "+paper["paper_id"])
        by_id[paper["paper_id"]]=sha
        tree=ET.fromstring(raw)
        if not match.search(" ".join(tree.itertext())):continue
        for para in paragraphs(tree):
            if match.search(para["text"]):
                mentions.append(dict(paper=paper["paper_id"],doi=paper["doi"],pmcid=paper["pmcid"],
                                     section=para["section"],paragraph=para["paragraph_index"],
                                     paragraph_sha256=hashlib.sha256(para["text"].encode()).hexdigest(),
                                     xml_sha256=sha))
    if len(by_id)!=250 or len(mentions)!=1 or mentions[0]["paper"]!="P113" or mentions[0]["paragraph_sha256"]!="1e3964ffb9cc57f6ccc712741db98b758d8af2ae8cfd130cf2f0b9799b5e4dab":
        raise ValueError("Inspect changed paper set or previously unreviewed mentions: "+str(mentions))
    result=dict(status="PASS",frozen_papers=len(by_id),mentions=mentions,
                ordered_corpus_sha256=hashlib.sha256(json.dumps(by_id,sort_keys=True).encode()).hexdigest(),
                role="P113 reports using deepTools and UCSC bigWigMerge with DESeq2 scaling factors to generate EU-seq gene tracks for visualization.",
                reported_tool_version=None,reported_tool_command=None,
                deposited_method="GSE262520 provides processed mm10 tracks. The paper does not specify the exact merge inputs, release, flags, scaling values or processing order.")
    with a.out.open("x") as f:
        json.dump(result,f,indent=2)
        f.write("\n")


if __name__=="__main__":
    main()
