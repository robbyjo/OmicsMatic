"""Distinguish P242 marginal epistasis from the P219 causal mediation acronym across all frozen papers."""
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

PATTERN=re.compile(r"(?<![A-Za-z0-9])(?:SME|smer)(?![A-Za-z0-9])|sparse marginal epistasis",re.I)
PRIMARY="dfd9efd45f03187e68a7e8401e5da349cd9983470389e39dee96f6dc6fabc0be"

def sha(s):
    return hashlib.sha256(s).hexdigest()

def main():
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument("--xml-cache",type=Path,required=True)
    p.add_argument("--out",type=Path,required=True)
    a=p.parse_args()
    corpus=json.loads((ROOT/"docs/literature/omics-2023-2026/papers.json").read_bytes())
    matches={};hashes={}
    for paper in corpus:
        idx=paper["paper_id"]
        raw=gzip.decompress((a.xml_cache/(paper["pmcid"]+".xml.gz")).read_bytes())
        hashes[idx]=sha(raw)
        if hashes[idx]!=paper["xml_sha256"]:raise ValueError("Frozen XML changed: "+idx)
        tree=ET.fromstring(raw)
        if not PATTERN.search(" ".join(tree.itertext())):continue
        matches[idx]=[]
        for pp in paragraphs(tree):
            t=pp["text"]
            if PATTERN.search(t):
                matches[idx].append(dict(paper=idx,doi=paper["doi"],pmcid=paper["pmcid"],
                    paragraph=pp["paragraph_index"],section=pp["section"],matched=PATTERN.search(t)[0],
                    paragraph_sha256=sha(t.encode()),xml_sha256=hashes[idx]))
    if len(hashes)!=250 or {k:len(v) for k,v in matches.items()}!={"P219":9,"P242":37}:
        raise ValueError("Manual review required for changed SME mentions")
    primary,=(r for r in matches["P242"] if r["paragraph"]==5 and r["paragraph_sha256"]==PRIMARY)
    out=dict(status="PASS",frozen_papers=len(hashes),ordered_corpus_sha256=sha(json.dumps(hashes,sort_keys=True).encode()),
        direct_uses=1,papers={"P242":{"primary":primary,"matching_paragraphs":matches["P242"],
        "role":"The authors develop and apply sparse marginal epistasis, with a genome-wide focal-variant test conditional on externally selected partners. Real scans use DHS and GWAS masks and include an unmasked baseline at selected hits."}},
        rejected={"P219":{"reason":"SME refers to SNP–methylation–expression causal mediation, a separately defined path model.",
                          "matching_paragraphs":matches["P219"]}},
        scope="Separate roles are documented for FAME and mvMAPIT. The archived study package identifies itself as sme 0.0.1. The actively maintained package uses the name smer.")
    with a.out.open("x",encoding="utf8") as f:json.dump(out,f,indent=2,ensure_ascii=False);f.write("\n")

if __name__=="__main__":
    main()
