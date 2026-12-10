"""Resolve FAME as statistical software, a disease acronym, or a reference surname across the frozen corpus."""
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

PATTERN=re.compile(r"\bFAME\b|fast marginal epistasis",re.I)
ROLES={3:"Prior method and algorithm.",4:"Computation and scientific motivation.",29:"Simulated-trait analysis settings and shared input.",
       30:"Applied upstream repository, exact release and settings convention.",31:"Measured single-SNP timing and hardware.",
       32:"Runtime comparison and projection.",35:"Null calibration.",38:"Power comparison design.",39:"Power results.",
       47:"UK Biobank selected-hit comparison via Table S12.",53:"Acknowledgment of developer discussions."}

def sha(x):
    return hashlib.sha256(x).hexdigest()

def main():
    p=argparse.ArgumentParser(description=__doc__);p.add_argument("--xml-cache",type=Path,required=True);p.add_argument("--out",type=Path,required=True)
    a=p.parse_args();matches={};hashes={};excluded={}
    for rec in json.loads((ROOT/"docs/literature/omics-2023-2026/papers.json").read_bytes()):
        id=rec["paper_id"];raw=gzip.decompress((a.xml_cache/(rec["pmcid"]+".xml.gz")).read_bytes())
        if sha(raw)!=rec["xml_sha256"]:raise ValueError("Changed frozen XML for "+id)
        hashes[id]=sha(raw);tree=ET.fromstring(raw)
        if not PATTERN.search(" ".join(tree.itertext())):continue
        hits=[]
        for pp in paragraphs(tree):
            if PATTERN.search(pp["text"]):
                hits.append(dict(paper=id,doi=rec["doi"],pmcid=rec["pmcid"],section=pp["section"],paragraph=pp["paragraph_index"],
                                 paragraph_sha256=sha(pp["text"].encode()),xml_sha256=sha(raw),matched=PATTERN.search(pp["text"])[0],
                                 role=ROLES[pp["paragraph_index"]] if id=="P242" else "Familial adult myoclonic epilepsy."))
        matches[id]=hits
        if id=="P197":
            r,=(e for e in tree.findall(".//ref") if PATTERN.search(" ".join(e.itertext())))
            excluded[id]=dict(ref_id=r.get("id"),reference_sha256=sha(" ".join(r.itertext()).encode()),doi=rec["doi"],xml_sha256=sha(raw),
                              reason="Fame is the surname of a cited author.")
        if id=="P033":excluded[id]=dict(primary=hits[0],reason="The abbreviation names a disease.")
    if len(hashes)!=250 or {k:len(v) for k,v in matches.items()}!={"P033":1,"P197":0,"P242":11}:raise ValueError("Manual review required")
    primary,=(v for v in matches["P242"] if v["paragraph"]==30 and v["paragraph_sha256"]=="b42894e05664fc835a6584e0b8927006552bc24e1fe190b8269ef1b3a214c70a")
    out=dict(status="PASS",frozen_papers=250,direct_uses=1,papers={"P242":{"primary":primary,"mentions":matches["P242"]}},
             rejected=excluded,ordered_corpus_sha256=sha(json.dumps(hashes,sort_keys=True).encode()),
             study_software_commit="cfdd03f241400ff9dc045370540204013d65fb99",
             scope="One applied P242 software use. The later Nature Genetics FAME methods article is outside this fixed 250-paper set.")
    a.out.parent.mkdir(parents=True,exist_ok=True)
    with a.out.open("x",encoding="utf8") as f:json.dump(out,f,indent=2,ensure_ascii=False);f.write("\n")

if __name__=="__main__":
    main()
