"""Search each frozen article for all three P227 annotation packages and record the distinct evidence levels."""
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

NAMES=["AnnotationHub","BiocFileCache","BiocGenerics"]
def sha(b):return hashlib.sha256(b).hexdigest()

def main():
    parser=argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--xml-cache",type=Path,required=True);parser.add_argument("--out",type=Path,required=True)
    a=parser.parse_args();hashes={};hits={}
    rx=re.compile(r"\b(?:"+"|".join(NAMES)+r")\b",re.I)
    for paper in json.loads((ROOT/"docs/literature/omics-2023-2026/papers.json").read_bytes()):
        i=paper["paper_id"];raw=gzip.decompress((a.xml_cache/(paper["pmcid"]+".xml.gz")).read_bytes())
        assert sha(raw)==paper["xml_sha256"]
        hashes[i]=sha(raw);tree=ET.fromstring(raw)
        if not rx.search(" ".join(tree.itertext())):continue
        h=[]
        for p in paragraphs(tree):
            found=rx.findall(p["text"])
            if found:h.append(dict(paper=i,pmcid=paper["pmcid"],doi=paper["doi"],xml_sha256=sha(raw),section=p["section"],
                         paragraph=p["paragraph_index"],paragraph_sha256=sha(p["text"].encode()),matched=found))
        hits[i]=h
    assert len(hashes)==250 and list(hits)==["P227"] and len(hits["P227"])==1
    hit=hits["P227"][0];assert hit["paragraph"]==35 and hit["matched"]==NAMES
    ans=dict(status="PASS",frozen_papers=250,ordered_corpus_sha256=sha(json.dumps(hashes,sort_keys=True).encode()),
        direct_paper_mentions={n:1 for n in NAMES},papers={"P227":{"primary":hit,"methods":{
         "AnnotationHub":{"version":"2.18.0","scope":"Direct query and first EnsDb retrieval in the invoked R script."},
         "BiocFileCache":{"version":"1.10.2","scope":"Paper-reported supporting package; the script calls AnnotationHub and includes no explicit BiocFileCache function."},
         "BiocGenerics":{"version":"0.32.0","scope":"Paper-reported supporting package; no explicit standalone BiocGenerics invocation in the script."},
         "tximport":{"version":"1.14.2","scope":"Three explicit Salmon count-matrix imports."},
         "Salmon":{"version":"1.1.0","scope":"Transcript-level quantification; separate carrier analysis reads quant.sf directly."}}}},
        study_commit="dbedae20b640a22c7c394a2bbc16be08505db698",pipeline_commit="04760d1318da98db22bd5c0717ed61da56d08d1c")
    with a.out.open("x",encoding="utf8",newline="\n") as f:json.dump(ans,f,indent=2);f.write("\n")

if __name__=="__main__":main()
