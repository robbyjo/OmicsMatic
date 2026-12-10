"""Verify named kernelshap and other SHAP mentions throughout the frozen 250-paper collection."""
import argparse, gzip, hashlib, json, re, sys
from pathlib import Path
from xml.etree import ElementTree as ET
ROOT=Path(__file__).resolve().parents[3]
sys.path.insert(0,str(ROOT/"tools/literature"))
from collect_omics_review import paragraphs

def sha(b): return hashlib.sha256(b).hexdigest()

def main():
    parser=argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--xml-cache",required=True,type=Path)
    parser.add_argument("--out",required=True,type=Path)
    args=parser.parse_args();digests={};named={};generic={}
    name=re.compile(r"\bkernel\s*[-_]?\s*shap\b",re.I)
    for rec in json.loads((ROOT/"docs/literature/omics-2023-2026/papers.json").read_bytes()):
        key=rec["paper_id"];raw=gzip.decompress((args.xml_cache/(rec["pmcid"]+".xml.gz")).read_bytes())
        if sha(raw)!=rec["xml_sha256"]: raise ValueError(key)
        digests[key]=sha(raw);root=ET.fromstring(raw)
        for par in paragraphs(root):
            m=name.search(par["text"]); g=re.search(r"\bSHAP\b",par["text"])
            if not (m or g):continue
            item=dict(paper=key,doi=rec["doi"],pmcid=rec["pmcid"],xml_sha256=sha(raw),section=par["section"],paragraph=par["paragraph_index"],
                      paragraph_sha256=sha(par["text"].encode()),matched=(m or g)[0])
            (named if m else generic).setdefault(key,[]).append(item)
        if name.search(" ".join(root.itertext())) and key not in named: raise ValueError("Review non-narrative mention: "+key)
    assert len(digests)==250 and {k:len(v) for k,v in named.items()}=={"P191":1}
    assert set(generic)=={"P065","P148","P191"} and named["P191"][0]["paragraph"]==20
    result=dict(status="PASS",frozen_papers=250,direct_uses=1,ordered_corpus_sha256=sha(json.dumps(digests,sort_keys=True).encode()),
        papers={"P191":{"primary":named["P191"][0],"other_SHAP_text":generic["P191"],"role":"Explain six full disease risk models using kernelshap."}},
        excluded={"P065":{"mentions":generic["P065"],"role":"DeepExplainer from the separate SHAP package."},
         "P148":{"mentions":generic["P148"],"role":"SHAP framework, with no kernelshap R package attribution."}})
    with args.out.open("x",encoding="utf8") as f:json.dump(result,f,indent=2);f.write("\n")

if __name__=="__main__":main()
