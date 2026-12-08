"""Search the fixed, digest-verified 250-paper JATS corpus, including captions and references."""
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

NAME=re.compile(r"STAR[- _]?Fusion|Fusion[- _]?Inspector|10\.1186/s13059-019-1842-9|10\.1016/j\.crmeth\.2023\.100467",re.I)

def h(t):return hashlib.sha256(t).hexdigest()

def scan(cache):
    papers=json.loads((ROOT/"docs/literature/omics-2023-2026/papers.json").read_bytes())
    hashes,found={},{}
    for item in papers:
        code=item["paper_id"]
        xml=gzip.decompress((cache/(item["pmcid"]+".xml.gz")).read_bytes())
        hashes[code]=h(xml)
        assert hashes[code]==item["xml_sha256"]
        root=ET.fromstring(xml)
        refs=[r.get("id") for r in root.findall(".//ref-list/ref") if NAME.search("".join(r.itertext()))]
        pp=[dict(index=p["paragraph_index"],section=p["section"],sha256=h(p["text"].encode()))
            for p in paragraphs(root) if NAME.search(p["text"])]
        scopes=[]
        for tag in ("fig","table-wrap","supplementary-material","boxed-text","sec"):
            for i,elem in enumerate(root.iter(tag),1):
                nodes=list(elem.findall("p")) if tag=="sec" else [elem]
                for j,x in enumerate(nodes,1):
                    txt=" ".join("".join(x.itertext()).split())
                    cited=sorted({r for z in x.iter("xref") for r in z.get("rid","").split() if r in refs})
                    if NAME.search(txt) or cited:
                        scopes.append(dict(locator=(elem.get("id") or tag+str(i))+(f"/p{j}" if tag=="sec" else ""),method_xrefs=cited,sha256=h(txt.encode())))
        if refs or pp or scopes or NAME.search(" ".join("".join(root.itertext()).split())):
            found[code]=dict(doi=item["doi"],pmcid=item["pmcid"],xml_sha256=hashes[code],method_references=refs,passages=pp,scoped_passages=scopes)
    assert len(hashes)==250
    for code, entry in found.items():
        entry["role"]="applied" if code=="P227" else "review"
        if code=="P227":
            entry["tool_roles"]={"STAR-Fusion":"Candidate RNA fusion discovery in sensitive and stringent runs; version 1.10.1.", "FusionInspector":"Stringent fusion validation, read evidence visualization and coding-effect assessment; version unreported."}
    assert set(found)=={"P227"}
    return dict(status="PASS",articles=len(hashes),source_roles=found,xml_corpus_sha256=h(json.dumps(hashes,sort_keys=True).encode()),scope="Canonical paragraphs, captions, figure and table content, supplementary descriptions, bibliography and citation cross-references; plain STAR aligner occurrences are excluded.")
if __name__=="__main__":
    a=argparse.ArgumentParser()
    a.add_argument("--xml-cache",required=True,type=Path)
    a.add_argument("--out",required=True,type=Path)
    args=a.parse_args()
    args.out.parent.mkdir(parents=True,exist_ok=True)
    args.out.write_text(json.dumps(scan(args.xml_cache),indent=2)+"\n")
