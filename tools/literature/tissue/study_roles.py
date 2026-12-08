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

NAME=re.compile(r"(?<![A-Za-z0-9])TISSUE(?![A-Za-z0-9])|(?i:transcript imputation with spatial single.cell uncertainty estimation|uncertainty.calibrated prediction of single.cell spatial transcriptomics|10\.1038/s41592-024-02184-y|10\.1101/2023\.04\.25\.538326|PMID\s*:?\s*38347138)")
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
    found["P009"]["role"]="Applied for conformal calibration and uncertainty-aware differential expression and signature testing in mouse spatial transcriptomes. The external clock missing-gene SpaGE analysis is a separate use."
    return dict(status="PASS",articles=len(hashes),source_roles=found,xml_corpus_sha256=h(json.dumps(hashes,sort_keys=True).encode()),
        scope="Complete full-text XMLs, canonical paragraphs, figure/table captions and entries, embedded supplementary text and original method/resource citation links. Separately linked P009 supplementary tables and authors' executed code investigated.")


if __name__=="__main__":
    a=argparse.ArgumentParser()
    a.add_argument("--xml-cache",required=True,type=Path)
    a.add_argument("--out",required=True,type=Path)
    args=a.parse_args()
    args.out.parent.mkdir(parents=True,exist_ok=True)
    args.out.write_text(json.dumps(scan(args.xml_cache),indent=2)+"\n")
