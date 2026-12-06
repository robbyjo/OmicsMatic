"""Audit every fixed original article for ggraph and preserve links to the authors' plotting code."""
import argparse
import gzip
from hashlib import sha256
import json
from pathlib import Path
import re
import sys
from xml.etree import ElementTree as ET

ROOT=Path(__file__).resolve().parents[3]
sys.path.insert(0,str(ROOT/"tools/literature"))
from collect_omics_review import paragraphs

# Some JATS text joins the citation number straight to the package name.
NAME=re.compile(r"(?<![A-Za-z])ggraph(?![A-Za-z])",re.I)


def audit(cache):
    papers=json.loads((ROOT/"docs/literature/omics-2023-2026/papers.json").read_bytes())
    code=json.loads((ROOT/"docs/literature/igraph/AUTHOR-CODE.json").read_bytes())
    found,refs={},{}
    for p in papers:
        raw=gzip.decompress((cache/(p["pmcid"]+".xml.gz")).read_bytes())
        assert sha256(raw).hexdigest()==p["xml_sha256"]
        root=ET.fromstring(raw)
        evidence=[r for r in paragraphs(root) if NAME.search(r["text"])]
        ids=[r.get("id") for r in root.findall(".//ref-list/ref") if NAME.search(" ".join(r.itertext()))]
        if ids:refs[p["paper_id"]]=ids
        if evidence:
            key=p["paper_id"]
            found[key]=dict(doi=p["doi"],pmcid=p["pmcid"],xml_sha256=p["xml_sha256"],
                version="2.1.0",anchors=[dict(paragraph_index=r["paragraph_index"],section=r["section"],
                sha256=sha256(r["text"].encode()).hexdigest()) for r in evidence],
                author_source=code["anchors"][key]["ggraph"])
            assert re.search(r"ggraph\d*\s*\(v\.?2\.1\.0\)",evidence[0]["text"],re.I)
    assert len(papers)==250 and set(found)=={"P032","P100"}
    found["P032"]["role"]="Show the five directed, attributed networks in Figures 3b/c and 4d with linear arc diagrams."
    found["P100"]["role"]="Draw the human liver regulatory network in Figure 4d with the Fruchterman–Reingold layout and mapped edge importance."
    return dict(articles_checked=len(papers),applied=found,bibliography=refs)


if __name__=="__main__":
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument("--xml-cache",type=Path,required=True); p.add_argument("--write",action="store_true")
    a=p.parse_args()
    dest=ROOT/"docs/literature/ggraph/PAPERS-SOURCE-ROLES.json"
    record=(json.dumps(audit(a.xml_cache),indent=2)+"\n").encode()
    if a.write:
        dest.parent.mkdir(parents=True,exist_ok=True);dest.write_bytes(record)
    assert record==dest.read_bytes()
    print("Checked all 250 original article hashes and both ggraph 2.1.0 method entries.")
