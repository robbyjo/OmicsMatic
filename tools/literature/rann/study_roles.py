"""Audit every frozen XML for the statistical RANN package and bind the P051 methods locator."""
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
    cli=argparse.ArgumentParser(description=__doc__);cli.add_argument("--xml-cache",type=Path,required=True)
    cli.add_argument("--out",type=Path,required=True);a=cli.parse_args()
    sha=lambda b:hashlib.sha256(b).hexdigest()
    docs=json.loads((ROOT/"docs/literature/omics-2023-2026/papers.json").read_bytes())
    rx=re.compile(r"\bRANN\b",re.I);hits={};hashes={}
    for doc in docs:
        pid=doc["paper_id"];raw=gzip.decompress((a.xml_cache/(doc["pmcid"]+".xml.gz")).read_bytes())
        assert sha(raw)==doc["xml_sha256"];hashes[pid]=sha(raw);tree=ET.fromstring(raw)
        if rx.search(" ".join(tree.itertext())):
            body=[dict(section=p["section"],paragraph=p["paragraph_index"],sha256=sha(p["text"].encode())) for p in paragraphs(tree) if rx.search(p["text"])]
            hits[pid]=dict(pmcid=doc["pmcid"],doi=doc["doi"],xml_sha256=sha(raw),primary=body[0],body_matches=body)
    assert len(hashes)==250 and list(hits)==["P051"] and len(hits["P051"]["body_matches"])==1
    q=hits["P051"]["primary"]
    assert q["paragraph"]==127 and q["sha256"]=="80af4122976cea28d7fe096ac068308a6fd8e6db90608889a369b0daeb6e5527"
    output=dict(status="PASS",frozen_papers=250,direct_uses=1,papers=hits,
                ordered_corpus_sha256=sha(json.dumps(hashes,sort_keys=True).encode()),
                reported=dict(package="RANN",version="2.6.2",k=6,
                              dimensions="x and y",metric="Euclidean",maximum_distance_inclusive=250,
                              graph="Undirected igraph, with physical distances retained as weights.",
                              first_order="Neighbor cell counts per focal cell summarized by mean and 95% CI.",
                              composition="Pool the target with its neighbors within hub, exclude unassigned cells, and normalize cell counts to percentages."),
                unresolved=["Exact RANN call and rank/self convention","Tie policy","Rules for collapsing reciprocal edges and deleting loops",
                            "Coordinate transform, core-wise partition and membership of final typed cells"],
                source_scope="The human Visium HD graph is distinct from the stats::dist/igraph analysis separately described for other spatial data.")
    with a.out.open("x") as f:json.dump(output,f,indent=2);f.write("\n")
if __name__=="__main__":main()
