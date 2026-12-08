"""Check MethylDackel, its former name PileOMeth and its source URL in every fixed-cohort full text."""
import argparse,gzip,hashlib,json,re,sys
from pathlib import Path
import xml.etree.ElementTree as E
base=Path(__file__).resolve().parents[3];sys.path.insert(0,str(base/"tools/literature"))
from collect_omics_review import paragraphs

def check(cache):
    papers=json.loads((base/"docs/literature/omics-2023-2026/papers.json").read_bytes());seen={};found={}
    rx=re.compile("methyl[ _-]?dackel|pile[ _-]?o[ _-]?meth",re.I)
    for p in papers:
        pid=p["paper_id"];blob=gzip.decompress((cache/(p["pmcid"]+".xml.gz")).read_bytes())
        seen[pid]=hashlib.sha256(blob).hexdigest();assert seen[pid]==p["xml_sha256"]
        tree=E.fromstring(blob);hits=[q for q in paragraphs(tree) if rx.search(q["text"])];refs=[s.get("id") for s in tree.findall(".//ref-list/ref") if rx.search(" ".join(s.itertext()))]
        if not(hits or refs):continue
        def kind(q):
            return {19:"extract cytosine calls",20:"regional methylation used by downstream heatmap",44:"linked study workflow"}[q["paragraph_index"]]
        assert pid=="P174"
        found[pid]=dict(doi=p["doi"],pmcid=p["pmcid"],xml_sha256=seen[pid],version_in_article=None,linked_workflow_version="0.5.2",
            passages=[dict(index=q["paragraph_index"],section=q["section"],purpose=kind(q),sha256=hashlib.sha256(q["text"].encode()).hexdigest()) for q in hits],references=refs)
    assert len(seen)==250 and list(found)==["P174"] and len(found["P174"]["passages"])==3
    return dict(status="PASS",articles=len(seen),source_roles=found,xml_corpus_sha256=hashlib.sha256(json.dumps(seen,sort_keys=True).encode()).hexdigest())
if __name__=="__main__":
    p=argparse.ArgumentParser();p.add_argument("--xml-cache",required=True,type=Path);p.add_argument("--out",required=True,type=Path);a=p.parse_args()
    a.out.parent.mkdir(parents=True,exist_ok=True);a.out.write_text(json.dumps(check(a.xml_cache),indent=2)+"\n")
