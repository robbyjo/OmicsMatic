"""Audit Seaborn methods and original-paper citations throughout the fixed paper corpus."""
import argparse,gzip,hashlib,json,re,sys
from pathlib import Path
import xml.etree.ElementTree as ET
BASE=Path(__file__).resolve().parents[3]
sys.path.insert(0,str(BASE/"tools/literature"))
from collect_omics_review import paragraphs
ROLES={
 "P009":"Direct methods and deposited regplot and figure-level KDE calls; v0.12.2.",
 "P014":"Methods identify Seaborn for principal component scatters and clustering heatmaps. No release or plotting code specified.",
 "P072":"Joint Seaborn 0.11.2 and Matplotlib 3.5.1 QQ/forest attribution. Deposited notebooks also invoke relplot for principal component plots.",
 "P157":"Version 0.11.1 listed; publication-tagged source establishes use of heatmaps, KDE ridgelines and additional exploratory plots.",
 "P174":"Seaborn clustermap for clustering methylation of the selected 598 DMRs; no version provided.",
 "P250":"Seaborn 0.12.2 in analysis software inventory. No first-party plotting call found in the publication archive."}
def run(cache):
    papers=json.loads((BASE/"docs/literature/omics-2023-2026/papers.json").read_bytes())
    roles={};hs={}
    for paper in papers:
        pid=paper["paper_id"];raw=gzip.decompress((cache/(paper["pmcid"]+".xml.gz")).read_bytes())
        hs[pid]=hashlib.sha256(raw).hexdigest();assert hs[pid]==paper["xml_sha256"]
        root=ET.fromstring(raw);hits=[x for x in paragraphs(root) if re.search(r"\bseaborn\b",x["text"],re.I)]
        cites=[x.get("id") for x in root.findall(".//ref-list/ref") if re.search(r"joss\.03021|seaborn: statistical data visualization"," ".join(x.itertext()),re.I)]
        if hits or cites:
            roles[pid]=dict(role=ROLES[pid],doi=paper["doi"],pmcid=paper["pmcid"],references=cites,
              passages=[dict(index=x["paragraph_index"],section=x["section"],sha256=hashlib.sha256(x["text"].encode()).hexdigest()) for x in hits])
    assert len(hs)==250 and set(roles)==set(ROLES)
    return dict(status="PASS",articles=250,source_roles=roles,xml_corpus_sha256=hashlib.sha256(json.dumps(hs,sort_keys=True).encode()).hexdigest())
if __name__=="__main__":
    p=argparse.ArgumentParser();p.add_argument("--xml-cache",type=Path,required=True);p.add_argument("--out",type=Path,required=True)
    a=p.parse_args();a.out.parent.mkdir(exist_ok=True,parents=True);a.out.write_text(json.dumps(run(a.xml_cache),indent=2)+"\n")
