"""Audit named software use and parent-method references in all 250 frozen full texts."""
import argparse,gzip,hashlib,json,re,sys
from pathlib import Path
import xml.etree.ElementTree as ET
ROOT=Path(__file__).resolve().parents[3]
sys.path.insert(0,str(ROOT/"tools/literature"))
from collect_omics_review import paragraphs
ROLES={"P025":"Inferred ROH on 1240k sites in low- and high-coverage ancient genomes, summarized segment-length classes and interpreted small-population and recent parental relatedness. High-coverage HBD detection was a separate analysis.",
"P071":"Inferred and plotted ROH on 171 individuals with at least 29,000 SNPs, used four genetic-length classes and marked results above 400,000 covered SNPs as high confidence.",
"P078":"Cited the parent study for IBD expectations, marker-density variation and transition modeling. Pairwise ancIBD was the software used for these analyses."}

def audit(cache):
    items=json.loads((ROOT/"docs/literature/omics-2023-2026/papers.json").read_bytes())
    inventory={};results={}
    for item in items:
        raw=gzip.decompress((cache/(item["pmcid"]+".xml.gz")).read_bytes())
        h=hashlib.sha256(raw).hexdigest();assert h==item["xml_sha256"]
        pid=item["paper_id"];inventory[pid]=h;t=ET.fromstring(raw)
        refs=[r.get("id") for r in t.findall(".//ref-list/ref") if re.search(r"hapROH|s41467-021-25289-w|parental relatedness through time","".join(r.itertext()),re.I)]
        hits=[dict(paragraph=p["paragraph_index"],section=p["section"],sha256=hashlib.sha256(p["text"].encode()).hexdigest()) for p in paragraphs(t) if re.search(r"\bhapROH\b",p["text"],re.I)]
        if refs or hits:results[pid]=dict(doi=item["doi"],pmcid=item["pmcid"],source_sha256=h,role=ROLES[pid],citations=refs,passages=hits)
    assert len(inventory)==250 and set(results)==set(ROLES)
    assert [p for p,d in results.items() if d["passages"]]==["P025","P071"]
    return dict(status="PASS",screened=len(inventory),direct=["P025","P071"],method_citation_only=["P078"],corpus_sha256=hashlib.sha256(json.dumps(inventory,sort_keys=True).encode()).hexdigest(),results=results)
if __name__=="__main__":
    p=argparse.ArgumentParser(description=__doc__);p.add_argument("cache",type=Path);p.add_argument("out",type=Path)
    a=p.parse_args();a.out.write_text(json.dumps(audit(a.cache),indent=2)+"\n",encoding="utf8")
