"""Verify direct human male-X ANGSD applications and method citations across 250 article XMLs."""
import argparse,gzip,hashlib,json,re,sys
from pathlib import Path
import xml.etree.ElementTree as ET
ROOT=Path(__file__).resolve().parents[3]
sys.path.insert(0,str(ROOT/"tools/literature"))
from collect_omics_review import paragraphs
ROLES={"P002":"Estimated human nuclear contamination from the X chromosome of four male individuals using ANGSD 0.935 in nf-core/eager 2.3.4.","P071":"Estimated human male-X contamination and checked it independently with HapCon. Mitochondrial and damage-restricted analyses are separate."}
def audit(cache):
    inventory={};results={}
    for paper in json.loads((ROOT/"docs/literature/omics-2023-2026/papers.json").read_bytes()):
        raw=gzip.decompress((cache/(paper["pmcid"]+".xml.gz")).read_bytes());h=hashlib.sha256(raw).hexdigest();assert h==paper["xml_sha256"]
        pid=paper["paper_id"];inventory[pid]=h;tree=ET.fromstring(raw)
        refs=[r.get("id") for r in tree.findall(".//ref-list/ref") if re.search("ANGSD|s12859-014-0356-4"," ".join(r.itertext()),re.I)]
        matches=[dict(paragraph=p["paragraph_index"],section=p["section"],sha256=hashlib.sha256(p["text"].encode()).hexdigest()) for p in paragraphs(tree) if re.search(r"(?<![A-Za-z])ANGSD(?=[^A-Za-z]|$)",p["text"],re.I)]
        if refs or matches:results[pid]=dict(pmcid=paper["pmcid"],doi=paper["doi"],source_sha256=h,passages=matches,citations=refs,role=ROLES[pid])
    assert len(inventory)==250 and set(results)==set(ROLES) and all(len(r["passages"])==1 for r in results.values())
    return dict(status="PASS",screened=250,direct=sorted(results),corpus_sha256=hashlib.sha256(json.dumps(inventory,sort_keys=True).encode()).hexdigest(),results=results)
if __name__=="__main__":
    p=argparse.ArgumentParser(description=__doc__);p.add_argument("cache",type=Path);p.add_argument("out",type=Path)
    a=p.parse_args();a.out.parent.mkdir(exist_ok=True,parents=True);a.out.write_text(json.dumps(audit(a.cache),indent=2)+"\n",encoding="utf8")
