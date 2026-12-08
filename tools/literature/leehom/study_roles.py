"""Audit named software use and parent-method references in all 250 frozen full texts."""
import argparse,gzip,hashlib,json,re,sys
from pathlib import Path
import xml.etree.ElementTree as ET
ROOT=Path(__file__).resolve().parents[3]
sys.path.insert(0,str(ROOT/"tools/literature"))
from collect_omics_review import paragraphs
ROLES={"P025":"Removed adapters and merged forward and reverse reads with leeHom v1.1.5 before assigning libraries by index and mapping. Supplementary tables S1.2 through S1.5 report sequenced fragments, merged sequences and 30-bp survivors.",
"P071":"Trimmed adapters and merged paired-end reads, reported at least 11 bp of overlap, and retained merged sequences at least 30 bp long before mapping. Deposited BAM program records identify the actual historical revision and library parameters."}

def audit(cache):
    items=json.loads((ROOT/"docs/literature/omics-2023-2026/papers.json").read_bytes())
    inventory={};results={}
    for item in items:
        raw=gzip.decompress((cache/(item["pmcid"]+".xml.gz")).read_bytes())
        h=hashlib.sha256(raw).hexdigest();assert h==item["xml_sha256"]
        pid=item["paper_id"];inventory[pid]=h;t=ET.fromstring(raw)
        refs=[r.get("id") for r in t.findall(".//ref-list/ref") if re.search(r"leeHom|10\.1093/nar/gku699|adaptor trimming and merging for Illumina","".join(r.itertext()),re.I)]
        hits=[dict(paragraph=p["paragraph_index"],section=p["section"],sha256=hashlib.sha256(p["text"].encode()).hexdigest()) for p in paragraphs(t) if re.search(r"\blee\s*hom(?=[^A-Za-z]|$)",p["text"],re.I)]
        if refs or hits:results[pid]=dict(doi=item["doi"],pmcid=item["pmcid"],source_sha256=h,role=ROLES[pid],citations=refs,passages=hits)
    assert len(inventory)==250 and set(results)==set(ROLES)
    assert [p for p,d in results.items() if d["passages"]]==["P025","P071"]
    return dict(status="PASS",screened=len(inventory),direct=["P025","P071"],method_citation_only=[],corpus_sha256=hashlib.sha256(json.dumps(inventory,sort_keys=True).encode()).hexdigest(),results=results)
if __name__=="__main__":
    p=argparse.ArgumentParser(description=__doc__);p.add_argument("cache",type=Path);p.add_argument("out",type=Path)
    a=p.parse_args();a.out.parent.mkdir(parents=True,exist_ok=True);a.out.write_text(json.dumps(audit(a.cache),indent=2)+"\n",encoding="utf8")
