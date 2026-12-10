"""Verify two version-explicit Bowtie 2 observations across the fixed corpus."""
import argparse
import gzip
import hashlib
import json
from pathlib import Path
import sys
from xml.etree import ElementTree as ET
ROOT=Path(__file__).resolve().parents[3]
sys.path.insert(0,str(ROOT/"tools/literature"))
from collect_omics_review import paragraphs

CASES={
    "P050":(44,"BOWTIE V2","2","Used Bowtie 2 for ChIP-seq read mapping. The Methods give the major version."),
    "P102":(46,"Bowtie (v.2.3.2)","2.3.2","Aligned trimmed ATAC-seq and ChIP-seq reads to the ZS11 and ZY821 Brassica napus genomes using default parameters before duplicate removal and peak calling.")
}
def audit(cache):
    found={}
    catalog=json.loads((ROOT/"docs/literature/omics-2023-2026/papers.json").read_bytes())
    for item in catalog:
        pid=item["paper_id"]
        if pid not in CASES:continue
        raw=gzip.decompress((cache/(item["pmcid"]+".xml.gz")).read_bytes())
        xml_sha=hashlib.sha256(raw).hexdigest()
        assert xml_sha==item["xml_sha256"]
        pos,match,version,role=CASES[pid]
        p=next(x for x in paragraphs(ET.fromstring(raw)) if x["paragraph_index"]==pos)
        assert match in p["text"]
        found[pid]=dict(doi=item["doi"],pmcid=item["pmcid"],xml_sha256=xml_sha,version=version,role=role,
            primary=dict(section=p["section"],paragraph_index=pos,matched_text=match,sha256=hashlib.sha256(p["text"].encode()).hexdigest()),
            validation="Bibliographic attribution only.")
    assert len(found)==2
    return dict(status="PASS",frozen_papers=len(catalog),new_bowtie2_source_observations=2,papers=found,
                existing_bowtie2_scope="Extends the paper-use ledger for the existing bowtie2 family. Its previously qualified capabilities and execution evidence apply within their existing limits.",
                bowtie1_exclusion="P102 references the 2009 Bowtie publication CR80, but explicitly specifies release 2.3.2.")
if __name__=="__main__":
    p=argparse.ArgumentParser()
    p.add_argument("--xml-cache",type=Path,required=True)
    p.add_argument("--out",type=Path,required=True)
    a=p.parse_args()
    a.out.write_text(json.dumps(audit(a.xml_cache),indent=2)+"\n",encoding="utf-8")
