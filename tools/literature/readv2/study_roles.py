"""Identify direct READv2 applications and method citations in the frozen 250-paper corpus."""
import argparse
import gzip
import hashlib
import json
from pathlib import Path
import re
import sys
import xml.etree.ElementTree as ET

ROOT = Path(__file__).resolve().parents[3]
sys.path.insert(0,str(ROOT/"tools/literature"))
from collect_omics_review import paragraphs

def main(cache,out):
    papers=json.loads((ROOT/"docs/literature/omics-2023-2026/papers.json").read_bytes())
    inventory={}
    roles={}
    for p in papers:
        raw=gzip.decompress((cache/(p["pmcid"]+".xml.gz")).read_bytes())
        h=hashlib.sha256(raw).hexdigest()
        assert h==p["xml_sha256"]
        inventory[p["paper_id"]]=h
        tree=ET.fromstring(raw)
        refs=[r.get("id") for r in tree.findall(".//ref-list/ref")
              if re.search(r"READ\s*v?\.?\s*2\b|10\.1186/s13059-024-03350-3","".join(r.itertext()),re.I)]
        hits=[]
        for v in paragraphs(tree):
            s=v["text"]
            if (re.search(r"\bREAD\s*(?:v(?:ersion)?\.?\s*)?2\b",s)
                or re.search(r"\breadv2\b|\bread\s+v(?:ersion)?\.?\s*2\b",s,re.I)
                or "Relationship Estimation from Ancient DNA" in s
                or (re.search(r"\bREAD\b",s) and re.search(r"kinship|relatedness|related individuals",s,re.I))):
                hits.append(dict(paragraph=v["paragraph_index"],section=v["section"],
                                 sha256=hashlib.sha256(s.encode()).hexdigest()))
        if refs or hits:
            roles[p["paper_id"]]=dict(doi=p["doi"],pmcid=p["pmcid"],source_sha256=h,citations=refs,passages=hits)
    assert len(inventory)==250 and set(roles)=={"P071"} and roles["P071"]["citations"]==["CR66"]
    roles["P071"]["role"]="Computed genome-wide pairwise mismatch and normalized relatedness within three cohorts, used a 50-Mb block jackknife and a 20-Mb first-degree subtype procedure, and selected unrelated genomes for later population analysis. lcMLkin, KIN and ancIBD provided separate confirmation and extension."
    out.parent.mkdir(parents=True,exist_ok=True)
    out.write_text(json.dumps(dict(status="PASS",screened=250,direct=["P071"],
        corpus_sha256=hashlib.sha256(json.dumps(inventory,sort_keys=True).encode()).hexdigest(),
        results=roles),indent=2)+"\n")
if __name__=="__main__":
    p=argparse.ArgumentParser(description=__doc__);p.add_argument("cache",type=Path);p.add_argument("out",type=Path)
    a=p.parse_args();main(a.cache,a.out)
