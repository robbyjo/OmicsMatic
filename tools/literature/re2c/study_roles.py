"""Audit RE2C and Lin-Sullivan method names and identifiers against all 250 source-verified full texts."""
import argparse,gzip,hashlib,json,re,sys
from pathlib import Path
from xml.etree import ElementTree as E
ROOT=Path(__file__).resolve().parents[3]
sys.path.insert(0,str(ROOT/"tools/literature"))
from collect_omics_review import paragraphs

def scan(cache):
    rx=re.compile(r"\bRE2C\b|10\.1093/bioinformatics/btx242|\b28881976\b|Lin[\s–−-]+Sullivan|10\.1016/j\.ajhg\.2009\.11\.001|\b20004761\b|meta-analysis of genome-wide association studies with overlapping subjects|increasing the power of meta-analysis of genome-wide association studies to detect heterogeneous effects",re.I)
    papers=json.loads((ROOT/"docs/literature/omics-2023-2026/papers.json").read_bytes())
    hashes={};found={}
    for paper in papers:
        blob=gzip.decompress((cache/(paper["pmcid"]+".xml.gz")).read_bytes())
        digest=hashlib.sha256(blob).hexdigest();assert digest==paper["xml_sha256"]
        pid=paper["paper_id"];hashes[pid]=digest;tree=E.fromstring(blob)
        hits=[q for q in paragraphs(tree) if rx.search(q["text"])]
        refs=[r.get("id") for r in tree.findall(".//ref-list/ref") if rx.search(" ".join(r.itertext()))]
        if hits or refs:
            found[pid]=dict(pmcid=paper["pmcid"],doi=paper["doi"],xml_sha256=digest,
                passages=[dict(index=q["paragraph_index"],section=q["section"],sha256=hashlib.sha256(q["text"].encode()).hexdigest()) for q in hits],method_references=refs)
    assert len(hashes)==250 and set(found)=={"P123","P243"}
    for pid,item in found.items():
        item["role"]="Overlap-adjusted Lin-Sullivan fixed effect in RE2C 1.0.6." if pid=="P123" else "Lin-Sullivan method reference bib21 accompanies a named MAOS sensitivity. The paper names METAL for its separate meta-analysis and gives no evidence of running RE2C."
    return dict(status="PASS",articles=len(hashes),source_roles=found,
                xml_corpus_sha256=hashlib.sha256(json.dumps(hashes,sort_keys=True).encode()).hexdigest(),
                scope="Indexed full-text paragraphs and reference lists. Search terms include the tool name, method DOI and method PMID.")
if __name__=="__main__":
    p=argparse.ArgumentParser();p.add_argument("--xml-cache",type=Path,required=True);p.add_argument("--out",type=Path,required=True);a=p.parse_args()
    a.out.parent.mkdir(parents=True,exist_ok=True);a.out.write_text(json.dumps(scan(a.xml_cache),indent=2)+"\n")
