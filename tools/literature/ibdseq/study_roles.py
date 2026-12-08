"""Classify IBDseq mentions and original-method citations in the frozen 250 full texts."""
import argparse,gzip,hashlib,json,re,sys
from pathlib import Path
import xml.etree.ElementTree as ET

ROOT=Path(__file__).resolve().parents[3]
sys.path.insert(0,str(ROOT/"tools/literature"))
from collect_omics_review import paragraphs

def main(cache,out):
    papers=json.loads((ROOT/"docs/literature/omics-2023-2026/papers.json").read_bytes())
    hashes={};roles={}
    for p in papers:
        raw=gzip.decompress((cache/(p["pmcid"]+".xml.gz")).read_bytes())
        h=hashlib.sha256(raw).hexdigest();assert h==p["xml_sha256"];pid=p["paper_id"];hashes[pid]=h
        tree=ET.fromstring(raw)
        direct=[v for v in paragraphs(tree) if re.search(r"\bIBDseq\b",v["text"],re.I)]
        cites=[x.get("id") for x in tree.findall(".//ref-list/ref") if re.search(r"10\.1016/j\.ajhg\.2013\.09\.014|detecting identity by descent and estimating genotype error rates in sequence data"," ".join(x.itertext()),re.I)]
        if not direct and not cites:continue
        if pid=="P041":
            assert cites==["CR76"] and not direct
            attributed=[x for x in tree.iter("p") if any(e.get("rid")=="CR76" for e in x.iter("xref"))]
            assert any("RefinedIBD" in "".join(x.itertext()) for x in attributed)
            role="Bibliographic citation accompanies RefinedIBD v.102; no explicit IBDseq application."
        else:
            assert pid=="P078" and len(direct)==1 and cites==["CR24"]
            role="Direct empirical benchmark of unphased IBDseq on imputed downsampled ancient human genomes, with a transversion sensitivity analysis."
        roles[pid]=dict(doi=p["doi"],pmcid=p["pmcid"],xml_sha256=h,role=role,citations=cites,
                        passages=[dict(paragraph=v["paragraph_index"],section=v["section"],sha256=hashlib.sha256(v["text"].encode()).hexdigest()) for v in direct])
    assert len(hashes)==250 and set(roles)=={"P041","P078"}
    out.parent.mkdir(parents=True,exist_ok=True)
    out.write_text(json.dumps(dict(status="PASS",screened=250,corpus_sha256=hashlib.sha256(json.dumps(hashes,sort_keys=True).encode()).hexdigest(),applications=["P078"],source_roles=roles),indent=2)+"\n")
if __name__=="__main__":
    p=argparse.ArgumentParser(description=__doc__);p.add_argument("--xml-cache",type=Path,required=True);p.add_argument("--out",type=Path,required=True)
    a=p.parse_args();main(a.xml_cache,a.out)
