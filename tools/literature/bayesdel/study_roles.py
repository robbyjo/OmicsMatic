"""Verify BayesDel name and original-method citations throughout the fixed corpus."""
import argparse,gzip,hashlib,json,re,sys
from pathlib import Path
import xml.etree.ElementTree as E
BASE=Path(__file__).resolve().parents[3]
sys.path.insert(0,str(BASE/"tools/literature"))
from collect_omics_review import paragraphs
def audit(cache):
    papers=json.loads((BASE/"docs/literature/omics-2023-2026/papers.json").read_bytes());hs={};roles={}
    for p in papers:
        pid=p["paper_id"];blob=gzip.decompress((cache/(p["pmcid"]+".xml.gz")).read_bytes());hs[pid]=hashlib.sha256(blob).hexdigest();assert hs[pid]==p["xml_sha256"]
        r=E.fromstring(blob);hits=[v for v in paragraphs(r) if re.search(r"(?<![A-Za-z])Bayes[\s_-]?Del(?![A-Za-z])",v["text"],re.I)]
        refs=[s.get("id") for s in r.findall(".//ref-list/ref") if re.search(r"humu\.23158|PERCH:.{0,8}unified framework for disease gene prioritization"," ".join(s.itertext()),re.I)]
        if not(hits or refs):continue
        desc={"P103":"Downloaded comparator scores from dbNSFP v4.7 for original performance analyses. The ancestry-bias discussion also cites a separate independent assessment.",
              "P174":"Retrieved missense scores from dbNSFP. Table S2 applies the Pejaver evidence cutoffs and Table S5 supplies both BayesDel score flavors."}
        assert pid in desc
        roles[pid]=dict(doi=p["doi"],pmcid=p["pmcid"],role=desc[pid],references=refs,passages=[dict(index=v["paragraph_index"],section=v["section"],sha256=hashlib.sha256(v["text"].encode()).hexdigest()) for v in hits])
    assert len(hs)==250 and set(roles)=={"P103","P174"}
    return dict(status="PASS",articles=250,source_roles=roles,xml_corpus_sha256=hashlib.sha256(json.dumps(hs,sort_keys=True).encode()).hexdigest())
if __name__=="__main__":
    p=argparse.ArgumentParser();p.add_argument("--xml-cache",type=Path,required=True);p.add_argument("--out",type=Path,required=True);a=p.parse_args()
    a.out.parent.mkdir(exist_ok=True,parents=True);a.out.write_text(json.dumps(audit(a.xml_cache),indent=2)+"\n")
