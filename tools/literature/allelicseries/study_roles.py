"""Audit AllelicSeries/COAST method usage and distinguish ordinary geographic mentions."""
import argparse
import gzip
import hashlib
import json
from pathlib import Path
import re
import sys
import xml.etree.ElementTree as ET

sys.path.insert(0,str(Path(__file__).resolve().parents[1]))
from collect_omics_review import paragraphs

TERM = re.compile(r"(?<!\w)COAST(?:-SS)?(?!\w)|AllelicSeries|coding.variant allelic series test",re.I)
CITATION = re.compile(r"10\.1016/j\.ajhg\.202(?:3\.07\.001|5\.09\.012)|An allelic.series rare.variant association test|A scalable framework for identifying allelic series",re.I)
POSITIONS = {"P002":[20],"P045":[3],"P180":[2],"P204":[2,3,8,10,11,29,31,35,36,37,39,40,41,42,43,44,45,47,48,49,50,51,52,54,55,56,57,58,64],"P229":[3,44]}
ROOT = Path(__file__).resolve().parents[3]


def main(args):
    papers=json.loads((ROOT/"docs/literature/omics-2023-2026/papers.json").read_bytes())
    checks={}
    details={}
    for paper in papers:
        pid=paper["paper_id"]
        data=gzip.decompress((args.xml_cache/(paper["pmcid"]+".xml.gz")).read_bytes())
        checks[pid]=hashlib.sha256(data).hexdigest()
        if checks[pid]!=paper["xml_sha256"]:raise ValueError("Source changed "+pid)
        tree=ET.fromstring(data)
        hits=[p for p in paragraphs(tree) if TERM.search(p["text"])]
        refs=[v.get("id") for v in tree.findall(".//ref-list/ref") if CITATION.search(" ".join(v.itertext()))]
        inds=[p["paragraph_index"] for p in hits]
        if inds!=POSITIONS.get(pid,[]) or refs!=(["bib6"] if pid=="P204" else []):
            raise ValueError("Review changed source role "+pid)
        if hits or refs:
            primary=pid=="P204"
            details[pid]=dict(category="applied" if primary else "unrelated",
                role=("Developed and tested summary-statistic COAST-SS and applied it to UKB, MVP and TOPMed lipid traits. Used individual-level COAST as a comparator." if primary else "Geographical coast in the primary text."),
                doi=paper["doi"],pmcid=paper["pmcid"],source_sha256=checks[pid],cited_references=refs,
                paragraphs=[dict(index=p["paragraph_index"],section=p["section"],sha256=hashlib.sha256(p["text"].encode()).hexdigest()) for p in hits])
    assert len(papers)==250 and details.keys()==POSITIONS.keys()
    result=dict(status="PASS",articles=len(checks),catalog_tool_uses=sum(len(p["tools"]) for p in papers),
                direct_applications=["P204"],xml_corpus_sha256=hashlib.sha256(json.dumps(checks,sort_keys=True).encode()).hexdigest(),
                mentions_or_method_citations=details)
    args.out.write_bytes((json.dumps(result,indent=2)+"\n").encode())


if __name__=="__main__":
    p=argparse.ArgumentParser(description=__doc__);p.add_argument("--xml-cache",type=Path,required=True);p.add_argument("--out",type=Path,required=True)
    main(p.parse_args())
