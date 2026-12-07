"""Audit the precise eQTLEnrichment software identity, archived release citations and the P153 eQTL Methods passage."""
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

TERM = re.compile(r"eQTLEnrichment|benchmarking pipeline to assess predictive models|18320671",re.I)
CITATION = re.compile(r"10\.1038/s41588-026-02695-8|10\.5281/zenodo\.18320671|EngreitzLab/eQTLEnrichment|Mapping enhancer.gene regulatory interactions from single.cell data",re.I)
POSITIONS = {"P153":[61]}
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
        if inds!=POSITIONS.get(pid,[]) or refs!=(["CR88"] if pid=="P153" else []):
            raise ValueError("Review changed source role "+pid)
        links=[x.get("{http://www.w3.org/1999/xlink}href","") for x in tree.iter("ext-link") if TERM.search(x.get("{http://www.w3.org/1999/xlink}href",""))]
        if links!=(["https://github.com/EngreitzLab/eQTLEnrichment/tree/integrated"] if pid=="P153" else []):raise ValueError("Named code URL changed")
        if hits or refs:
            primary=pid=="P153"
            details[pid]=dict(category="applied" if primary else "unrelated",
                role=("Directly applied the integrated eQTLEnrichment workflow to a published human eQTL benchmark with matched biosamples, comparing interval enrichment and correct-gene recall." if primary else "Other source mention."),
                doi=paper["doi"],pmcid=paper["pmcid"],source_sha256=checks[pid],cited_references=refs,source_urls=links,
                paragraphs=[dict(index=p["paragraph_index"],section=p["section"],sha256=hashlib.sha256(p["text"].encode()).hexdigest()) for p in hits])
    assert len(papers)==250 and details.keys()==POSITIONS.keys()
    result=dict(status="PASS",articles=len(checks),catalog_tool_uses=sum(len(p["tools"]) for p in papers),
                direct_applications=["P153"],xml_corpus_sha256=hashlib.sha256(json.dumps(checks,sort_keys=True).encode()).hexdigest(),
                mentions_or_method_citations=details)
    args.out.write_bytes((json.dumps(result,indent=2)+"\n").encode())


if __name__=="__main__":
    p=argparse.ArgumentParser(description=__doc__);p.add_argument("--xml-cache",type=Path,required=True);p.add_argument("--out",type=Path,required=True)
    main(p.parse_args())
