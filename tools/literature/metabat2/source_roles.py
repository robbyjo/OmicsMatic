"""Audit MetaBAT2 and its depth utility in the fixed collection, including original MetaBAT and MetaBAT2 citations."""
from argparse import ArgumentParser
import gzip
from hashlib import sha256
import json
from pathlib import Path
import re
import sys
import xml.etree.ElementTree as ET

ROOT=Path(__file__).resolve().parents[3]
sys.path.insert(0,str(ROOT/"tools/literature"))
from collect_omics_review import paragraphs

NAME=re.compile(r"\bmeta[\s_-]*bat(?:\b|2)|jgi_summarize_bam_contig_depths|berkeleylab/metabat",re.I)
METHOD=re.compile(r"meta[\s_-]*bat|10\.7717/peerj\.(?:7359|1165)",re.I)
LOCATIONS={"P037":([34],"CR36"),"P054":([78],"CR130")}
DETAIL={"P037":"Used the 2.12.1 binner alongside MaxBin2 before per-participant DAS Tool merging. The paper names kallisto for quantification and leaves binner settings unspecified.",
        "P054":"Used the 2.12.1 jgi_summarize_bam_contig_depths utility on sorted alignments before binning at a 1,500 bp minimum contig and 100,000 bp minimum bin size. Up to ten related samples were selected for multisample binning."}


def audit(cache):
    papers=json.loads((ROOT/"docs/literature/omics-2023-2026/papers.json").read_bytes())
    checks={}
    applied={}
    for paper in papers:
        pid=paper["paper_id"]
        raw=gzip.decompress((cache/(paper["pmcid"]+".xml.gz")).read_bytes())
        checks[pid]=sha256(raw).hexdigest()
        if checks[pid]!=paper["xml_sha256"]:raise ValueError("Source article differs: "+pid)
        doc=ET.fromstring(raw)
        refs=[r.get("id") for r in doc.findall(".//ref-list/ref") if METHOD.search(" ".join(r.itertext()))]
        if pid=="P002":
            if refs:raise ValueError("Source bibliography needs review")
            continue
        matches=[r for r in paragraphs(doc) if NAME.search(r["text"])]
        urls=[v for el in doc.iter() if el.tag in {"ext-link","uri"} for v in el.attrib.values() if "berkeleylab/metabat" in v.lower()]
        if not (matches or refs or urls):continue
        if pid not in LOCATIONS:raise ValueError("Additional source role requires review: "+pid)
        positions,cite=LOCATIONS[pid]
        assert [r["paragraph_index"] for r in matches]==positions and refs==[cite]
        assert "2.12.1" in matches[0]["text"]
        evidence=[dict(paragraph_index=r["paragraph_index"],section=r["section"],paragraph_sha256=sha256(r["text"].encode()).hexdigest()) for r in matches]
        applied[pid]=dict(pmcid=paper["pmcid"],doi=paper["doi"],xml_sha256=checks[pid],role="applied",reported_version="2.12.1",
                          original_method_reference=cite,matched_text="MetaBAT2",evidence=evidence,interpretation=DETAIL[pid])
    applied["P054"]["pinned_author_example"]=dict(
        commit="957591d4104462ec6e52ab58d85a69798057e582",file="scripts/mag_recovery.md",
        scope="Author command example, complementing the reported Methods.",
        percent_identity=97,threads=10,min_contig=1500,min_bin=100000,save_membership=True,
        source_url="https://github.com/cmc-aau/mfd_sr_mags/blob/957591d4104462ec6e52ab58d85a69798057e582/scripts/mag_recovery.md")
    if len(checks)!=250 or set(applied)!=set(LOCATIONS):raise ValueError("Fixed corpus differs")
    return dict(status="PASS",articles_checked=250,xml_corpus_sha256=sha256(json.dumps(checks,sort_keys=True).encode()).hexdigest(),
                original_method_doi="10.7717/peerj.7359",applied=applied,additional_citation_only={},new_tool_observations=0)


if __name__=="__main__":
    p=ArgumentParser(description=__doc__);p.add_argument("--xml-cache",type=Path,required=True);p.add_argument("--write",action="store_true");a=p.parse_args()
    result=(json.dumps(audit(a.xml_cache),indent=2)+"\n").encode()
    out=ROOT/"docs/literature/metabat2/SOURCE-ROLES.json"
    if a.write:out.parent.mkdir(exist_ok=True,parents=True);out.write_bytes(result)
    if out.read_bytes()!=result:raise SystemExit("Source role receipt differs")
