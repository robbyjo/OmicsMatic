"""Audit MEGAHIT names, release links and original-method citations in the fixed collection."""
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

NAME=re.compile(r"\bmega[\s_-]*hit(?=\b|\d)|voutcn/megahit",re.I)
METHOD=re.compile(r"mega[\s_-]*hit|10\.1093/bioinformatics/btv033|10\.1016/j\.ymeth\.2016\.02\.020",re.I)
LOCATIONS={"P037":([34],"CR33","1.1.4"),"P054":([77],"CR125","1.2.9")}
DETAIL={"P037":"The authors coassembled 118 within-participant read sets, seven or eight samples each. Their release label is 1.1.4. Its official tagged release asset prints 1.1.3. The article does not identify the original executable or its digest.",
        "P054":"The authors reported MEGAHIT 1.2.9 shallow-read assembly, with k values 27,43,71,99,127 and minimum contig length 1,000 bp. Assemblies of at least 1 Mb advanced to genome recovery (10,042)."}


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
        urls=[v for el in doc.iter() if el.tag in {"ext-link","uri"} for v in el.attrib.values() if "voutcn/megahit" in v.lower()]
        if not (matches or refs or urls):continue
        if pid not in LOCATIONS:raise ValueError("Additional source role requires review: "+pid)
        positions,cite,version=LOCATIONS[pid]
        assert [r["paragraph_index"] for r in matches]==positions and refs==[cite]
        assert version in matches[0]["text"]
        evidence=[dict(paragraph_index=r["paragraph_index"],section=r["section"],paragraph_sha256=sha256(r["text"].encode()).hexdigest()) for r in matches]
        applied[pid]=dict(pmcid=paper["pmcid"],doi=paper["doi"],xml_sha256=checks[pid],role="applied",reported_version=version,
                          original_method_reference=cite,matched_text="MegaHit",evidence=evidence,interpretation=DETAIL[pid])
    applied["P054"]["pinned_author_example"]=dict(
        commit="957591d4104462ec6e52ab58d85a69798057e582",file="scripts/mag_recovery.md",
        scope="Author command example, complementing the reported Methods.",
        threads=10,memory_fraction=0.7,k_list=[27,43,71,99,127],min_contig_len=1000,paired=True,
        source_url="https://github.com/cmc-aau/mfd_sr_mags/blob/957591d4104462ec6e52ab58d85a69798057e582/scripts/mag_recovery.md")
    if len(checks)!=250 or set(applied)!=set(LOCATIONS):raise ValueError("Fixed corpus differs")
    return dict(status="PASS",articles_checked=250,xml_corpus_sha256=sha256(json.dumps(checks,sort_keys=True).encode()).hexdigest(),
                original_method_dois=["10.1093/bioinformatics/btv033","10.1016/j.ymeth.2016.02.020"],applied=applied,additional_citation_only={},new_tool_observations=0)


if __name__=="__main__":
    p=ArgumentParser(description=__doc__);p.add_argument("--xml-cache",type=Path,required=True);p.add_argument("--write",action="store_true");a=p.parse_args()
    result=(json.dumps(audit(a.xml_cache),indent=2)+"\n").encode()
    out=ROOT/"docs/literature/megahit/SOURCE-ROLES.json"
    if a.write:out.parent.mkdir(exist_ok=True,parents=True);out.write_bytes(result)
    if out.read_bytes()!=result:raise SystemExit("Source role receipt differs")
