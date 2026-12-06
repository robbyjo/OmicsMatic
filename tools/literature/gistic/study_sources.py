"""Audit applied GISTIC roles, source paragraphs and original citations in the frozen 250 papers."""
import argparse
import gzip
import hashlib
import json
from pathlib import Path
import re
import subprocess
import sys
from xml.etree import ElementTree as ET

sys.path.insert(0,str(Path(__file__).resolve().parents[1]))
from collect_omics_review import paragraphs
from fgbio_catalog import META,ROOT

BASE="96c5aef41317baaac76f56d772d39b0a4fd3a0a0"
NAME=re.compile(r"\bGISTIC(?:2(?:\.0)?)?\b|genomic identification of significant targets|10\.1186/gb-2011-12-4-r41|10\.1073/pnas\.0710052104",re.I)
ROLES={
    "P042":("2.0.23",[42],"Identify recurrent amplified and deleted regions across the breast tumor cohort after Sequenza segmentation.",
            "Figure 3a, bottom, reports the recurrent CNV landscape. Author scripts also process GISTIC actual changes and thresholded amplitudes for different displays and subgroup analyses."),
    "P089":("2.0",[4,32],"Identify significant focal gains and losses following exonic CNVkit segmentation of paired follicular and double-hit lymphoma tumors.",
            "Figure 3a and b show the follicular and double-hit tumor groups, respectively. Source data provide separate genomic score tracks and annotation rows.") }


def audit(cache):
    corpus=json.loads(subprocess.check_output(["git","cat-file","blob",BASE+":"+META[0]],cwd=ROOT))
    roles={};ref_only={}
    for p in corpus:
        raw=gzip.decompress((cache/(p["pmcid"]+".xml.gz")).read_bytes())
        assert hashlib.sha256(raw).hexdigest()==p["xml_sha256"]
        xml=ET.fromstring(raw);pid=p["paper_id"]
        hits=[v for v in paragraphs(xml) if NAME.search(v["text"])]
        refs=[r.get("id") for r in xml.findall(".//ref-list/ref") if NAME.search("".join(r.itertext()))]
        if not hits:
            if refs:ref_only[pid]=refs
            continue
        version,indices,role,use=ROLES[pid]
        assert [v["paragraph_index"] for v in hits]==indices
        existing=[a for a in p["tools"] if "gistic" in a["tool_id"].lower()]
        assert len(existing)==1
        result=[{"index":v["paragraph_index"],"section":v["section"],"sha256":hashlib.sha256(v["text"].encode()).hexdigest()} for v in hits]
        assert existing[0]["evidence_paragraph_sha256"] in [v["sha256"] for v in result]
        roles[pid]={"paper_doi":p["doi"],"pmcid":p["pmcid"],"xml_sha256":p["xml_sha256"],"version_reported":version,
                    "analysis_role":role,"use_summary":use,"paragraphs":result,"citation_ids":refs,
                    "primary":{"section":existing[0]["evidence_section"],"locator":existing[0]["evidence_locator"]}}
    assert len(corpus)==250 and set(roles)==set(ROLES)
    return {"source_catalog":BASE,"articles_checked":len(corpus),"distinct_paper_tool_uses":len(roles),
            "body_and_reference_search":NAME.pattern,"roles":roles,"reference_only_articles":ref_only}


if __name__=="__main__":
    p=argparse.ArgumentParser(description=__doc__);p.add_argument("--xml-cache",type=Path,required=True)
    p.add_argument("--apply",action="store_true");a=p.parse_args()
    dst=ROOT/"docs/literature/gistic/SOURCE-ROLES.json"
    contents=(json.dumps(audit(a.xml_cache),indent=2,ensure_ascii=False)+"\n").encode()
    if a.apply and not dst.exists():
        dst.parent.mkdir(exist_ok=True,parents=True);dst.write_bytes(contents)
    if dst.read_bytes()!=contents: raise RuntimeError("The saved source-role evidence differs from the fixed article corpus.")
    print("Checked all 250 archived full texts.")
