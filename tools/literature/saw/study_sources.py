"""Audit all checksum-pinned article bodies for SAW and distinguish ordinary-language uses."""
import argparse
from collections import Counter
import gzip
import hashlib
import json
from pathlib import Path
import re
import sys
from xml.etree import ElementTree as ET

ROOT=Path(__file__).resolve().parents[3]
sys.path.insert(0,str(ROOT/"tools/literature"))
from collect_omics_review import paragraphs


def audit(cache):
    papers=json.loads((ROOT/"docs/literature/omics-2023-2026/papers.json").read_text())
    pattern=re.compile(r"(?<![A-Za-z])SAW(?![A-Za-z])|Stereo[- ]seq (?:Analysis |data analysis )?Workflow",re.I)
    used={};other=Counter();refs={}
    for p in papers:
        data=gzip.decompress((cache/(p["pmcid"]+".xml.gz")).read_bytes())
        digest=hashlib.sha256(data).hexdigest()
        assert digest==p["xml_sha256"]
        doc=ET.fromstring(data)
        for block in paragraphs(doc):
            text=block["text"]
            for token in pattern.finditer(text):
                if token.group()=="saw":
                    other[p["paper_id"]]+=1
                    continue
                assert p["paper_id"] in ("P094","P117") and "Stereo-seq" in text
                used[p["paper_id"]]=dict(doi=p["doi"],pmcid=p["pmcid"],xml_sha256=digest,
                    paragraph_index=block["paragraph_index"],section=block["section"],
                    paragraph_sha256=hashlib.sha256(text.encode()).hexdigest())
        for ref in doc.findall(".//ref-list/ref"):
            title=" ".join(ref.itertext())
            if "10.46471/gigabyte.111" in title:
                refs[p["paper_id"]]=ref.get("id")
    assert len(papers)==250 and set(used)==set(refs)=={"P094","P117"}
    used["P094"].update(version_reported=None,role="Read mapping, molecule counting and cell segmentation of human craniofacial Stereo-seq sections.",
        raw_reads="EGA EGAS50000002001, access on request",code_archive="10.5281/zenodo.21825224",
        public_matrix_record="10.5061/dryad.7m0cfxq8t",public_processed_source="Authors' CELLxGENE StereoSeq atlas")
    used["P117"].update(version_reported="7.0.0",role="Sequence processing against GRCh38 to produce tissue expression and adjusted cell expression.",
        downstream="The study read tissue GEF at bin size 40 and adjusted cell GEF with Stereopy.",raw_reads="Controlled EGA DAC EGAC00001003383",
        original_output_accessions=["GSM8874476","GSM8874477","GSM8874478"],code_archive="10.5281/zenodo.20258071")
    return dict(articles_checked=len(papers),applied=used,bibliography=refs,ordinary_language_mentions=dict(other))


if __name__=="__main__":
    ap=argparse.ArgumentParser(description=__doc__);ap.add_argument("--xml-cache",type=Path,required=True)
    ap.add_argument("--write",action="store_true");a=ap.parse_args()
    dest=ROOT/"docs/literature/saw/PAPERS-SOURCE-ROLES.json"
    output=(json.dumps(audit(a.xml_cache),indent=2)+"\n").encode()
    if a.write:
        dest.parent.mkdir(exist_ok=True,parents=True);dest.write_bytes(output)
    assert dest.read_bytes()==output
