"""Verify BEAST family attribution in the fixed corpus without extracting P002 analysis settings."""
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

NAME = re.compile(r"(?<![A-Za-z0-9_])BEAST(?:\s*2)?(?![A-Za-z0-9_])",re.I)
ANCHORS = {"P002":39, "P041":87}
DEST = ROOT/"docs/literature/beast2/SOURCE-ROLES.json"


def audit(cache):
    papers=json.loads((ROOT/"docs/literature/omics-2023-2026/papers.json").read_bytes())
    uses={}
    refs={}
    excluded={}
    for paper in papers:
        pid=paper["paper_id"]
        raw=gzip.decompress((cache/(paper["pmcid"]+".xml.gz")).read_bytes())
        checksum=hashlib.sha256(raw).hexdigest()
        if checksum!=paper["xml_sha256"]:
            raise ValueError("Original XML checksum changed at "+pid)
        tree=ET.fromstring(raw)
        passages=[p for p in paragraphs(tree) if NAME.search(p["text"]) or NAME.search(p["section"])]
        cited=[r.get("id") for r in tree.findall(".//ref-list/ref") if NAME.search("".join(r.itertext()))]
        if cited:
            refs[pid]=cited
        if pid=="P172":
            ref=tree.find('.//ref[@id="bib4"]')
            if ref is None or "Taming of the beast" not in "".join(ref.itertext()):
                raise ValueError("Review the nonsoftware title match")
            excluded[pid]={"reference":"bib4","role":"ordinary word in a cited article title"}
        if not passages: continue
        if pid not in ANCHORS: raise ValueError("Review new body use at "+pid)
        anchor,=[p for p in passages if p["paragraph_index"]==ANCHORS[pid]]
        catalog_row,=[r for r in paper["tools"] if r["tool_id"]=="beast2"]
        anchor_hash=hashlib.sha256(anchor["text"].encode()).hexdigest()
        if anchor_hash!=catalog_row["evidence_paragraph_sha256"]:
            raise ValueError("Reviewed evidence anchor changed at "+pid)
        row={"doi":paper["doi"],"pmcid":paper["pmcid"],"xml_sha256":checksum,
             "anchor_index":ANCHORS[pid],"anchor_sha256":anchor_hash}
        if pid=="P002":
            row["role"]="bibliographic method attribution only"
        else:
            if not re.search(r"BEAST\s*\(v?\.?\s*2\.6\.0\)",anchor["text"],re.I):
                raise ValueError("P041's reported release changed")
            row.update(role="reported human mitochondrial phylogenetic inference",reported_release="2.6.0",section=anchor["section"])
        uses[pid]=row
    if len(papers)!=250 or set(uses)!=set(ANCHORS) or refs!={"P002":["CR38","CR106"],"P172":["bib4"]}:
        raise ValueError("Review additional, missing or changed software references")
    return {"articles_checked":len(papers),"reviewed_roles":uses,"bibliographic_name_hits":refs,"excluded_title_matches":excluded}


if __name__=="__main__":
    parser=argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--xml-cache",type=Path,required=True)
    parser.add_argument("--write",action="store_true")
    args=parser.parse_args()
    value=(json.dumps(audit(args.xml_cache),indent=2)+"\n").encode()
    if args.write:
        DEST.parent.mkdir(parents=True,exist_ok=True)
        DEST.write_bytes(value)
    if DEST.read_bytes()!=value: raise SystemExit("Source evidence differs")
    print("PASS: 250 original XML checksums; two reviewed BEAST family roles; one ordinary-word reference excluded.")
