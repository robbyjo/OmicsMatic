"""Find direct SUPPA and SUPPA2 mentions and corresponding method citations in the fixed 250-paper catalog."""
import argparse
import gzip
import hashlib
import json
from pathlib import Path
import re
import sys
import xml.etree.ElementTree as ET

ROOT = Path(__file__).resolve().parents[3]
sys.path.insert(0, str(ROOT / "tools/literature"))
from collect_omics_review import paragraphs

NAME = re.compile(r"\bSUPPA(?:2)?\b", re.I)
CITATION = re.compile(r"\bSUPPA(?:2)?\b|s13059-018-1417-1|051557\.115", re.I)


def main(args):
    catalog = json.loads((ROOT/"docs/literature/omics-2023-2026/papers.json").read_bytes())
    checked = {}
    reviewed = {}
    for paper in catalog:
        pid = paper["paper_id"]
        xml = gzip.decompress((args.xml_cache/(paper["pmcid"]+".xml.gz")).read_bytes())
        digest = hashlib.sha256(xml).hexdigest()
        if digest != paper["xml_sha256"]:
            raise ValueError("Changed paper: "+pid)
        checked[pid] = digest
        article = ET.fromstring(xml)
        passages = [row for row in paragraphs(article) if NAME.search(row["text"])]
        citations = [ref.get("id") for ref in article.findall(".//ref-list/ref") if CITATION.search(" ".join(ref.itertext()))]
        if not passages and not citations:
            continue
        if pid!="P201" or [r["paragraph_index"] for r in passages]!=[8,9,21,45] or citations!=["bib39"]:
            raise ValueError("Source requires a fresh role review: "+pid)
        reviewed[pid] = dict(role="Applied SUPPA2 to enumerate annotated local splice events and calculate sample PSI from transcript TPM. Population contrasts used separate fractional regression.",
            doi=paper["doi"],pmcid=paper["pmcid"],source_sha256=digest,references=citations,
            passages=[dict(index=r["paragraph_index"],section=r["section"],sha256=hashlib.sha256(r["text"].encode()).hexdigest()) for r in passages])
    if len(checked)!=250 or set(reviewed)!={"P201"}:
        raise ValueError("Fixed paper set changed")
    receipt=dict(status="PASS",articles=len(checked),catalog_tool_uses=sum(len(p["tools"]) for p in catalog),
                 direct_applications=list(reviewed),xml_corpus_sha256=hashlib.sha256(json.dumps(checked,sort_keys=True).encode()).hexdigest(),source_roles=reviewed)
    args.out.parent.mkdir(parents=True,exist_ok=True)
    args.out.write_text(json.dumps(receipt,indent=2)+"\n",encoding="utf8")


if __name__=="__main__":
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument("--xml-cache",type=Path,required=True)
    p.add_argument("--out",type=Path,required=True)
    main(p.parse_args())
