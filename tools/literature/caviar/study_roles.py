"""Locate direct CAVIAR, eCAVIAR and original-method citations in the fixed paper collection."""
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

ROLES = {"P104": "Standalone single-trait CAVIAR on human brain cis-eQTLs.",
         "P181": "An eCAVIAR-style calculation using SuSiE-derived PIPs.",
         "P183": "Original eCAVIAR colocalization for different RNA traits."}
REFERENCE = re.compile(r"CAVIAR|10\.1534/genetics\.114\.167908|Identifying causal variants at loci with multiple signals", re.I)


def main(args):
    papers = json.loads((ROOT/"docs/literature/omics-2023-2026/papers.json").read_bytes())
    checked, roles = {}, {}
    for paper in papers:
        raw = gzip.decompress((args.xml_cache/(paper["pmcid"]+".xml.gz")).read_bytes())
        digest = hashlib.sha256(raw).hexdigest()
        assert digest == paper["xml_sha256"]
        pid = paper["paper_id"]
        checked[pid] = digest
        article = ET.fromstring(raw)
        named = [r for r in paragraphs(article) if "caviar" in r["text"].lower()]
        refs = [r.get("id") for r in article.findall(".//ref-list/ref") if REFERENCE.search(" ".join(r.itertext()))]
        if named or refs:
            roles[pid] = dict(doi=paper["doi"], article_sha256=digest, source_role=ROLES[pid],
                method_references=refs, paragraphs=[dict(index=r["paragraph_index"], section=r["section"],
                    sha256=hashlib.sha256(r["text"].encode()).hexdigest()) for r in named])
    assert len(checked)==250 and roles.keys()==ROLES.keys()
    result = dict(status="PASS", articles=250, catalog_tool_uses=sum(len(p["tools"]) for p in papers),
        xml_corpus_sha256=hashlib.sha256(json.dumps(checked,sort_keys=True).encode()).hexdigest(),
        direct_applications=["P104"], source_roles=roles)
    args.out.parent.mkdir(parents=True,exist_ok=True)
    args.out.write_text(json.dumps(result,indent=2)+"\n",encoding="utf8")


if __name__ == "__main__":
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("--xml-cache", required=True, type=Path)
    p.add_argument("--out", required=True, type=Path)
    main(p.parse_args())
