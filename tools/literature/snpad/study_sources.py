"""Audit exact snpAD names in the fixed primary papers and their bibliographies."""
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

NAME = re.compile(r"(?<![a-zA-Z])snpAD(?![a-zA-Z])", re.I)
ROLES = {
    "P025": "Separate per-chromosome error and genotype-frequency estimation and diploid genotype calling for the two high-coverage genomes. Used genotypes in population analyses.",
    "P045": "Per-chromosome diploid genotype calling for six new high-coverage genomes and comparative ancient genomes. Downstream filters applied 35-base mappability, depth and quality.",
}


def audit(cache):
    paper_list = ROOT / "docs/literature/omics-2023-2026/papers.json"
    papers = json.loads(paper_list.read_bytes())
    applied, references = {}, {}
    for paper in papers:
        ident = paper["paper_id"]
        raw = gzip.decompress((cache / (paper["pmcid"] + ".xml.gz")).read_bytes())
        assert hashlib.sha256(raw).hexdigest() == paper["xml_sha256"]
        tree = ET.fromstring(raw)
        hits = [p for p in paragraphs(tree) if NAME.search(p["text"])]
        refs = [r.get("id") for r in tree.findall(".//ref-list/ref") if NAME.search(" ".join(r.itertext()))]
        if refs:
            references[ident] = refs
        if hits:
            applied[ident] = dict(pmcid=paper["pmcid"], doi=paper["doi"], xml_sha256=paper["xml_sha256"],
                reported_version="0.3.11" if ident == "P025" else None, role=ROLES[ident],
                paragraphs=[dict(index=x["paragraph_index"], section=x["section"],
                    sha256=hashlib.sha256(x["text"].encode()).hexdigest()) for x in hits])
    assert len(papers) == 250 and set(applied) == set(ROLES)
    return dict(articles_checked=len(papers), applied=applied, bibliography_exact_name=references)


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--xml-cache", type=Path, required=True)
    parser.add_argument("--write", action="store_true")
    args = parser.parse_args()
    out = ROOT / "docs/literature/snpad/PAPERS-SOURCE-ROLES.json"
    record = (json.dumps(audit(args.xml_cache), indent=2) + "\n").encode()
    if args.write:
        out.parent.mkdir(parents=True, exist_ok=True)
        out.write_bytes(record)
    assert out.read_bytes() == record
    print("Verified all 250 original article hashes.")
