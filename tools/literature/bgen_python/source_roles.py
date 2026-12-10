"""Audit the English BGEN package/format body references in the frozen 250-article cohort."""
import argparse
import gzip
import hashlib
import json
import re
import xml.etree.ElementTree as ET
from pathlib import Path

NAME = re.compile(r"\bbgen(?:ix|[-_]reader|[-_]writer)?\b", re.I)
REVIEW = {
    "P106": "All of Us genotype data were supplied in BGEN format.",
    "P136": "The authors obtained their imputed genotypes in Oxford BGEN format.",
    "P154": "The authors used Python bgen to encode a samples-by-genes score matrix as diploid pseudovariants for REGENIE.",
    "P191": "The authors started from BGEN files for the All of Us allele counts.",
}


def sha(data):
    return hashlib.sha256(data).hexdigest()


def audit(papers, cache, prior):
    if len(papers) != 250 or len({p["doi"] for p in papers}) != 250:
        raise ValueError("Expected the frozen 250-paper cohort")
    census = prior["named_package_census"]["bgen writer"]
    rows = []
    for paper in papers:
        pid = paper["paper_id"]
        raw = gzip.decompress((cache/(paper["pmcid"] + ".xml.gz")).read_bytes())
        if sha(raw) != paper["xml_sha256"]:
            raise ValueError("Frozen article changed: " + pid)
        body = ET.fromstring(raw).find(".//body")
        paragraphs = [" ".join("".join(p.itertext()).split()) for p in body.iter("p")] if body is not None else []
        mentions = [p for p in paragraphs if NAME.search(p)]
        if not mentions:
            continue
        if pid not in REVIEW or pid not in census:
            raise ValueError("Review new body mention for " + pid)
        observations = [o for o in paper["tools"] if o["tool_id"] == "bgen-python"]
        direct = pid == "P154"
        if len(observations) != int(direct) or len(mentions) != len(census[pid]["matching_paragraphs"]):
            raise ValueError("The attribution or paragraph count changed for " + pid)
        row = dict(paper=pid, doi=paper["doi"], source_url=paper["fulltext_url"], xml_sha256=sha(raw),
                   source_disposition="named_operation" if direct else "format_only",
                   role=REVIEW[pid], paragraph_sha256=[sha(m.encode()) for m in mentions])
        if direct:
            if not any("bgen package (v1.6.1)" in m for m in mentions):
                raise ValueError("Missing original edition in the P154 paper")
            digest = observations[0]["evidence_paragraph_sha256"]
            if digest != census[pid]["primary_anchor"]["paragraph_sha256"]:
                raise ValueError("Cataloged P154 paragraph differs from the prior independent review")
            row.update(catalog_evidence_sha256=digest, paper_bgen_version="1.6.1")
        rows.append(row)
    if {r["paper"] for r in rows} != set(REVIEW):
        raise ValueError("Unexpected BGEN paper census")
    return dict(fixed_papers=len(papers), papers_with_body_mention=len(rows), direct_uses=1,
                format_only_mentions=3, rows=rows)


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--papers", type=Path, required=True)
    parser.add_argument("--xml", type=Path, required=True)
    parser.add_argument("--prior", type=Path, required=True)
    parser.add_argument("--out", type=Path, required=True)
    args = parser.parse_args()
    data = audit(json.loads(args.papers.read_bytes()), args.xml, json.loads(args.prior.read_bytes()))
    with args.out.open("x", encoding="utf-8", newline="\n") as stream:
        stream.write(json.dumps(data, indent=2) + "\n")
