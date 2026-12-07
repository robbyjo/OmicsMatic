"""Audit direct MAGMA.Celltyping uses and roles of its method citation in the fixed corpus."""
import argparse
import gzip
import hashlib
import json
from pathlib import Path
import re
import xml.etree.ElementTree as ET

from collect_omics_review import paragraphs

ROOT = Path(__file__).resolve().parents[2]
NAME = re.compile(r"MAGMA[. _/-]*cell[. _/-]*typ(?:ing|es)", re.I)
CITATION = re.compile(r"10\.1038/s41588-018-0129-5|genetic identification of brain cell types underlying schizophrenia", re.I)
RELATED = {
    "P055": ("CR48", "prior enrichment studies", "Background comparison with prior schizophrenia and bipolar disorder enrichment results."),
    "P125": ("CR43", "computed LDSC scores", "Reuses a cell-specificity and top-decile annotation protocol for stratified LD score regression."),
}


def digest(data):
    return hashlib.sha256(data).hexdigest()


def audit(cache):
    papers = json.loads((ROOT / "docs/literature/omics-2023-2026/papers.json").read_bytes())
    checks, applied, related = {}, {}, {}
    for paper in papers:
        pid = paper["paper_id"]
        data = gzip.decompress((cache / (paper["pmcid"] + ".xml.gz")).read_bytes())
        checks[pid] = digest(data)
        if checks[pid] != paper["xml_sha256"]:
            raise ValueError("Article checksum changed: " + pid)
        root = ET.fromstring(data)
        paras = paragraphs(root)
        hits = [p for p in paras if NAME.search(p["text"])]
        refs = [r.get("id") for r in root.findall(".//ref-list/ref") if CITATION.search(" ".join(r.itertext()))]
        if not refs and not hits:
            continue
        record = dict(doi=paper["doi"], pmcid=paper["pmcid"], xml_sha256=checks[pid], references=refs)
        if pid == "P035":
            if [p["paragraph_index"] for p in hits] != [47, 54, 83] or refs != ["CR81"]:
                raise ValueError("P035 direct evidence changed")
            if not any("2.0.15" in p["text"] and "Code availability" in p["section"] for p in hits):
                raise ValueError("Version evidence changed")
            applied[pid] = dict(record, reported_version="2.0.15", primary_evidence_paragraph=47,
                                role="Tested genome-wide factor signals for enrichment in fetal and adult brain cell types and averaged the separate MAGMA and EWCE adjusted probabilities.",
                                evidence=[dict(paragraph_index=p["paragraph_index"], section=p["section"],
                                               paragraph_sha256=digest(p["text"].encode())) for p in hits])
        elif pid in RELATED:
            ref, phrase, role = RELATED[pid]
            citing = [p for p in root.findall(".//p") if any(ref in (x.get("rid") or "").split() for x in p.findall(".//xref"))]
            if hits or refs != [ref] or len(citing) != 1:
                raise ValueError("Citation evidence changed: " + pid)
            passage = " ".join("".join(citing[0].itertext()).split())
            if phrase not in passage:
                raise ValueError("Review citation context for " + pid)
            related[pid] = dict(record, role=role, citing_paragraph_sha256=digest(passage.encode()))
        else:
            raise ValueError("Additional paper requires review: " + pid)
    if len(checks) != 250 or set(applied) != {"P035"} or set(related) != set(RELATED):
        raise ValueError("Article list or evidence coverage changed")
    return dict(status="PASS", articles_checked=len(checks),
                xml_corpus_sha256=digest(json.dumps(checks, sort_keys=True).encode()),
                applied=applied, related=related, new_tool_observations=0)


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--xml-cache", type=Path, required=True)
    parser.add_argument("--write", action="store_true")
    args = parser.parse_args()
    report = ROOT / "docs/literature/magma-celltyping/SOURCE-ROLES.json"
    result = (json.dumps(audit(args.xml_cache), indent=2) + "\n").encode()
    if args.write:
        report.parent.mkdir(exist_ok=True, parents=True)
        report.write_bytes(result)
    if report.read_bytes() != result:
        raise SystemExit("Checked-in source evidence differs")
