"""Recheck BridgePRS method use, source version and two background citations across the catalog."""
import argparse
import gzip
import hashlib
import json
from pathlib import Path
import re
import xml.etree.ElementTree as ET

from collect_omics_review import paragraphs

ROOT = Path(__file__).resolve().parents[2]
DOC = ROOT / "docs/literature/bridgeprs/SOURCE-ROLES.json"
NAME = re.compile(r"Bridge[-_\s]*PRS|10\.1038/s41588-023-01583-9|10\.5281/zenodo\.8385983", re.I)
CITATIONS = {
    "P177": ("bib34", "Trans-ethnic PRS prediction methods", "Background on shared genetic effects and trans-ancestry polygenic prediction in a Mendelian randomization methods paper."),
    "P224": ("bib44", "European ancestry individuals", "Discussion of borrowing information across ancestries as an example for adaptive estimation in sex-specific Mendelian randomization."),
}


def digest(value):
    return hashlib.sha256(value).hexdigest()


def audit(cache):
    papers = json.loads((ROOT / "docs/literature/omics-2023-2026/papers.json").read_bytes())
    checks, applied, related = {}, {}, {}
    for paper in papers:
        pid, pmcid = paper["paper_id"], paper["pmcid"]
        xml = gzip.decompress((cache / (pmcid + ".xml.gz")).read_bytes())
        checks[pid] = digest(xml)
        if checks[pid] != paper["xml_sha256"]:
            raise ValueError("Changed article " + pid)
        root = ET.fromstring(xml)
        body = paragraphs(root)
        hits = [p["paragraph_index"] for p in body if NAME.search(p["text"])]
        refs = [ref.get("id") for ref in root.findall(".//ref-list/ref") if NAME.search(" ".join(ref.itertext()))]
        if not hits and not refs:
            continue
        record = dict(pmcid=pmcid, doi=paper["doi"], xml_sha256=checks[pid], named_paragraphs=hits, references=refs)
        if pid in CITATIONS:
            ref, phrase, role = CITATIONS[pid]
            mentioned = [p for p in root.findall(".//p") if p.find(".//xref[@rid='" + ref + "']") is not None]
            if hits or refs != [ref] or len(mentioned) != 1:
                raise ValueError("Citation context changed: " + pid)
            context = " ".join("".join(mentioned[0].itertext()).split())
            if phrase not in context:
                raise ValueError("Citation role changed: " + pid)
            related[pid] = dict(record, role=role, citing_paragraph_sha256=digest(context.encode()))
        elif pid == "P076":
            code, = [p for p in body if p["section"] == "Code availability"]
            if refs != ["CR32"] or "10.5281/zenodo.8385983, v.0.1" not in code["text"]:
                raise ValueError("Publication release has changed")
            evidence = [dict(paragraph_index=p["paragraph_index"], section=p["section"], paragraph_sha256=digest(p["text"].encode()))
                        for p in body if p["paragraph_index"] in (4, 6, 7, 11, 16, 18, 20, 21, 28, 40, 48, 71, 72)]
            applied[pid] = dict(record, evidence=evidence, primary_evidence_paragraph=6, reported_version="0.1",
                                software_doi="10.5281/zenodo.8385983", software_commit="fc7eb56a30aaee2d45c4fc3f0a8e5ee45105576b",
                                role="Developed a cross-ancestry polygenic score using locus-level Bayesian shrinkage and posterior transfer, then evaluated simulated and real traits with UK Biobank, BioBank Japan and BioMe data.")
        else:
            raise ValueError("Additional source role requires review: " + pid)
    if len(checks) != 250 or set(applied) != {"P076"} or set(related) != set(CITATIONS):
        raise ValueError("Corpus-wide BridgePRS source audit differs")
    return dict(status="PASS", articles_checked=len(checks), xml_corpus_sha256=digest(json.dumps(checks, sort_keys=True).encode()),
                applied=applied, additional_citation_only=related, new_tool_observations=0)


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--xml-cache", type=Path, required=True)
    parser.add_argument("--write", action="store_true")
    args = parser.parse_args()
    encoded = (json.dumps(audit(args.xml_cache), indent=2) + "\n").encode()
    if args.write:
        DOC.write_bytes(encoded)
    if DOC.read_bytes() != encoded:
        raise SystemExit("Source-role evidence differs")
