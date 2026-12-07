"""Check Meta-SAIGE method use and related-method citations in the fixed publication cohort."""
from argparse import ArgumentParser
from hashlib import sha256
import gzip
import json
from pathlib import Path
import re
import xml.etree.ElementTree as ET

from collect_omics_review import paragraphs

ROOT = Path(__file__).resolve().parents[2]
DOC = ROOT / "docs/literature/meta-saige/SOURCE-ROLES.json"
MATCH = re.compile(r"meta[-–—_\s]*saige|leelabsg/(?:META_SAIGE|SAIGE_META)|10\.1038/s41588-025-02403-y|10\.1101/2024\.09\.17\.24313855", re.I)
POSITIONS = [4, 5, 6, 8, 9, 10, 11, 12, 13, 14, 15, 16, 19, 20, 21, 23, 24, 25, 26, 30, 38, 39, 46, 47, 50]


def audit(cache):
    papers = json.loads((ROOT / "docs/literature/omics-2023-2026/papers.json").read_bytes())
    checks, applied, related = {}, {}, {}
    for paper in papers:
        pid, pmcid = paper["paper_id"], paper["pmcid"]
        xml = gzip.decompress((cache / (pmcid + ".xml.gz")).read_bytes())
        checks[pid] = sha256(xml).hexdigest()
        if checks[pid] != paper["xml_sha256"]:
            raise ValueError("Source differs: " + pid)
        root = ET.fromstring(xml)
        body = paragraphs(root)
        hits = [r["paragraph_index"] for r in body if MATCH.search(r["text"])]
        refs = [r.get("id") for r in root.findall(".//ref-list/ref") if MATCH.search(" ".join(r.itertext()))]
        if not hits and not refs:
            continue
        if pid == "P106":
            assert hits == POSITIONS and refs == ["CR40", "CR41", "CR42"]
            evidence = [dict(paragraph_index=r["paragraph_index"], section=r["section"],
                             paragraph_sha256=sha256(r["text"].encode()).hexdigest())
                        for r in body if r["paragraph_index"] in (26, 38, 39, 40, 41, 42, 43, 44, 45, 46, 47)]
            applied[pid] = dict(pmcid=pmcid, xml_sha256=checks[pid], doi=paper["doi"], named_paragraphs=hits,
                                evidence=evidence, deposited_code_and_data_references=refs, primary_evidence_paragraph=39,
                                role="method development, comparison with individual-level tests, simulation and human cohort application",
                                reported_version=None, publication_release="v1.0", software_doi="10.5281/zenodo.17292443",
                                analysis_code_doi="10.5281/zenodo.17292474", summary_results_doi="10.5281/zenodo.17292561")
        elif pid == "P127":
            assert not hits and refs == ["CR25"]
            cited = [p for p in root.findall(".//p") if p.find(".//xref[@rid='CR25']") is not None]
            assert len(cited) == 1 and "similar strategy to Park" in "".join(cited[0].itertext())
            related[pid] = dict(pmcid=pmcid, xml_sha256=checks[pid], doi=paper["doi"], citation=refs[0],
                                preprint_doi="10.1101/2024.09.17.24313855",
                                role="The REMETA authors cite Park et al. for a similar per-variant SPA strategy; their analyses use REMETA.")
        else:
            raise ValueError("Additional role requires review: " + pid)
    if len(checks) != 250 or set(applied) != {"P106"} or set(related) != {"P127"}:
        raise ValueError("Corpus-wide source audit differs")
    return dict(status="PASS", articles_checked=250, xml_corpus_sha256=sha256(json.dumps(checks, sort_keys=True).encode()).hexdigest(),
                applied=applied, additional_citation_only=related, new_tool_observations=0)


if __name__ == "__main__":
    parser = ArgumentParser(description=__doc__)
    parser.add_argument("--xml-cache", type=Path, required=True)
    parser.add_argument("--write", action="store_true")
    options = parser.parse_args()
    encoded = (json.dumps(audit(options.xml_cache), indent=2) + "\n").encode()
    if options.write:
        DOC.write_bytes(encoded)
    if DOC.read_bytes() != encoded:
        raise SystemExit("Source-role evidence differs")
