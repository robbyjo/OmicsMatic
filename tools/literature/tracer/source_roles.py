"""Review exact Tracer name and software citations in all fixed articles and P041 Supplementary Note 7."""
import argparse
from collections import Counter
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
from supplementary_pdf_evidence import describe

DATA = ROOT / "docs/literature/omics-2023-2026/papers.json"
DEST = ROOT / "docs/literature/tracer/SOURCE-ROLES.json"
REFERENCE = ROOT / "docs/literature/treeannotator/STUDY-REFERENCES.json"
TOKENS = re.compile(r"(?<![A-Za-z0-9_])tracers?(?![A-Za-z0-9_])|10\.1093/sysbio/syy032|posterior summari[sz]ation in bayesian phylogenetics", re.I)
MATERIALS = {"P047": "neuronal tracer", "P084": "control tracer RNA", "P130": "imaging tracer precursor", "P166": "m6A-Tracer protein"}
HAPLOGREP = {"P045": (34, "CR70"), "P071": (21, "CR60"), "P180": (24, "bib63")}


def digest(data):
    return hashlib.sha256(data).hexdigest()


def audit(xml_cache, supplement):
    papers = json.loads(DATA.read_bytes())
    sources, excluded, roles, candidate = {}, {}, {}, {}
    for paper in papers:
        pid, pmcid = paper["paper_id"], paper["pmcid"]
        raw = gzip.decompress((xml_cache / (pmcid + ".xml.gz")).read_bytes())
        sources[pid] = digest(raw)
        if sources[pid] != paper["xml_sha256"]:
            raise ValueError("Original article checksum mismatch at " + pid)
        xml = ET.fromstring(raw)
        blocks = {}
        for loc in ("front", "body", "back"):
            root = xml.find(loc)
            if root is not None:
                hits = TOKENS.findall(" ".join("".join(root.itertext()).split()))
                if hits:
                    blocks[loc] = dict(sorted(Counter(v.lower() for v in hits).items()))
        if not blocks and pid not in HAPLOGREP and pid != "P041":
            continue
        meta = dict(pmcid=pmcid, doi=paper["doi"], xml_sha256=digest(raw))
        rows = paragraphs(xml)
        if pid in HAPLOGREP:
            index, ref = HAPLOGREP[pid]
            anchor, = [r for r in rows if r["paragraph_index"] == index]
            if not re.search(r"haplogrep", anchor["text"], re.I) or xml.find(".//ref-list/ref[@id='" + ref + "']") is None:
                raise ValueError("HaploGrep candidate anchor changed at " + pid)
            candidate[pid] = dict(**meta, paragraph_index=index, paragraph_sha256=digest(anchor["text"].encode()), reference=ref)
        if pid == "P041":
            ref, = [r for r in json.loads(REFERENCE.read_bytes())["objects"] if r["name"] == "P041-supp.pdf"]
            pdf = describe(supplement, ref["source_url"], 1, 25, "TRACER")
            if pdf["source_identity"]["sha256"] != ref["sha256"] or not ref["full_generation_readback_verified"]:
                raise ValueError("P041 PDF differs from the generation-verified source")
            from pypdf import PdfReader
            page = " ".join(PdfReader(supplement, strict=True).pages[24].extract_text(extraction_mode="plain").split())
            if not re.search(r"TRACER \(v1\.7\).*?effective sample size.*?ESS values exceeded 200", page):
                raise ValueError("Reported software, version or ESS threshold differs")
            roles[pid] = dict(**meta, source_kind="supplementary-pdf", role="reported-human-study-method",
                              section="Supplementary Note 7, Mitochondrial Genetic Structure and Diversity, physical PDF page 25 (printed page 24)",
                              evidence_pdf=pdf, reference_uri=ref["uri"], generation=ref["generation"], reported_version="1.7",
                              adequacy_threshold="ESS > 200", original_study_log_available=False)
            if "HaploGrep2" not in page:
                raise ValueError("HaploGrep2 supplementary anchor differs")
            candidate[pid] = dict(**meta, source_url=ref["source_url"], pdf_sha256=ref["sha256"], page=25)
        if pid == "P002":
            anchor, = [r for r in rows if r["paragraph_index"] == 39 and TOKENS.search(r["text"])]
            citation = xml.find(".//ref-list/ref[@id='CR104']")
            if citation is None or "posterior summarization in bayesian phylogenetics using tracer 1.7" not in "".join(citation.itertext()).lower():
                raise ValueError("Published software citation differs")
            roles[pid] = dict(**meta, source_kind="article-xml", role="bibliographic-method-attribution", paragraph_index=39,
                              paragraph_sha256=digest(anchor["text"].encode()), reference_id="CR104", software_reference_doi="10.1093/sysbio/syy032")
        elif pid in MATERIALS:
            if not blocks:
                raise ValueError("Reviewed lexical occurrence missing at " + pid)
            excluded[pid] = dict(**meta, role=MATERIALS[pid], section_matches=blocks)
        elif blocks:
            raise ValueError("Review additional article match at " + pid)
    if len(sources) != 250 or set(excluded) != set(MATERIALS) or set(roles) != {"P002","P041"}:
        raise ValueError("Frozen study roles differ")
    return dict(articles_checked=len(sources), xml_corpus_sha256=digest(json.dumps(sources, sort_keys=True).encode()),
                screening_scope="Full original JATS front, body and back, including captions and references, plus P041 Supplementary Note 7.",
                reviewed_roles=roles, excluded_lexical_matches=excluded, next_candidate_human_haplogrep_anchors=candidate)


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--xml-cache", type=Path, required=True)
    parser.add_argument("--p041-supplement", type=Path, required=True)
    parser.add_argument("--write", action="store_true")
    args = parser.parse_args()
    checked = (json.dumps(audit(args.xml_cache, args.p041_supplement), indent=2) + "\n").encode()
    if args.write:
        DEST.parent.mkdir(parents=True, exist_ok=True)
        DEST.write_bytes(checked)
    if checked != DEST.read_bytes():
        raise SystemExit("Source evidence differs from the reviewed original files")
