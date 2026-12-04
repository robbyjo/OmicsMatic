"""Verify the two RCTD paper methods and distinguish a citation number from the package version."""
import argparse
import gzip
import hashlib
import json
from pathlib import Path
import re
import subprocess
import sys
import xml.etree.ElementTree as ET

HERE = Path(__file__).resolve().parent
ROOT = HERE.parents[2]
sys.path.insert(0, str(HERE.parent))
from illumina_study_catalog import paragraphs, verify_roles
from paper_role_publication import require

BASE = "ca5dcc426b9a55e9a4be6e473aaaf4a52be5af1d"
DATA = "docs/literature/omics-2023-2026/papers.json"
REGISTRY = "docs/literature/infercnv/REGISTRY.json"
OUTPUT = ROOT / "docs/literature/rctd/SOURCE-ROLES.json"
ROLES = {
    "P055": dict(
        role="Assign mouse brain single-nucleus clusters to Slide-seq beads with a modified RCTD algorithm",
        use_summary="The authors matched regional snRNA-seq reference clusters to Slide-seq beads in doublet models. They changed the optimizer to OSQP, rewrote computational loops in Rcpp, added ridge-based candidate selection, and changed how candidate pairs and assignment confidence were evaluated. They used regional references and gene sets for the large atlas.",
        scope="The authors mapped 1,937 clusters across more than 1.7 million beads. A standard spacexr run does not establish equivalence to the modified solver, candidate filtering or confidence scores.",
        version_reported=None, named=[4,62,63,64,65,66,67,70],
        source_code="https://github.com/MacoskoLab/brain-atlas", analysis_modes=["modified doublet"]),
    "P117": dict(
        role="Decompose Visium spots and iteratively annotate segmented high-resolution adrenal cells",
        use_summary="The authors used spacexr 2.2.1 in full mode to estimate cell-type proportions for low-resolution Visium spots and derive expected cell-type-specific expression. In high-resolution tissue they used doublet mode on segmented cells above 100 UMIs, then refined their annotations with progressively finer reference labels. The three human samples were analyzed independently.",
        scope="The low-resolution proportions, subsequent expression calculation and high-resolution classifications are distinct outputs. The authors pooled mouse samples on one slide for the platform-effect estimate.",
        version_reported="2.2.1", named=[67,75], source_code="https://gitlab.com/MaksimovDenis/adrenalglandscatlas",
        archived_code="https://doi.org/10.5281/zenodo.20258071",
        analysis_modes=["full","doublet"])
}


def frozen(path):
    return json.loads(subprocess.check_output(["git", "cat-file", "blob", BASE + ":" + path], cwd=ROOT))


def census(cache):
    papers = frozen(DATA)
    definition = next(t for t in frozen(REGISTRY) if t["id"] == "rctd")
    pattern = re.compile(definition["pattern"], re.I)
    records = {}
    for paper in papers:
        xml = gzip.decompress((cache / (paper["pmcid"] + ".xml.gz")).read_bytes())
        require(hashlib.sha256(xml).hexdigest() == paper["xml_sha256"], "Primary source changed")
        tree = ET.fromstring(xml)
        anchors = []
        for para in paragraphs(tree):
            match = pattern.search(para["match_text"])
            if match:
                anchors.append(dict(paragraph_index=para["paragraph_index"], section=para["section"],
                                    paragraph_sha256=hashlib.sha256(para["text"].encode()).hexdigest(), matched_text=match[0]))
        if not anchors:
            continue
        pid = paper["paper_id"]
        info = dict(ROLES[pid])
        require([a["paragraph_index"] for a in anchors] == info.pop("named"), "Changed named RCTD contexts")
        record = dict(info, pmcid=paper["pmcid"], doi=paper["doi"], xml_sha256=paper["xml_sha256"],
                      named_paragraphs=anchors, review_disposition="direct")
        if pid == "P117":
            code_links = [link.attrib.get("{http://www.w3.org/1999/xlink}href", "")
                          for section in tree.iter("sec") if section.findtext("title", "").lower() == "code availability"
                          for link in section.iter("ext-link")]
            require(record["source_code"] in code_links and any("10.5281/zenodo.20258071" in u for u in code_links),
                    "Primary Code Availability links changed")
            references = [e for e in tree.iter("p") if e.text and "spacexr v2.2.1" in "".join(e.itertext())]
            confirmed = 0
            for para in references:
                raw = ET.tostring(para, encoding="unicode")
                confirmed += len(re.findall(r'spacexr v2\.2\.1<sup><xref [^>]*>69</xref></sup>', raw))
            require(confirmed == 2, "Could not distinguish the cited package version from reference 69")
            record["version_evidence"] = "Both Methods passages contain v2.2.1 followed by a superscript reference to citation 69."
        records[pid] = record
    require(records.keys() == ROLES.keys(), "Paper population changed")
    result = {"checked_papers": len(papers), "roles": {"rctd": records}}
    verify_roles(papers, cache, result, {"rctd": pattern})
    return result


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--xml-cache", required=True, type=Path)
    parser.add_argument("--write", action="store_true")
    args = parser.parse_args()
    result = census(args.xml_cache)
    if args.write:
        OUTPUT.parent.mkdir(parents=True, exist_ok=True)
        OUTPUT.write_bytes((json.dumps(result, indent=2, ensure_ascii=False) + "\n").encode())
    else:
        require(json.loads(OUTPUT.read_bytes()) == result, "RCTD source evidence differs")
    print("Verified the standard adrenal and modified brain-atlas RCTD methods across 250 papers.")
