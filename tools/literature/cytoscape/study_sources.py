"""Review Cytoscape's role against every named paragraph in the frozen 250-paper cohort."""
import argparse
import gzip
import hashlib
import json
from pathlib import Path
import re
import subprocess
import sys
import xml.etree.ElementTree as ET

sys.path.insert(0, str(Path(__file__).resolve().parents[1]))
from illumina_study_catalog import paragraphs
from paper_role_publication import require

ROOT = Path(__file__).resolve().parents[3]
BASE = "018211a856743cfb6569f344743766929dbb5dc2"
SOURCE = "docs/literature/cytoscape/SOURCE-ROLES.json"
DATA = "docs/literature/omics-2023-2026/papers.json"
REGISTRY = "docs/literature/infercnv/COMPANION-REGISTRY.json"

# Each description is attributed to its specific named Methods or supplement paragraphs.
ROLES = {
    "P032": ([42, 47], "3.8.2", "Apoptosis-pathway and protein-interaction visualization in human T cells",
             "The bulk RNA-seq Methods name Cytoscape 3.8.2 for displaying the apoptosis pathway after pathway enrichment. In the mass-spectrometry analysis the authors also used Cytoscape to show candidate protein interactions, adding links from STRING. They selected interactions using SAINTexpress and quantified changes with MSstats.",
             "The stated Cytoscape version accompanies the apoptosis display. The interaction display does not report its Cytoscape version, complete styling, or layout."),
    "P038": ([1, 52, 53, 54, 63, 121], "3.10.3", "Interactive views of seven-transmembrane protein similarity networks",
             "The authors generated reduced node and edge tables from BLASTp protein-similarity graphs for display in Cytoscape 3.10.3. Supplementary Data 1–3 contain interactive Cytoscape sessions, including a graph of 2,029 human proteins coloured by bitscore, and two views of 2,000 proteins coloured by bitscore and depth or by superkingdom.",
             "The study's graph construction, traversal and pruning preceded the Cytoscape displays. Importable tables, saved sessions and the similarity-search pipeline are distinct artifacts."),
    "P046": ([45], None, "Display of predicted transcription-factor target networks in developing human glia",
             "The authors used cell-type-specific footprint predictions and mapped target genes for each transcription factor. They displayed each factor's network in Cytoscape, restricting the display to differentially expressed genes.",
             "No Cytoscape version, layout or saved network is specified in the named Methods paragraph. The binding and target predictions were made upstream."),
    "P098": ([41], "3.9", "Visualization of overlap between enriched biological processes in medulloblastoma",
             "The authors imported node and edge tables into Cytoscape 3.9 for Gene Ontology biological processes from their ten highest-ranked clusters. Edges connected terms with Jaccard similarity greater than 0.5. Edge width encoded similarity, and larger nodes indicated stronger enrichment by adjusted P value.",
             "The overlap calculation and term selection preceded import. The Methods describe the display encodings but do not give a complete numerical size mapping or layout."),
    "P155": ([37], "3.10.3", "STRING app analysis of predicted gene associations in pancreatic cancer",
             "The authors used the STRING application within Cytoscape 3.10.3 for network analysis of predicted associations among genes in their ChIP-seq and regulated-gene analysis. They used the R package circlize for a separate circular display.",
             "The Methods do not report a STRING app version or settings. A Cytoscape-compatible graph export alone does not execute the STRING app.")
}


def frozen(name):
    return json.loads(subprocess.check_output(["git", "cat-file", "blob", BASE + ":" + name], cwd=ROOT))


def census(cache):
    definitions = frozen(REGISTRY)
    pattern = re.compile(next(d["pattern"] for d in definitions if d["id"] == "cytoscape"), re.I)
    papers = frozen(DATA)
    rows = {}
    require(len(papers) == 250 and len({p["pmcid"] for p in papers}) == 250, "Paper population differs")
    for paper in papers:
        pid = paper["paper_id"]
        xml = gzip.decompress((cache / (paper["pmcid"] + ".xml.gz")).read_bytes())
        require(hashlib.sha256(xml).hexdigest() == paper["xml_sha256"], "Full text changed in " + pid)
        anchors = []
        for para in paragraphs(ET.fromstring(xml)):
            match = pattern.search(para["match_text"])
            if match:
                anchors.append(dict(paragraph_index=para["paragraph_index"], section=para["section"],
                                    paragraph_sha256=hashlib.sha256(para["text"].encode()).hexdigest(), matched_text=match[0]))
        if not anchors:
            continue
        require(pid in ROLES, "Unassessed Cytoscape use in " + pid)
        indices, version, role, summary, scope = ROLES[pid]
        require([r["paragraph_index"] for r in anchors] == indices, "Named contexts differ in " + pid)
        rows[pid] = dict(doi=paper["doi"], pmcid=paper["pmcid"], xml_sha256=paper["xml_sha256"], role=role,
                         use_summary=summary, scope=scope, version_reported=version, review_disposition="direct",
                         named_paragraphs=anchors)
    require(rows.keys() == ROLES.keys(), "Cytoscape coverage differs")
    return dict(checked_papers=len(papers), roles={"cytoscape":rows})


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--xml-cache", type=Path, required=True)
    parser.add_argument("--write", action="store_true")
    args = parser.parse_args()
    data = census(args.xml_cache)
    path = ROOT / SOURCE
    if args.write:
        path.parent.mkdir(parents=True, exist_ok=True)
        path.write_text(json.dumps(data, indent=2, ensure_ascii=False) + "\n", encoding="utf-8", newline="\n")
    else:
        require(json.loads(path.read_bytes()) == data, "Cytoscape source evidence changed")
    print("Verified five Cytoscape uses across all 250 primary articles.")
