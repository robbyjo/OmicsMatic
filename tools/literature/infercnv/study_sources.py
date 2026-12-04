"""Replay inferCNV study roles against the 250 fixed JATS articles."""
import argparse
import gzip
import hashlib
import json
from pathlib import Path
import re
import sys
import xml.etree.ElementTree as ET

HERE = Path(__file__).resolve().parent
ROOT = HERE.parents[2]
sys.path.insert(0, str(HERE.parent))
from illumina_study_catalog import paragraphs, verify_roles

PAPERS = ROOT / "docs/literature/omics-2023-2026/papers.json"
REGISTRY = ROOT / "tools/literature/tool-registry.json"
OUTPUT = ROOT / "docs/literature/infercnv/SOURCE-ROLES.json"
ROLES = {
    "P039": {
        "role": "Infer large-scale copy-number alterations from human melanoma nucleus expression",
        "use_summary": "The authors ran inferCNV 1.3.3 on two expression assays separately: conventional Slide-tags snRNA-seq and the RNA component of 10x multiome. They extracted CellBender-corrected counts from annotated Seurat objects, selected all non-tumour cells as references and compared two spatially separated tumour clusters. The inferred chromosome 6 difference appears in Fig. 4d (multiome) and Extended Data Fig. 8f (snRNA-seq).",
        "scope": "The two RNA-based analyses use all non-tumour reference nuclei; the heatmaps display a representative subset. Spatial mapping, ATAC accessibility, TCR and differential-expression analysis are separate operations. The reported clone distinction is an inference from expression.",
        "version_reported": "1.3.3",
        "reported_run_arguments": {"cutoff": 0.1, "cluster_by_groups": True, "denoise": True, "HMM": True, "num_threads": 60},
        "source_data": ["https://singlecell.broadinstitute.org/single_cell/study/SCP2171", "https://singlecell.broadinstitute.org/single_cell/study/SCP2176"],
        "author_repository": {"url": "https://github.com/broadchenf/Slide-tags/tree/a2edb5418562b03269069276f65c010a8ccc542e",
                              "scope": "Spatial barcode processing", "caller_script_found": False},
        "expected_named_indices": [15, 19, 76], "additional_indices": [87, 88, 94, 95],
        "figures": ["Fig4", "Fig12"]
    },
    "P225": {
        "role": "Examine expression heterogeneity across the germline dup15q region in human frontal cortical nuclei",
        "use_summary": "The authors applied inferCNV 1.14.2 to single-nucleus RNA expression. They report more high-dosage six-state HMM calls in dup15q than in non-dup15q ASD nuclei (chi-square P < 0.001). Supplementary Fig. S5A shows a distinct comparison of relative expression in controls and dup15q. The caption places controls above the grey divider and dup15q below it.",
        "scope": "Methods describe default parameters, while Results explicitly describe six dosage states. The paper supplies no full caller command, reference group annotation file, HMM contingency counts or per-nucleus scores. The figure uses a continuous relative-expression colour scale. The analysis characterizes expression variability across an inherited duplication and does not establish mosaic DNA copy number by cell type. NGCHM and infercnvNGCHM were used separately for visualization.",
        "version_reported": "1.14.2",
        "reported_run_arguments": {"methods_description": "default parameters", "results_description": "six-state HMM"},
        "visualization_versions": {"NGCHM": "0.13.0", "infercnvNGCHM": "0.1.1"},
        "source_data": ["https://www.ncbi.nlm.nih.gov/projects/gap/cgi-bin/study.cgi?study_id=phs000639.v3.p1", "https://www.sfari.org/resource/sfari-base/"],
        "author_pipeline": "The paper's data and code availability statement points to dbGaP and SFARI Base. Its supplemental data ZIP contains differential-expression, differential-accessibility and motif results.",
        "expected_named_indices": [10, 19], "additional_indices": [34, 40], "figures": []
    }
}


def digest(value):
    return hashlib.sha256(value.encode()).hexdigest()


def anchor(row):
    return {"paragraph_index": row["paragraph_index"], "section": row["section"], "paragraph_sha256": digest(row["text"])}


def main():
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("--xml-cache", type=Path, required=True)
    p.add_argument("--write", action="store_true")
    args = p.parse_args()
    papers = json.loads(PAPERS.read_bytes())
    pattern = re.compile(next(t["pattern"] for t in json.loads(REGISTRY.read_bytes()) if t["id"] == "infercnv"), re.I)
    records = {}
    for paper in papers:
        raw = gzip.decompress((args.xml_cache / (paper["pmcid"] + ".xml.gz")).read_bytes())
        if hashlib.sha256(raw).hexdigest() != paper["xml_sha256"]:
            raise ValueError("Original JATS hash mismatch: " + paper["pmcid"])
        tree = ET.fromstring(raw)
        rows = list(paragraphs(tree))
        named = [dict(**anchor(row), matched_text=m[0]) for row in rows if (m := pattern.search(row["match_text"]))]
        if not named:
            continue
        pid = paper["paper_id"]
        spec = ROLES[pid].copy()
        if [x["paragraph_index"] for x in named] != spec.pop("expected_named_indices"):
            raise ValueError("Named evidence changed for " + pid)
        additional = {r["paragraph_index"]: anchor(r) for r in rows}
        extra = [additional[i] for i in spec.pop("additional_indices")]
        figures = []
        for identifier in spec.pop("figures"):
            fig = tree.find(".//fig[@id='" + identifier + "']")
            caption = " ".join("".join(fig.find("caption").itertext()).split())
            figures.append({"id": identifier, "label": fig.findtext("label"), "caption_sha256": digest(caption)})
        records[pid] = dict(**spec, **{k:paper[k] for k in ("doi","pmcid","xml_sha256")},
                            review_disposition="direct", named_paragraphs=named,
                            companion_paragraphs=extra, figure_anchors=figures)
    if len(papers) != 250 or records.keys() != ROLES.keys():
        raise ValueError("Review population changed")
    result = {"checked_papers": len(papers), "roles": {"infercnv": records}}
    verify_roles(papers, args.xml_cache, result, {"infercnv": pattern})
    if args.write:
        OUTPUT.write_text(json.dumps(result, indent=2, ensure_ascii=False) + "\n", encoding="utf-8", newline="\n")
    elif json.loads(OUTPUT.read_bytes()) != result:
        raise ValueError("inferCNV literature census differs")
    print("Checked 250 original JATS articles, two directly named studies and five named paragraphs.")


if __name__ == "__main__":
    main()
