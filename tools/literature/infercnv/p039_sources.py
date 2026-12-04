"""Verify public assay provenance and summarize count and cohort differences for P039."""
import argparse
import csv
import hashlib
import json
from pathlib import Path
import xml.etree.ElementTree as ET

from p039_melanoma import COHORTS, digest


def build(root):
    src = root / "sources"
    article = ET.parse(src / "PMC10764288.1.xml")
    paras = [" ".join("".join(p.itertext()).split()) for p in article.iter("p")]
    methods, = [p for p in paras if "CellBender-corrected counts were extracted" in p]
    results, = [p for p in paras if "CNV on chromosome 6" in p]
    original = "41586_2023_6837_MOESM17_ESM.csv"
    with (src / original).open(newline="") as f:
        samples = {r["Modality"]: r for r in csv.DictReader(f) if r["Tissue"] == "Metastatic melanoma lymph node"}
    notebook = src / "liana-benchmark_slideseq.ipynb"
    cell = "".join(json.loads(notebook.read_text())["cells"][8]["source"])
    required = ["sc.read_10x_mtx", "adata.obs.index.isin(spatial.index)", "min_genes=200",
                "min_cells=3", "adata.layers['raw'] = adata.X.copy()", "target_sum=1e4"]
    if not all(v in cell for v in required):
        raise ValueError("Pinned public processing no longer matches")
    rows = {}
    for cohort, desc in COHORTS.items():
        row = samples["Slide-tags snRNA-seq" if cohort == "SCP2171" else "Slide-tags multiome"]
        n = int(row["Number of nuclei mapped"])
        median = int(row["Median UMIs/nucleus"])
        obs = json.loads((root / (cohort + "-inputs") / "input-summary.json").read_text())
        assert row["Cellbender used "].strip() == "Yes"
        assert [n, median] == [desc["published_cells"], desc["published_median_umis"]]
        assert obs["original_h5ad"] == digest(src / (cohort + ".h5ad"))
        rows[cohort] = {"source_counts": obs, "published_uses_CellBender": True,
                        "cell_difference_from_original": obs["cells"]-n,
                        "median_umi_difference_from_original": obs["median_umis"]-median}
    normalized_hash = lambda s: hashlib.sha256(s.encode("utf-8")).hexdigest()
    return {"paper": "P039", "doi": "10.1038/s41586-023-06837-4", "article": "PMC10764288.1",
            "method": {"normalized_text_sha256": normalized_hash(methods),
                       "reported": {"package": "infercnv 1.3.3", "counts": "CellBender-corrected counts from annotated Seurat",
                                    "reference": "all cells other than tumour", "cutoff": 0.1, "cluster_by_groups": True,
                                    "denoise": True, "HMM": True, "num_threads": 60},
                       "result_paragraph_sha256": normalized_hash(results),
                       "reported_result": "Both assays show chromosome 6 differences between tumour clusters 1 and 2.",
                       "primary_portal": ["https://singlecell.broadinstitute.org/single_cell/study/SCP2171",
                                          "https://singlecell.broadinstitute.org/single_cell/study/SCP2176"],
                       "download_status": "Both portal listings were visible. Their download controls requested sign-in. No credentialed primary file or author fitted inferCNV matrix was retrieved.",
                       "original_human_geo_available": False, "geo_scope": "The primary paper assigns GSE244355 to mouse datasets.",
                       "author_code_commit": "https://github.com/broadchenf/Slide-tags/tree/a2edb5418562b03269069276f65c010a8ccc542e",
                       "author_code_scope": "Spatial barcode processing. The original corrected Seurat objects and inferCNV gene order are not included in this repository."},
            "secondary": {"paper": "10.1038/s41556-024-01469-w", "release": "LIANA+ 1.0.5",
                          "deposit": "https://doi.org/10.6084/m9.figshare.26131789.v1", "file_id": 47332132,
                          "archive": digest(src / "slidetags.tar.xz"),
                          "nb_source": "https://github.com/saezlab/lianaplus_manuscript/blob/37c712d280ed4f6ef55cd17490366c2f062ee513/notebooks/slideseq_benchmark/benchmark_slideseq.ipynb",
                          "notebook": digest(notebook), "notebook_zero_based_cells": [6, 8],
                          "processing": "Read each SCP 10x counts directory, intersect count barcodes with spatial metadata, retain cells with at least 200 genes and genes in at least three cells, and copy counts to layers/raw before normalization and log transformation. Both objects have one finite spatial location per cell.",
                          "qualification_limit": "These are same-study integer UMI matrices from a later publication. The file-level provenance and cohort/UMI discrepancies prevent a claim of identical historical CellBender-corrected counts. No barcode was removed to force agreement."},
            "gene_order": {"reference": "GENCODE v32 GRCh38 (Ensembl 98), supplied for this reconstruction.",
                           "source_coordinate_system": "one-based inclusive GTF gene intervals",
                           "matching": "Exact unversioned Ensembl gene identifiers from the released AnnData. Retain one unique interval on a primary chromosome per identifier. Missing and multiple-locus identifiers remain unpositioned; the upstream package applies its normal chromosome and expression filters.",
                           "author_release_reported": False},
            "sample_summary_supplement": {"file": original, **digest(src / original)}, "cohorts": rows,
            "restore": "Use P039-REFERENCES-GCS.json, extract just slidetags/SCP2171.h5ad and slidetags/SCP2176.h5ad from the pinned public archive, then run p039_melanoma.py prepare for each accession. Each input output hash above was computed after writing it."}


if __name__ == "__main__":
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("--work", type=Path, required=True)
    p.add_argument("--out", type=Path, required=True)
    a = p.parse_args()
    with a.out.open("x") as out:
        json.dump(build(a.work), out, indent=2)
        out.write("\n")
