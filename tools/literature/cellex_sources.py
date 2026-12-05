"""Audit single-cell software uses across all 250 frozen paper bodies."""
import gzip
import hashlib
import re
import xml.etree.ElementTree as ET

from catalog_fixed_cohort import verify_fixed_cohort
from illumina_study_catalog import paragraphs
from paper_role_publication import require


def role(named, role, use, scope, version=None, **evidence):
    return dict(named=named, role=role, use_summary=use, scope=scope, version_reported=version, **evidence)


ROLES = {
    "cellex": {
        "P192": role([22], "Estimate expression specificity by adipose cell type",
            "The authors used CELLEX to estimate expression specificity from single-nucleus RNA counts and annotated cell types in three Finnish adipose cohorts. The specificity profiles fed subsequent CELLECT trait-enrichment analysis.",
            "CELLEX 1.2.2 supplies the qualified original preprocessing and Python analysis. Java calculates all four estimators and their aggregate from original summaries. The study's CELLEX release and exact preprocessing choices are unreported.",
            inputs=["GSE236708", "GSE269926", "GSE274778"], prior_review=True),
    },
    "nichenet": {
        "P005": role([11, 13, 58], "Rank candidate astrocyte ligands for microglial receiver populations",
            "The authors ranked candidate ligands in mouse spinal-cord single-nucleus RNA data. They restricted ligands to enriched astrocyte subclusters, selected microglial receiver subtypes using NMF and compared receiver-enriched targets with all expressed receiver genes.",
            "The original ligand-activity analysis, its prior network and the authors' sender/receiver selections require qualification.",
            inputs=["GSE312911"], code="https://github.com/chopralab/Lesion-remote_astrocytes_govern_microglia-mediated_white_matter_repair/tree/d85ec36ca82bf22ef5cd6b48e7e68f3f9b73508a"),
    },
    "mapmycells": {
        "P018": role([22, 54], "Assign mouse visual-cortex nuclei to the Allen whole-brain taxonomy",
            "The authors submitted their count AnnData to Allen MapMyCells for hierarchical mapping to the 10x Whole Mouse Brain taxonomy CCN20230722. They imported class, subclass and supertype labels into Seurat and excluded neuronal types outside visual cortex.",
            "Reference-taxonomy mapping remains pending. CCN20230722 identifies the taxonomy. The paper does not report a software release.",
            inputs=["GSE298814", "10x Whole Mouse Brain taxonomy CCN20230722"],
            author_code=dict(url="https://doi.org/10.5281/zenodo.17156454", file="singlenucleusRNASeq_2.R", lines=[324, 335],
                sha256="14220e29c85c3079f8697835fa02add37d652319ff543ee0d5d3024425ae21d6")),
        "P158": role([28], "Identify mouse cell types from chromatin gene activity and RNA expression",
            "The authors used MapMyCells for cell-type annotation on the scATAC gene-activity matrix and on their processed Parse single-cell RNA data.",
            "The paper does not specify the mapper release. The two assay inputs need separate qualification.", prior_review=True),
    },
    "scater": {
        "P051": role([124], "Compute PCA and UMAP of spatially resolved lung cells",
            "The authors ran scater runPCA on variable genes from quality-filtered lung SingleCellExperiment objects and kept 15 PCs after inspecting the elbow plot. They then used scater runUMAP. Upstream scran selected genes with patient blocking and FDR 0.05.",
            "Generic dimensionality-reduction methods provide partial overlap. The scater study workflow and its original patient-blocked feature selection still require qualification.",
            "1.34.0", version_paragraph=124, inputs=["Study spatial deposit and reconstruction limits documented in docs/literature/igraph/P051.md"]),
    },
    "archmap": {
        "P083": role([3,4,6,7,9,10,11,12,13,16,17,18,25,38,40,43,44,45,46,48,49,50,51],
            "Map single-cell query counts to trained reference atlases and assess transferred labels",
            "The authors aligned query features to trained atlas models, cached reference latent posterior parameters and transferred labels to query cells. They assessed uncertainty in 15-neighbor reference space and demonstrated mapping a pulmonary-fibrosis dataset to the Human Lung Cell Atlas.",
            "The archived ArchMap interface and worker are version 1.0.0. The deployed service build is unspecified. Original model-backed query mapping and uncertainty calculations remain pending.",
            archive_version="1.0.0", archive="https://doi.org/10.5281/zenodo.21908600",
            site="https://github.com/theislab/archmap/tree/ead54e8bf5610398d2b675c6383ab0e384d7c3a7",
            worker="https://github.com/theislab/archmap_data/tree/b65505f95d8dc8249b2d02483bf7c0540fd51017",
            inputs=["GSE132771", "Human Lung Cell Atlas and its reference model"]),
    },
    "popv": {
        "P093": role([3,4,5,6,7,8,9,10,11,12,13,15,16,18,19,22,24,25,26,27,28,29,30,31,32,33,35,37,38,39,40,41,42,50,51,52,57,58,59,63,64,66,67,71,72],
            "Annotate cell types by consensus across eight reference-based predictors",
            "The authors mapped queries to reference labels with eight predictors, including three harmonized nearest-neighbor methods. They compared majority voting with Cell Ontology aggregation of OnClass predictions and used the agreement score to flag uncertain annotations.",
            "Original predictors, integration, ontology aggregation and agreement scoring remain pending. Human lung and thymus benchmarks and the authors' analysis code are public.",
            "0.2.2", version_paragraph=31,
            code="https://github.com/YosefLab/popv-reproducibility/tree/ca25e36b916c2b0b04380d7d9c93bb8a9fe95d26",
            inputs=["CELLxGENE Tabula Sapiens e5f58829-1a66-40b5-a624-9046778e74f5",
                    "Lung 5d445965-6f1a-4b68-ba3a-b8f765155d3a", "Thymus de13e3e2-23b6-40ed-a413-e9e12d7d3910"]),
    },
    "snapatac2": {
        "P043": role([5,6,7,29,30,31,32,34,35,36,37,39],
            "Filter, embed and iteratively cluster mouse-brain accessibility profiles",
            "The authors used 500-bp tiles, coverage-based feature filtering and SnapATAC2's modified Scrublet. They removed scores above 0.5 using an expected doublet rate of 0.08, then constructed embeddings and hierarchically clustered nuclei.",
            "SnapATAC2 preprocessing and iterative clustering remain pending.", prior_review=True),
        "P099": role([44], "Preprocess mouse EasySci chromatin-accessibility data",
            "The authors used SnapATAC2 to preprocess EasySci-ATAC and reported discarding cells with fewer than 1,500 fragments and TSS enrichment below 2. They identified doublets by iterative clustering and assigned subsequent RNA-informed labels with scJoint.",
            "Original SnapATAC2 preprocessing remains pending. The paper identifies the release and the two QC thresholds. Its annotation stage uses a separate tool.",
            "1.99.99.3", version_paragraph=44, inputs=["GSE212606"], code="https://github.com/JunyueCaoLab/EasySci"),
    },
    "sccoda": {
        "P046": role([48], "Detect changes in cell-type distributions",
            "The authors used scCODA 0.1.9 with default settings to test changes in cell-type distribution. A separate scDist comparison concerned gene-expression differences.",
            "The original Bayesian compositional model remains pending.", "0.1.9", version_paragraph=48, prior_review=True),
        "P225": role([9], "Test changes in cellular composition in dup15q brain",
            "The authors used scCODA's Bayesian hierarchical model to test differences in relative cell-type abundance in human postmortem brain single-nucleus data. Separate Seurat and clusterProfiler analyses addressed expression and enrichment.",
            "Original composition-model fitting remains pending. The study methods leave the release, reference cell type, covariate model and effect-selection threshold unspecified.",
            inputs=["dbGaP phs000639v3p1 (authorized access)", "SFARI Base (access by application)"]),
    },
}
SPELLINGS = {
    "nichenet": r"niche[-_ ]?net", "mapmycells": r"map[-_ ]?my[-_ ]?cells",
    "archmap": r"arch[-_ ]?map", "snapatac2": r"snap[-_ ]?atac(?:[-_ ]v?\.?)?2", "sccoda": r"sc[-_ ]?coda",
}
PATTERNS = {tid: re.compile(r"(?<![A-Za-z0-9_])" + SPELLINGS.get(tid, tid) + r"(?![A-Za-z0-9_])", re.I) for tid in ROLES}


def census(root, data, papers, cache):
    verify_fixed_cohort(root, root / data, papers)
    roles = {tid: {} for tid in ROLES}
    resource_mentions = {}
    for paper in papers:
        pid = paper["paper_id"]
        raw = gzip.decompress((cache / (paper["pmcid"] + ".xml.gz")).read_bytes())
        require(hashlib.sha256(raw).hexdigest() == paper["xml_sha256"], "Changed primary XML: " + pid)
        rows = list(paragraphs(ET.fromstring(raw)))
        for tid, pattern in PATTERNS.items():
            anchors = []
            spec = ROLES[tid].get(pid, {})
            for row in rows:
                match = pattern.search(row["match_text"])
                if match:
                    anchors.append(dict(paragraph_index=row["paragraph_index"], section=row["section"],
                                        paragraph_sha256=hashlib.sha256(row["text"].encode()).hexdigest(), matched_text=match[0]))
            if (tid, pid) == ("mapmycells", "P059"):
                require([a["paragraph_index"] for a in anchors] == [17], "MapMyCells resource citation changed")
                resource_mentions[pid] = dict(tool=tid, doi=paper["doi"], pmcid=paper["pmcid"], xml_sha256=paper["xml_sha256"],
                    named_paragraphs=anchors, reason="The authors released the MapMyCells portal for future users. This paragraph does not report running that portal on study inputs. The cited mapping implementation is scrattch.mapping.")
                continue
            require([a["paragraph_index"] for a in anchors] == spec.get("named", []), "Unexpected named contexts: " + pid + "/" + tid)
            if not anchors:
                continue
            if "version_paragraph" in spec:
                text = next(r["match_text"] for r in rows if r["paragraph_index"] == spec["version_paragraph"])
                require(spec["version_reported"] in text, "Reported version changed: " + pid + "/" + tid)
            roles[tid][pid] = dict(pmcid=paper["pmcid"], doi=paper["doi"], xml_sha256=paper["xml_sha256"],
                                   review_disposition="direct", named_paragraphs=anchors,
                                   **{k: v for k, v in spec.items() if k != "named"})
    require(all(set(roles[tid]) == set(spec) for tid, spec in ROLES.items()), "Study population differs")
    return dict(checked_papers=len(papers), full_cohort_census={tid: pat.pattern for tid, pat in PATTERNS.items()}, roles=roles, resource_mentions=resource_mentions)
