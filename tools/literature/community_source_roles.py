"""Reconcile clustering algorithms, institution names and LOVD against the frozen full texts."""
import gzip
import hashlib
import re
import xml.etree.ElementTree as ET

from catalog_fixed_cohort import verify_fixed_cohort
from collect_omics_review import paragraphs

PATTERNS = {
    "leiden": r"\bLeiden(?:alg)?\b(?![\s-]+(?:University|Open Variation Database))",
    "louvain": r"\bLouvain\b",
    "lovd": r"\b(?:LOVD|Leiden Open Variation Database)\b",
}
# Primary paragraph, actual operation and the remaining study-specific dependency.
ROLES = {
    "leiden": {
        "P003": (101,"Partitioned chromatin-loop neighbor graphs at resolution 0.5, varying k from 50 to 2,000 in steps of 50, then combined the partitions.","The consensus over graph constructions is separate."),
        "P008": (70,"Clustered genes to identify cycling signatures and cells for per-library analysis. Also clustered ATAC neighborhoods and a donor-corrected topic manifold for accessibility comparisons.","Gene-space and cell-space graphs, donor correction and downstream differential testing are separate."),
        "P009": (66,"Used Scanpy Leiden at 0.5 for initial cell clusters and recursively subdivided clusters with mixed cell-type markers, using batch-balanced neighborhoods.","Supply the study graph at each subdivision and consult its supplementary resolutions."),
        "P015": (38,"Methods report Leiden at 3.5 after chick stage integration and merging of marker-similar groups. The Results describe Louvain for cell types.","The text gives conflicting algorithm names for the chick clustering. Verify the original run before assigning a single engine."),
        "P021": (56,"Grouped nuclei by cell type on a neighbor graph built from Harmony-corrected principal components.","The Harmony graph and original labels are needed for a study comparison."),
        "P024": (46,"Clustered nuclei before doublet screening, then recalculated features and neighborhoods recursively for class, subclass and subtype annotation. Also used clusters for a separate quality-control and label-transfer analysis.","Filtering, graph rebuilding and annotation at each level are study-specific."),
        "P043": (37,"Used SnapATAC2 modularity clustering on 50-neighbor chromatin-accessibility graphs. Evaluated resolutions from 0.1 to 2 in increments of 0.1 with silhouette and visual checks.","The paper used SnapATAC2 modularity and selected the resolution with additional evidence."),
        "P047": (65,"Jointly clustered integrated methylome, projection and RNA profiles on a 25-neighbor Euclidean graph at resolution 1.","Recover the integrated coordinates and exact graph for replication."),
        "P048": (37,"Used resolution 1 for myeloid-cell clustering, including Harmony-corrected mouse single-cell data, before annotation and differential expression.","Matching the preprocessed human and mouse inputs is required."),
        "P049": (34,"Initially overclustered nuclei with Seurat FindClusters at 2.5 using neighbors from 50 integrated components for subsequent quality control.","The Seurat graph and later filtering are separate."),
        "P051": (113,"Used several resolutions to select functional hubs, sample-specific resolutions of 0.2–0.6 for neutrophil annotation, and 0.5 for spatial analyses integrated with histology and deconvolution.","Several distinct graphs and downstream criteria were used."),
        "P055": (51,"Warm-started a Constant Potts Model resolution sweep on shared-neighbor graphs during recursive clustering of mouse brain nuclei. Also clustered a separate quality-control network.","The supplied-graph sweep is available. Gene selection, recursive graph generation, small-cluster filtering, marker stopping and the original atlas labels require separate reproduction."),
        "P059": (96,"Used Jaccard-weighted shared neighborhoods to cluster and integrate RNA datasets, then derived a hierarchy with transcription-factor markers at several resolutions.","Rebuild modality-specific graphs and the DEG-based merging and hierarchy separately."),
        "P060": (77,"Clustered cells by normalized local vectors of subclass composition to identify spatial modules, then curated boundaries manually.","The local composition vectors and manual spatial merges are required."),
        "P061": (77,"Used Leiden during methylome clustering and partitioned a weighted overlap/confusion graph at resolution 1 to group RNA and methylome clusters together.","Within-modality and cross-modality graphs are distinct inputs."),
        "P062": (43,"Used Scanpy Leiden and UMAP defaults to cluster and visualize nuclei after fitting the study representation.","Supply the fitted neighborhood graph and the original Scanpy defaults."),
        "P070": (37,"Used Scanpy Leiden defaults to classify cells, subclustered heterogeneous groups and supplied curated clusters to PAGA.","Manual annotation and PAGA are downstream operations."),
        "P083": (34,"Compared local entropy of query Leiden cluster labels before and after reference mapping to score cluster preservation.","Partitioning alone does not compute the ArchMap preservation score."),
        "P085": (32,"Clustered scVI embeddings at 1.5, removed outlier populations, reclustered at 1.2 and subdivided major cell groups. Also clustered Harmony-integrated external data.","The annotation, nested filtering and reference integration need the corresponding inputs."),
        "P094": (31,"Clustered Harmony-corrected RNA neighborhoods and separately clustered graph embeddings for spatial-code analysis.","The RNA graph and the spatial-code graph serve different analyses."),
        "P100": (43,"Clustered RNA cells on a ten-neighbor graph built from 30 Harmony-corrected principal components.","Use the authors’ corrected coordinates and graph."),
        "P104": (32,"Recursively clustered nuclei on Harmony-corrected graphs, recomputing features to annotate 27 subclasses and 67 subtypes.","Rebuilding the graph within each class and assigning the taxonomy are separate."),
        "P161": (65,"Used leidenalg 0.8.10 with 15 neighbors at resolution 1 for RNA annotation. Repeated clustering across spatial, corrected latent and histologic neighborhood representations, including neighborhood resolution 0.3.","The installed adapter uses a later edition. Supply the corresponding graph for each representation."),
        "P167": (36,"Clustered a batch-balanced graph of CODEX protein measurements to assign cell types, followed by marker testing and gating checks.","The batch-balanced graph and marker-based typing are required."),
    },
    "louvain": {
        "P015": (3,"The Results attribute embryonic chick cell types to Louvain and marker expression. The corresponding Methods describe Leiden at 3.5.","The paper’s attribution is internally inconsistent. The Leiden resolution must not be transferred to Louvain."),
        "P039": (45,"Used Seurat FindClusters on shared-neighbor graphs for Slide-tags, method comparisons and tissue-specific subanalyses. Resolutions included 0.4 in tonsil zonation, 0.5 in CA1 and 0.8 or 1 in other analyses.","Use the tissue-specific PCA, graph and resolution for each comparison."),
        "P046": (47,"Clustered outer radial glial cell profiles with Seurat 5.4.0 after neighbor construction on 30 components, removed low-UMI clusters and repeated clustering.","The quality filter changes the graph between rounds."),
        "P051": (125,"Partitioned a scran Jaccard shared-neighbor PCA graph for human lung HD data with R igraph 2.1.1 cluster_louvain at several resolutions.","Recover the scran graph, R edition and per-run settings."),
        "P053": (48,"Clustered multiome profiles after donor correction on SCTransformed PCs, using the first 20 PCs for graph construction before subclass annotation.","Use the study’s multiome integration graph."),
        "P058": (45,"Used Seurat FindClusters at 0.5, 1, 2 and 3 for nucleus quality control and ROI-level typing.","Separate ROI inputs, filtering and type assignments must be retained."),
        "P069": (28,"Used 75 principal components for global cell clustering, obtaining 61 non-singleton groups before multiplet removal.","The paper’s singleton handling and multiplet filtering are separate."),
        "P070": (32,"Partitioned normalized Visium spots in the digit-region analysis to select spatial clusters for follow-up.","This paper used Leiden separately for single-cell classification."),
        "P085": (49,"Used Louvain on Harmony-corrected spatial proteomics principal components before one-versus-rest marker testing.","The input and clustering differ from the paper’s RNA Leiden analysis."),
        "P099": (36,"Clustered mouse brain RNA profiles and subclusters, then used Seurat Louvain on a joint-embedding UMAP for ATAC annotation and purity filtering.","Gene/exon subclustering and the ATAC label transfer require separate graphs."),
        "P134": (43,"Applied Seurat Louvain to malignant pancreatic cell profiles, including metaVIPER regulator activities to identify six regulatory states.","Use the correct activity or expression input before the study’s pseudotrajectory steps."),
        "P145": (50,"Used Seurat FindClusters at 0.5 on a shared-neighbor graph of corrected components for nucleus annotation.","Supply the corrected shared-neighbor graph."),
        "P167": (19,"Used Seurat FindClusters at 0.1, producing 19 cell clusters on the expression neighbor graph.","This use is distinct from Leiden for CODEX cell typing."),
        "P182": (19,"Clustered the fetal tissue expression atlas using Seurat Louvain after PCA of 2,000 variable genes, then assigned marker-based cell types.","The graph, marker decisions and published assignments require separate verification."),
        "P187": (10,"Clustered liver nuclei by batch on shared-neighbor graphs from 20 PCs at 0.25 to derive cell types used in ambient RNA removal.","The per-batch graphs and merged hepatocyte labels are required."),
        "P192": (16,"Clustered adipose nuclei on 30 PCs at 0.8 in KOBS and 0.5 in RYSA. Repeated RYSA clustering on Harmony components after decontamination.","The two cohorts require different preprocessing and resolutions."),
    },
    "lovd": {
        "P206": (5,"Merged APC locus-specific databases into a LOVD 3.0 reference, downloaded the May 2022 data and reconciled variant records with ClinVar for expert curation.","The historical export and original curation are required."),
        "P232": (18,"Used LOVD to supplement JAG1 control variants with two benign or likely benign and six pathogenic or likely pathogenic entries.","Use the study controls and original classifications to reproduce its ascertainment."),
    },
}
EXCLUDED = {"P206":"Database name", "P215":"Leiden University supplied cells", "P218":"Leiden University ethics oversight", "P232":"Database name"}


def census(root, papers, cache):
    verify_fixed_cohort(root,root/"docs/literature/omics-2023-2026",papers)
    found = {k:{} for k in ROLES}
    excluded = {}
    for paper in papers:
        pid = paper["paper_id"]
        raw = gzip.decompress((cache/(paper["pmcid"]+".xml.gz")).read_bytes())
        assert hashlib.sha256(raw).hexdigest()==paper["xml_sha256"]
        xml = ET.fromstring(raw)
        assert paper["doi"].lower() in [e.text.lower() for e in xml.findall("front/article-meta/article-id") if e.get("pub-id-type")=="doi"]
        body = paragraphs(xml)
        for name, pattern in dict(PATTERNS,excluded=r"\bLeiden[\s-]+(?:University|Open Variation Database)").items():
            anchors=[]
            for row in body:
                match=re.search(pattern,row["match_text"],re.I)
                if match:
                    anchors.append(dict(section=row["section"],paragraph_index=row["paragraph_index"],matched_text=match[0],
                                        paragraph_sha256=hashlib.sha256(row["text"].encode()).hexdigest()))
            if not anchors:
                continue
            if name=="excluded":
                excluded[pid]=dict(reason=EXCLUDED[pid],paragraphs=anchors)
                continue
            index,summary,scope=ROLES[name][pid]
            found[name][pid]=dict(doi=paper["doi"],pmcid=paper["pmcid"],xml_sha256=paper["xml_sha256"],
                                  primary=next(a for a in anchors if a["paragraph_index"]==index),
                                  paragraphs=anchors,use_summary=summary,scope=scope)
    assert excluded.keys()==EXCLUDED.keys() and all(found[k].keys()==ROLES[k].keys() for k in found)
    return dict(checked_papers=len(papers),roles=found,excluded_from_clustering=excluded)
