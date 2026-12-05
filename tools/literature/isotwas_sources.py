"""Recheck the complete 250-paper body-text census for seven human omics software labels."""
import gzip
import hashlib
import re
import xml.etree.ElementTree as ET

from catalog_fixed_cohort import verify_fixed_cohort
from illumina_study_catalog import paragraphs
from paper_role_publication import require

P108_CODE = "https://github.com/bhattacharya-a-bt/isotwas_manu_scripts/blob/c0e9da9da1ac5a26ccccfd5839245c8ab05e2e8c/Real%20Data/Association%20Testing/runAdultNominalAssociations.R"
P201_CODE = "https://gitlab.svi.edu.au/igr-lab/indo_splicing/-/blob/035c9cf8c55bca4aa09152ff713eb2a54125b7df/scripts/analysis_code/"
P244_CODE = "https://github.com/aomdahl/gleanr_workflow/blob/bbda8297ed2e26d11cbdb71ade1641f3989cbf31/manuscript_analyses/figure_scripts/Fig4EF_S18-S20_platelet_factor_enrichments.Rmd"
P192_GEO = ["GSE236708", "GSE269926", "GSE274778"]
P192_TABLES = "https://pmc-oa-opendata.s3.amazonaws.com/PMC11568758.1/mmc2.xlsx"
P201_TABLES = "https://pmc-oa-opendata.s3.amazonaws.com/PMC11568790.1/mmc2.zip"

# The stable paper associations and paragraph ordinals are from the individually
# checked articles. The complete primary XML hash is verified again on every run.
ROLES = {
    "isotwas": dict(paper="P108", named=[3, 4, 5, 7, 8, 9, 11, 12, 13, 14, 15, 17, 18, 19, 20, 21, 22, 23, 24, 25, 26, 27, 28, 29, 30, 31, 33, 36, 37, 38, 46, 53, 54, 58],
        role="Train cis-genetic isoform predictors and test transcript–trait associations",
        use_summary="The authors trained multivariate isoform-expression models and tested predicted expression against 15 neuropsychiatric GWASs. They used in-sample LD in the weighted burden test, followed by gene screening, isoform confirmation and permutation testing. FOCUS supplied subsequent probabilistic fine mapping.",
        scope="The 1.0.0 commands cover the per-transcript burden test, per-gene ACAT screening, within-gene confirmation and the study FDR procedure on complete supplied testing families. Model training and FOCUS have separate inputs and algorithms.",
        version_reported="1.0.0", version_evidence=dict(source="Reference 47 in the primary article and version-specific software archive",
            locator="https://doi.org/10.5281/zenodo.8322994", article_cited_concept="10.5281/zenodo.8322993"),
        method_paragraphs=[33, 36, 37, 38, 46, 53],
        author_code=dict(url=P108_CODE, lines=[197, 218], sha256="4228874cb36e626592702fd41066101fc40ca64698bcacaafc0fe1779d497dc5",
                         archive="https://doi.org/10.5281/zenodo.8323002"),
        available_inputs=["Original release vignette: three paired isoform models and LD matrices, plus schizophrenia GWAS statistics",
                          "GTEx models 10.5281/zenodo.8047940", "Developing cortex models 10.5281/zenodo.8048137",
                          "Adult cortex models 10.5281/zenodo.8048198"],
        published_comparators=["Supplementary Data 11: adult cortex isoTWAS", "Supplementary Data 13: developing cortex isoTWAS"],
        pattern=r"isoTWAS"),
    "cellect": dict(paper="P192", named=[22, 35, 36, 45], role="Estimate cell-type heritability enrichment with stratified LD-score regression",
        use_summary="CELLECT 1.3.0 used adipose cell-type specificity profiles and GWAS summary statistics for WHRadjBMI, MASLD and type 2 diabetes to estimate cell-type enrichments across three Finnish cohorts.",
        scope="Original CELLECT annotation construction and stratified LD-score regression still require qualification. Table S1 supplies the observed cell-type estimates and standard errors.",
        version_reported="1.3.0", version_evidence=dict(source="Methods paragraph 22", locator="https://github.com/perslab/CELLECT/tree/01fbc33df0be0ea2d2a7ca04f5ce470a6de33931"),
        available_inputs=P192_GEO, published_comparators=[P192_TABLES + " (Table S1)"], pattern=r"CELLECT(?:[-.]LDSC)?"),
    "cellex": dict(paper="P192", named=[22], role="Estimate gene-expression specificity by adipose cell type",
        use_summary="The authors used CELLEX on annotated subcutaneous-adipose single-nucleus counts from CRYO-Twin, KOBS and RYSA to obtain gene-by-cell-type expression specificity estimates for CELLECT.",
        scope="All three deposits supply counts and CellType labels. The version and precise filtering used for the study are unspecified. The original CELLEX specificity calculation awaits qualification.",
        version_reported=None, version_evidence=None, available_inputs=P192_GEO,
        published_comparators=["Table S1 gives downstream CELLECT enrichment estimates."], pattern=r"CELLEX"),
    "dexseq": dict(paper="P201", named=[12], role="Test differential isoform usage between Indonesian populations",
        use_summary="The authors applied DEXSeq to transcripts within genes in pairwise population comparisons. Their IST_DEX helper fit a differential-usage model after filtering and abundance adjustment and selected switches by isoform-fraction difference and adjusted P value.",
        scope="The DEXSeq version is unreported. Model fitting remains pending. The deposited switch tables can check selected results, while the original participant inputs require access.",
        version_reported=None, version_evidence=None,
        author_code=dict(url=P201_CODE+"ISA/IsoformSwitchingAnalysis.R", lines=[487, 514], additional_lines=[682],
                         sha256="3941afe2792b23b19b91c619fcf053dcfd0fb716ee2da2a370cc3db3a1bca1a0"),
        available_inputs=["Controlled study EGAS00001003671", "Public analysis code"],
        published_comparators=[P201_TABLES + " (Data S1)"], pattern=r"DEXSeq"),
    "suppa2": dict(paper="P201", named=[8, 9, 21, 45], role="Generate annotated splicing events and compute sample-wise PSI from transcript TPM",
        use_summary="The authors used SUPPA2 to generate events from Ensembl GRCh38 release 110 and calculate percent spliced in from Salmon 1.9.0 transcript TPM. They subsequently adjusted PSI for study covariates with fractional regression and selected events by absolute change and FDR.",
        scope="The released script uses SUPPA 2.3. Event generation and PSI calculation remain pending. The Figshare deposit contains sQTL test results, while the original per-sample analyses refer to study expression inputs.",
        version_reported="2.3", version_evidence=dict(source="Executable path in the authors' preliminary event script, lines 4 and 7",
            locator=P201_CODE + "Differential_AS/SUPPA2_prelim_run.sh#L4"),
        author_code=dict(url=P201_CODE+"Differential_AS/SUPPA2_prelim_run.sh", lines=[4, 7],
                         sha256="2871e41620470f21b018d726244f75a1a7dc114e9c893ddbe93430fdcd3cf8f2"),
        available_inputs=["Public Ensembl release 110 annotation", "Controlled study EGAS00001003671", "Public analysis code"],
        published_comparators=[P201_TABLES + " (Data S1)", "Figshare project 204111 (downstream sQTL results)"], pattern=r"SUPPA2?"),
    "dupradar": dict(paper="P182", named=[12], role="Evaluate duplicate reads in bulk human cartilage RNA-seq",
        use_summary="The Methods jointly credit Picard and dupRadar in the optical-duplicate marking step of the RNA-seq workflow. dupRadar uses alignments with duplicate flags to assess duplication as a function of expression. The paper leaves the division of commands unspecified.",
        scope="Original per-gene duplicate counts and expression-dependent QC await qualification. The original RNA-seq inputs are controlled and the technical-covariate workbook omits duplicate-marked alignments.",
        version_reported=None, version_evidence=None, available_inputs=["EGAD00001005215", "EGAD00001003355", "EGAD00001001331"],
        published_comparators=["https://pmc-oa-opendata.s3.amazonaws.com/PMC11639091.1/mmc2.xlsx (sample characteristics and technical covariates)"],
        pattern=r"dupRadar"),
    "ashr": dict(paper="P244", named=[47], role="Perform Bayesian shrinkage of conditional enrichment log odds ratios",
        use_summary="The authors supplied conditional Fisher log odds ratios and their maximum-likelihood standard errors to ashr::ash for platelet and Panglao enrichments. Their figure code used the posterior probability of positive enrichment and local false sign rate.",
        scope="The study version is unreported. The released manuscript code names the two input tables, which were absent from the public result ZIP. The fitted ashr model and its posterior probabilities await qualification.",
        version_reported=None, version_evidence=None,
        author_code=dict(url=P244_CODE, lines=[332, 349], sha256="b70432d55db2b03e184bf035b26de8850521a1d72ad945fb3501932bc233205f"),
        available_inputs=["Figure source code", "https://doi.org/10.5281/zenodo.15190916 (other published results)"],
        published_comparators=["Figure S20 and its source R Markdown", "Supplemental data tables contain separate LDSC estimates and Enrichr enrichments"],
        pattern=r"ashr"),
}


def census(root, data, papers, cache):
    verify_fixed_cohort(root, root / data, papers)
    roles = {tid: {} for tid in ROLES}
    patterns = {tid: re.compile(r"(?<![A-Za-z0-9_])(?:" + role["pattern"] + r")(?![A-Za-z0-9_])", re.I)
                for tid, role in ROLES.items()}
    for paper in papers:
        pid = paper["paper_id"]
        raw = gzip.decompress((cache / (paper["pmcid"] + ".xml.gz")).read_bytes())
        require(hashlib.sha256(raw).hexdigest() == paper["xml_sha256"], "Changed frozen XML: " + pid)
        doc = ET.fromstring(raw)
        rows = list(paragraphs(doc))
        for tid, spec in ROLES.items():
            anchors = []
            for row in rows:
                match = patterns[tid].search(row["match_text"])
                if match:
                    anchors.append(dict(paragraph_index=row["paragraph_index"], section=row["section"],
                                        paragraph_sha256=hashlib.sha256(row["text"].encode()).hexdigest(), matched_text=match[0]))
            expected = spec["named"] if pid == spec["paper"] else []
            require([a["paragraph_index"] for a in anchors] == expected, "Named context changed: " + pid + "/" + tid)
            if anchors:
                if tid == "isotwas":
                    ref = "".join(doc.findall(".//ref-list/ref")[46].itertext()).casefold()
                    require("isotwas v1.0.0" in ref and "10.5281/zenodo.8322993" in ref, "Software reference 47 differs")
                if tid == "cellect":
                    require(any("v.1.3.0" in r["text"] for r in rows if r["paragraph_index"] == 22), "CELLECT edition differs")
                roles[tid][pid] = dict(pmcid=paper["pmcid"], doi=paper["doi"], xml_sha256=paper["xml_sha256"],
                    review_disposition="direct", named_paragraphs=anchors, **{k: v for k, v in spec.items() if k not in ("paper", "named", "pattern")})
    require(all(len(group) == 1 for group in roles.values()), "Expected seven direct paper-tool associations")
    return dict(checked_papers=len(papers), full_cohort_census={tid: pat.pattern for tid, pat in patterns.items()}, roles=roles)
