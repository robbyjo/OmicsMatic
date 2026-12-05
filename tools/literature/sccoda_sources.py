"""Verify the complete scCODA and CIBERSORT(x) source census in the frozen 250 papers."""
import gzip
import hashlib
import re
import xml.etree.ElementTree as ET

from catalog_fixed_cohort import verify_fixed_cohort
from illumina_study_catalog import paragraphs
from paper_role_publication import require

PATTERNS = {
    "sccoda": re.compile(r"(?<![a-z0-9_])sc[-_ ]?coda(?![a-z0-9_])", re.I),
    "cibersort": re.compile(r"(?<![a-z0-9_])ciber[-_ ]?sort(?:[-_ ]?x)?(?![a-z0-9_])", re.I),
}
P046_CODE = ("https://github.com/enrach21/3D-Epigenome-of-Glial-Cell-Types-in-Developing-Human-Cortex-Scripts/blob/"
             "353b9a93ec420b20c7cf2e2f3949e36759a3af04/Fig3/scRNA-seq/scCODA.py#L60-L78")
SOURCE_DATA = {
    "sccoda": {
        "P046": dict(named=[48], edition="0.1.9", reported_name="scCODA",
                     primary=48, paper_code=P046_CODE, inputs="Supplementary Table 7, Tab7_5 counts and Tab7_3 cell labels",
                     role="Detect changes in cell-type distributions",
                     scope="The released script fits two separate Condition contrasts and leaves the reference cell type at its default. "
                           "The authors' explicit reference examples are comments. The random seed is unreported."),
        "P225": dict(named=[9], edition=None, reported_name="scCODA", primary=9,
                     inputs="Table 3 donor counts by cell type, Table 1 diagnoses and Table 2 independent group totals",
                     role="Test changes in cellular composition in dup15q brain",
                     scope="Public donor counts support a new analysis. The authors leave the software release, formula, covariate baseline, "
                           "reference cell type, sampling seed and effect-selection cutoff unspecified."),
    },
    "cibersort": {
        "P046": dict(named=[31,74,80], edition=None, reported_name="CIBERSORTx", primary=31,
                     inputs="Bulk developing cortex RNA libraries quantified with RSEM and tximport, matched single-cell RNA-seq reference",
                     role="Estimate cell fractions in developing human cortex bulk RNA libraries",
                     use_summary="The authors used CIBERSORTx to estimate relative cell fractions in bulk vRG, oRG, OPC and MG libraries. "
                                 "They used matching single-cell RNA data for the reference, B-mode batch correction and 100 permutations.",
                     scope="CIBERSORTx bulk deconvolution with a study-specific cell-type reference remains pending."),
        "P148": dict(named=[22,31,58], edition=None, reported_name="CIBERSORTx", primary=58,
                     inputs="GENCODE v43lift37 bulk human colorectal tumor expression and LM22 immune-cell signature matrix",
                     role="Estimate immune-cell composition of bulk human colorectal tumors",
                     use_summary="The authors used CIBERSORTx with the LM22 reference to infer 22 immune-cell fractions from colorectal tumor RNA. "
                                 "They ran B-mode, disabled quantile normalization and retained samples with a CIBERSORTx P value below 0.05.",
                     scope="CIBERSORTx LM22 bulk deconvolution remains pending. The P-value cutoff filters samples for downstream analysis."),
    }
}


def census(root, data, papers, cache):
    verify_fixed_cohort(root, root/data, papers)
    roles = {tid: {} for tid in PATTERNS}
    for paper in papers:
        pid = paper["paper_id"]
        raw = gzip.decompress((cache/(paper["pmcid"]+".xml.gz")).read_bytes())
        require(hashlib.sha256(raw).hexdigest() == paper["xml_sha256"], "Changed frozen article: "+pid)
        body = list(paragraphs(ET.fromstring(raw)))
        for tid, pattern in PATTERNS.items():
            spec = SOURCE_DATA[tid].get(pid, {})
            anchors = []
            for row in body:
                match = pattern.search(row["match_text"])
                if match:
                    anchors.append(dict(paragraph_index=row["paragraph_index"], section=row["section"],
                                        matched_text=match[0], paragraph_sha256=hashlib.sha256(row["text"].encode()).hexdigest()))
            require([a["paragraph_index"] for a in anchors] == spec.get("named",[]), "Unexpected named contexts: "+tid+"/"+pid)
            if not anchors:
                continue
            use, = [u for u in paper["tools"] if u["tool_id"] == tid]
            primary, = [a for a in anchors if a["paragraph_index"] == spec["primary"]]
            require(use["evidence_paragraph_sha256"] == primary["paragraph_sha256"]
                    and primary["matched_text"].lower() == spec["reported_name"].lower(), "Primary study source changed")
            if spec["edition"]:
                text, = [r["text"] for r in body if r["paragraph_index"] == spec["primary"]]
                require(spec["edition"] in text, "Wrong source version")
            roles[tid][pid] = dict(doi=paper["doi"], pmcid=paper["pmcid"], xml_sha256=paper["xml_sha256"],
                                   review_disposition="direct", version_reported=spec["edition"], primary=primary,
                                   named_paragraphs=anchors, use_summary=spec.get("use_summary",use["use_summary"]),
                                   **{k:v for k,v in spec.items() if k not in ("named","edition","primary","use_summary")})
    require(all(roles[k].keys() == SOURCE_DATA[k].keys() for k in PATTERNS), "Incomplete paper census")
    return dict(checked_papers=len(papers), full_cohort_census={k:v.pattern for k,v in PATTERNS.items()}, roles=roles)
