"""Verify named primary and supplement-backed roles for four P225 companion programs."""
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
from supplementary_pdf_evidence import describe, verify

DIR = "docs/literature/infercnv/"
SOURCE = DIR + "COMPANION-ROLES.json"
PDF_URL = "https://pmc-oa-opendata.s3.amazonaws.com/PMC11339625.1/mmc1.pdf"
PREFIX = r"(?<![A-Za-z0-9_])"
SUFFIX = r"(?![A-Za-z0-9_])"
DEFINITIONS = {
    "ngchm": ("NGCHM", r"(?<!infercnv-)(?:NG[- ]?CHM(?:-R|R)?|Next[- ]Generation Clustered Heat[ -]?Maps?)",
              "Next-generation clustered heat-map creation and interactive inspection",
              "Generate and open an original .ngchm export with a matched viewer to validate this workflow."),
    "infercnvngchm": ("infercnvNGCHM", r"infercnv[-_. ]*NG[-_ ]?CHM",
                      "Convert inferCNV analysis output into NGCHM visualization files",
                      "Validate the original converter on an inferCNV result and compare its exported matrix and annotations."),
    "bionano-solve": ("Bionano Solve", r"Bio[- ]?nano(?:\s+Genomics)?[\s_.-]+Solve",
                      "Optical genome map alignment, assembly, and structural and copy-number variant calling",
                      "Qualify the study release on optical-map input with matching reference and mask files."),
    "bionano-access": ("Bionano Access", r"Bio[- ]?nano(?:\s+Genomics)?[\s_.-]+Access",
                       "Review and filter optical-map variant calls in Bionano Access",
                       "Compare a study-version Access project, applied filters and exported calls to the original reviewed output.")
}
PATTERNS = {k:re.compile(PREFIX + "(?:" + v[1] + ")" + SUFFIX, re.I) for k,v in DEFINITIONS.items()}
EXPECTED = {"ngchm":{"P225":[10]}, "infercnvngchm":{"P225":[10]},
            "bionano-solve":{"P082":[51,64,71],"P225":[]}, "bionano-access":{"P082":[64,71],"P225":[]}}
P225 = {
    "ngchm": ("0.13.0", "The authors used NGCHM 0.13.0 alongside the infercnvNGCHM adapter to produce clustered heat-map files and inspected the data in the NGCHM interactive viewer. The reported version belongs to the R package. The viewer version is unspecified."),
    "infercnvngchm": ("0.1.1", "The authors used the infercnvNGCHM 0.1.1 R adapter with NGCHM to generate interactive heat-map files from inferCNV data."),
    "bionano-solve": ("3.6.1", "Bionano Solve 3.6.1 analyzed optical maps from human postmortem brain. The rare-variant pipeline aligned molecules to GRCh38 and realigned consensus maps. A separate de novo assembly used downsampled molecules to build haplotype maps. Reference coverage supported copy-number assessment in both workflows."),
    "bionano-access": ("1.6.1", "The authors reviewed optical-map results in Bionano Access 1.6.1, applied masks for difficult GRCh38 regions, filtered calls by prevalence in healthy controls and event-type confidence, then curated the remaining events.")
}
P082 = {
    "bionano-solve": ("3.7", "The study used the Bionano Solve rare-variant analysis on leukemia optical maps. Molecules and consensus maps were aligned to GRCh38. Normalization against healthy controls, segmentation and normalized label coverage supported fractional somatic copy-number analysis."),
    "bionano-access": ("1.7.1", "The study lists Bionano Access 1.7.1 in its software inventory. Its methods attribute optical-map alignment and fractional copy-number analysis to Bionano Solve. The authors do not specify which Access screens, filters or exports they used.")
}
PACKAGE_METADATA = {
    "ngchm": {"R_package":"NGCHM", "source_url":"https://raw.githubusercontent.com/MD-Anderson-Bioinformatics/NGCHM-R/db0f9ff57800e8126dec95297b0006b8a15a069c/DESCRIPTION", "sha256":"c2271fb36455cd75964a9ee98926820bc1957fbbe72251ca826dcd298a7bc160", "declared_version":"0.13.0", "viewer":"https://github.com/MD-Anderson-Bioinformatics/NG-CHM"},
    "infercnvngchm": {"R_package":"infercnvNGCHM", "source_url":"https://raw.githubusercontent.com/broadinstitute/infercnvNGCHM/944f2658516d8a695d28d6a18e2c579e3522e398/DESCRIPTION", "sha256":"c35aecccdf3a8cfe9e83b4790ae0355250974a7dae66bd5e6bfa3e734eb494b1", "declared_version":"0.1.1"}
}


def sources(papers, cache, pdf):
    record = {k:{} for k in DEFINITIONS}
    for paper in papers:
        raw = gzip.decompress((cache / (paper["pmcid"]+".xml.gz")).read_bytes())
        if hashlib.sha256(raw).hexdigest() != paper["xml_sha256"]:
            raise ValueError("Fixed primary article changed: " + paper["pmcid"])
        pid = paper["paper_id"]
        article = ET.fromstring(raw)
        rows = list(paragraphs(article))
        for tid, pattern in PATTERNS.items():
            anchors = [dict(paragraph_index=r["paragraph_index"], section=r["section"],
                            paragraph_sha256=hashlib.sha256(r["text"].encode()).hexdigest(), matched_text=m[0])
                       for r in rows if (m := pattern.search(r["match_text"]))]
            if [a["paragraph_index"] for a in anchors] != EXPECTED[tid].get(pid, []):
                raise ValueError("Named primary roles changed: " + pid + "/" + tid)
            if pid not in EXPECTED[tid]:
                continue
            version, summary = (P225 if pid=="P225" else P082)[tid]
            name, _, role, scope = DEFINITIONS[tid]
            data = {"role":role, "use_summary":summary, "scope":scope, "version_reported":version,
                    "review_disposition":"direct", "named_paragraphs":anchors,
                    **{k:paper[k] for k in ("doi","pmcid","xml_sha256")}}
            if anchors:
                data["primary"]=anchors[0]
                data["evidence_source_kind"]="primary-jats"
            else:
                ev = describe(pdf, PDF_URL, 1, 15, name)
                if (ev["source_identity"]["sha256"] != "51b8ce65fb55d295df5fc868c8dcf705761b34672dc7c4e66b26415b2cea7135" or
                    ev["page_text_sha256"] != "9d679f94125671b0f16d49c7ed5b7b3c7cfbfdbe64c2444b081fd9ca969245c7"):
                    raise ValueError("Published P225 supplemental methods page changed")
                data.update(evidence_source_kind="supplementary-pdf", evidence_pdf=ev,
                            primary={"section":"Supplemental methods / Optical mapping, Document S1, physical PDF page 15"})
            record[tid][pid]=data
    result = {"checked_papers":len(papers), "roles":record, "p225_pdf_recovery":DIR+"P225-REFERENCE-GCS.json",
              "upstream_identity_metadata":PACKAGE_METADATA,
              "upstream_identity_scope":"The two historical DESCRIPTION files identify the published versions. The study did not identify a Git revision. The separately deployed interactive viewer is included in the NGCHM family and its version is unreported.",
              "optical_mapping_software":"https://bionano.com/software-and-data-analysis-support-materials/",
              "coverage":"Four source-reviewed labels. Qualification of inferCNV or the published figures gives no implementation credit to these programs."}
    verify_roles(papers, cache, result, PATTERNS)
    for tid in ["bionano-solve", "bionano-access"]:
        verify(record[tid]["P225"]["evidence_pdf"], pdf)
    return result


if __name__ == "__main__":
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument("--xml-cache",required=True,type=Path)
    p.add_argument("--p225-supplement",required=True,type=Path)
    p.add_argument("--write",action="store_true")
    a=p.parse_args()
    result=sources(json.loads((ROOT/"docs/literature/omics-2023-2026/papers.json").read_bytes()),a.xml_cache,a.p225_supplement)
    target=ROOT/SOURCE
    if a.write:
        target.write_text(json.dumps(result,indent=2,ensure_ascii=False)+"\n",encoding="utf-8",newline="\n")
    elif json.loads(target.read_bytes())!=result:
        raise ValueError("Companion roles differ from archived sources")
    print("Verified 250 primary articles and the supplemental optical-map methods, four labels and six uses.")
