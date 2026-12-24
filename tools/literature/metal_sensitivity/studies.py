"""Check pinned PMC XML for METAL methods and study-specific exclusions.

Positions are one-based in JATS body//p order, including captions. The
paragraph digest covers itertext joined without a delimiter, with runs of
whitespace collapsed to single spaces. No source paragraphs are emitted.
"""
import argparse
import hashlib
import json
from pathlib import Path
import xml.etree.ElementTree as ET


# Roles distinguish methods explicitly attributed to METAL from the
# downstream use of restricted summary statistics and other software.
STUDIES = {
    "P077": (
        "PMC12807864", "10.1038/s41588-025-02397-7",
        "68ca7d0b77d5a1c671107d21528f81ce2fa1d49019ad2df6ff6cf287767d34b7",
        "Aortic stenosis. METAL used effective sample sizes and overlap correction.",
        "The Mendelian randomization outcome omitted UK Biobank and used the pre-MTAG analysis.",
        "An earlier contributing GWAS included UK Biobank. Dropping the explicit UK Biobank file alone cannot establish independence.",
        [
            (59, "metal", "Aortic stenosis", "METAL (v2020-05-05)", "effective-sample-size weighting",
             "sample-overlap correction", "also incorporated UK Biobank data"),
            (32, "outcome_exclusion", "Mendelian randomization", "METAL meta-analysis",
             "excluding the UK Biobank", "no MTAG"),
        ],
    ),
    "P090": (
        "PMC11631752", "10.1038/s41588-024-01952-y",
        "02d7324ce0ef727ade8cf4906f5b89ef8910eb22a01d48fa5c9ef03830858590",
        "Dilated cardiomyopathy. METAL combined cohort estimates by fixed-effect inverse variance weighting.",
        "The scoring analysis used a DCM GWAS without UK Biobank and subsequent MTAG.",
        "The restricted GWAS and subsequent MTAG are distinct steps. A cohort exclusion alone does not reproduce the scores.",
        [
            (28, "metal", "METAL v.2020-05-05", "inverse-variance weighted fixed-effect model"),
            (46, "scoring_exclusion", "PRS-CS", "DCM GWAS that excluded the UKB cohort", "subsequent MTAG"),
        ],
    ),
    "P125": (
        "PMC12695632", "10.1038/s41588-025-02396-8",
        "de3e59462cf22b3d65cc08b2a1a99bc6d4df47a9da9a5849ca84e732ef935aa3",
        "METAL SCHEME STDERR pooled the broad, early-onset and late-onset depression GWAS separately.",
        "The subtype polygenic scores used leave-one-out GWAS statistics for each target cohort.",
        "The article does not specify every leave-one-out METAL run. The score associations used metafor. The MR analyses retained possible overlap.",
        [
            (24, "metal", "fixed-effects meta-analysis in METAL", "SCHEME STDERR", "broad MDD", "eoMDD", "loMDD"),
            (15, "leave_one_out", "eoMDD and loMDD", "PRS using leave-one-out (LOO) GWAS", "each cohort"),
            (34, "score_associations", "LOO GWAS", "MDD subtypes", "R package metafor"),
            (31, "mr_exception", "MR", "not able to remove potential sample overlap",
             "LOO analyses would leave the exposure GWAS underpowered"),
        ],
    ),
    "P136": (
        "PMC11525193", "10.1038/s41588-024-01913-5",
        "7daf4391c4f89b38930128e04a2198eb1a3d2558b7b470cf7fb27423da254c3f",
        "METAL used fixed-effect inverse variance weighting by quantitative phenotype. X chromosome analyses pooled sex-specific results.",
        "The strata reflect phenotype availability and sex on chromosome X.",
        "The additional Japanese dataset covered 26 traits. Do not require the same contributing cohorts for all 63 traits or infer leave-one-out analysis.",
        [
            (3, "phenotype_availability", "63 quantitative traits", "26 traits in another Japanese dataset"),
            (38, "metal", "quantitative phenotypes", "METAL software", "inverse-variance-weighted fixed-effect"),
            (38, "sex_strata", "X chromosome", "males and females were tested separately", "METAL47"),
        ],
    ),
    "P150": (
        "PMC11549047", "10.1038/s41588-024-01933-1",
        "4c0034dab25c088fac21ec8e9ce629d76f79665046059e36bd7053bab6777f91",
        "METAL combined hypertension (FinnGen and UK Biobank) and type 2 diabetes (FinnGen, MVP and Vujkovic et al.) in separate fixed-effect analyses.",
        "The UK Biobank-excluded T2D analysis used FinnGen and MVP. The restricted summary statistics supported PRS, PRS-PheWAS and two-sample MR.",
        "The text does not specify the METAL weighting option or an equivalent two-input restricted hypertension analysis.",
        [
            (55, "metal", "fixed-effects meta-analysis of T2D and HTN using METAL",
             "FinnGen and UKB", "FinnGen, MVP and Vujkovic"),
            (55, "t2d_exclusion", "UKB-excluded cohort", "T2D-specific meta-analysis using FinnGen and MVP"),
            (54, "downstream_use", "avoid sample overlap", "PRS analyses, PRS-PheWAS and TSMR"),
        ],
    ),
    "P162": (
        "PMC13447099", "10.1038/s41588-026-02704-w",
        "1f1d4b8eb03a53709a11d3296915ed22763c2cc953b307cbdb5bdc31a925adb5",
        "Hashimoto\u2019s thyroiditis. METAL used fixed-effect inverse variance weighting across ancestries, by sex and for European ancestry.",
        "Each analysis applied its own sample size denominator for the 75% coverage requirement.",
        "The ten-cohort overall design does not establish membership for each stratum or a leave-one-out schedule.",
        [
            (3, "phenotype", "Hashimoto\u2019s thyroiditis", "ten cohorts", "METAL21"),
            (44, "metal", "multi-ancestry, sex-specific and European ancestry-specific",
             "inverse variance-weighting", "fixed-effect model", "METAL software"),
            (44, "coverage", "MAF > 1%", "at least 75%", "sex/ethnicity stratified"),
        ],
    ),
    "R035": (
        "PMC12119359", "10.1038/s41586-025-08771-z",
        "291633c64026113423643d10c2c471846c0c0dc3a6105f8e47f063485476dce3",
        "Osteoarthritis. METAL used fixed-effect inverse variance weighting for 11 distinct phenotypes and separately by ancestry.",
        "The plasma pQTL colocalization comparison used osteoarthritis summary statistics without the UK Biobank datasets.",
        "The paper attributes the random-effects sensitivity analysis to METASOFT. Colocalization used coloc. These steps require separate tools.",
        [
            (49, "metal", "fixed-effect inverse-variance-weighted", "METAL52", "11 osteoarthritis phenotypes"),
            (56, "ancestry_strata", "METAL in five ancestry groups separately", "RE2", "METASOFT"),
            (64, "colocalization_exclusion", "osteoarthritis phenotypes", "excluding the UK Biobank datasets",
             "plasma pQTL", "coloc"),
        ],
    ),
}


def verify(source, paper):
    pmcid, doi, expected, method, design, limitation, anchors = STUDIES[paper]
    data = (source / (paper + ".xml")).read_bytes()
    digest = hashlib.sha256(data).hexdigest()
    if digest != expected:
        raise ValueError(f"{paper} XML SHA-256 mismatch. Restore the pinned PMC version.")
    root = ET.fromstring(data)
    version = pmcid + ".1"
    for kind, value in (("pmcid", pmcid), ("pmcid-ver", version), ("doi", doi)):
        ids = root.findall(f"./front/article-meta/article-id[@pub-id-type='{kind}']")
        if len(ids) != 1 or ids[0].text != value:
            raise ValueError(f"{paper} unexpected {kind} identity")
    if root.get("article-type") != "research-article":
        raise ValueError(f"{paper} unexpected article type")
    paragraphs = root.findall("./body//p")
    checks = []
    for position, role, *terms in anchors:
        if not 1 <= position <= len(paragraphs):
            raise ValueError(f"{paper} missing paragraph {position}")
        text = " ".join("".join(paragraphs[position - 1].itertext()).split())
        if not all(term in text for term in terms):
            raise ValueError(f"{paper} failed {role} check at paragraph {position}")
        checks.append(dict(position=position, role=role, sha256=hashlib.sha256(text.encode()).hexdigest()))
    return dict(paper_id=paper, pmcid=pmcid, doi=doi, version=1, sha256=digest,
                url=f"https://pmc-oa-opendata.s3.amazonaws.com/{version}/{version}.xml",
                method=method, design=design, limitation=limitation, checks=checks,
                verified=True, study_reproduced=False)


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--source", type=Path, required=True, help="Directory containing the seven PAPER_ID.xml files")
    args = parser.parse_args()
    try:
        result = [verify(args.source, paper) for paper in STUDIES]
    except (OSError, ET.ParseError, ValueError) as exc:
        parser.error(str(exc))
    print(json.dumps(result, indent=2))


if __name__ == "__main__":
    main()
