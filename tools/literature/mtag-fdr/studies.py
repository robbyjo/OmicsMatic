"""Verify MTAG sample-size and maxFDR claims in versioned, public JATS XML."""
import hashlib
import re
import urllib.request
import xml.etree.ElementTree as ET


PAPERS = {
    "P077": ("PMC12807864", "10.1038/s41588-025-02397-7",
             "68ca7d0b77d5a1c671107d21528f81ce2fa1d49019ad2df6ff6cf287767d34b7"),
    "P088": ("PMC11631763", "10.1038/s41588-024-01975-5",
             "eca555c862aaec7bb1047da71824b51aa744f6bebf8361a3f1f598c6c8db5827"),
    "P090": ("PMC11631752", "10.1038/s41588-024-01952-y",
             "02d7324ce0ef727ade8cf4906f5b89ef8910eb22a01d48fa5c9ef03830858590"),
    "R048": ("PMC11179256", "10.1016/j.ajhg.2024.04.009",
             "78af92565097a7e1418799956235c28f67c6412c234515ef388e3f0810bfdaf2"),
}


def article(key):
    pmcid, doi, digest = PAPERS[key]
    url = f"https://pmc-oa-opendata.s3.amazonaws.com/{pmcid}.1/{pmcid}.1.xml"
    with urllib.request.urlopen(url, timeout=90) as src:
        raw = src.read()
    if hashlib.sha256(raw).hexdigest() != digest:
        raise ValueError(f"{key} source changed. Review the pinned XML before interpreting results.")
    tree = ET.fromstring(raw)
    ids = {node.get("pub-id-type"): node.text for node in tree.findall("./front/article-meta/article-id")}
    if ids.get("pmcid-ver") != pmcid + ".1" or ids.get("doi") != doi:
        raise ValueError(f"{key} article identity mismatch")
    paragraphs = [" ".join("".join(p.itertext()).split()) for p in tree.findall("./body//p")]
    anchors = []

    def verify(n, *patterns):
        for pattern in patterns:
            if n > len(paragraphs) or not re.search(pattern, paragraphs[n - 1]):
                raise ValueError(f"{key} review body paragraph {n} for {pattern!r}")
        anchors.append(n)
        return paragraphs[n - 1]

    report = dict(pmcid=pmcid, doi=doi, url=url, sha256=digest, paragraphs=anchors)
    return report, verify, paragraphs


def valve():
    r, verify, _ = article("P077")
    results = verify(15, "effective sample size", "maxFDR", "upper bound")
    verify(16, "90 for AVA, 88 for mean gradient and 95 for peak velocity",
           "134 unique loci", "92 in the METAL.*134 post-MTAG", "166 distinct loci",
           "32 loci were associated only")
    verify(19, "102 were associated.*at least one valve measurement")
    verify(59, "METAL.*sample-overlap correction", "twice the harmonic mean")
    verify(60, r"MTAG \(v1\.0\.8\).*default settings.*four-way", "REGENIE",
           "maxFDR.*also computed")
    traits = ("peak velocity", "mean gradient", "AVA", "aortic stenosis")
    names = "(" + "|".join(traits) + ")"
    sizes = {name: int(n.replace(",", "")) for n, name in
             re.findall(r"n = ([\d,]+) for " + names, results)}
    fdr = {name: float(p) for p, name in re.findall(r"(0\.\d+) for " + names, results)}
    if (sizes != dict(zip(traits, (96385, 98645, 77183, 205483))) or
            fdr != dict(zip(traits, (0.015, 0.014, 0.012, 0.003)))):
        raise ValueError("P077 review traits, sample sizes and maxFDR in body paragraph 15")
    r.update(version="1.0.8", max_fdr=fdr, effective_n=sizes,
             method="Four-way defaults for three REGENIE valve traits and stenosis meta-analysis. "
                    "The authors separately state they computed maxFDR. No grid settings given here.",
             n_definition="Reported post-MTAG effective N by trait. Prior METAL weighting used twice "
                          "the harmonic mean of cohort cases and controls with overlap correction.",
             loci=dict(AVA=90, mean_gradient=88, peak_velocity=95, valve_union=134,
                       stenosis_before=92, stenosis_after=134, shared=102, stenosis_only=32, union=166))
    return r


def dcm_three():
    r, verify, _ = article("P088")
    verify(4, "9,365 cases and 946,368 controls", "38 distinct loci")
    verify(7, "36,083 UKB", r"Ecc.*0\.75.*LVESVi.*0\.7 with DCM", "65 significant loci, 50")
    verify(32, r"MTAG \(v\.1\.0\.8\)", "Per SNP effective sample sizes",
           re.escape("nsnp-eff=1/(2×MAF×(1−MAF)×(s.e.2))"), r"rg > 0\.7 \(Ecc and LVESVi\)",
           "GWAS-DCM, Ecc GWAS and LVESVi GWAS.*default parameters",
           "increase in effective sample size of approximately 73%",
           r"maximum false-discovery rate.*0\.03", "P < 5 × 10−8", "two-sided")
    r.update(version="1.0.8", max_fdr={"DCM": 0.03}, gwas_cases=9365, gwas_controls=946368,
             imaging_n=36083, imaging_rg=dict(Ecc=0.75, LVESVi=0.7), effective_n_increase_percent=73,
             n_definition="Per-SNP effective N = 1/(2*MAF*(1-MAF)*SE^2). Approximate 73% gain "
                          "in DCM effective N. Neither absolute N nor mean input N follows from this gain.",
             method="DCM, Ecc and LVESVi under defaults. Two-sided P < 5e-8.",
             caution="Results give LVESVi rg of 0.7 against a Methods rule of rg > 0.7. "
                     "Printed precision cannot resolve inclusion.",
             loci=dict(gwas=38, mtag=65, previously_unpublished_for_dcm=50))
    return r


def dcm_four():
    r, verify, _ = article("P090")
    verify(4, "26 genomic loci", "1% false discovery rate", r"P < 2\.2 × 10−6")
    verify(7, "36,203 participants", r"LVESV.*0\.73.*circumferential strain.*0\.71.*LVEF.*−0\.70",
           "Fifty-eight sentinel variants at 54 loci", "P < 5 × 10−8", "18 loci.*FDR < 1%")
    verify(27, "14,256 cases and 1,199,156 controls")
    verify(28, "36,083 unrelated participants", "LDSC", re.escape("(|rg| > 0.7)"),
           r"mtag v\.1\.0\.8", r"maximum FDR.*2\.7%")
    verify(29, "SumHer", "effective sample size assuming equal numbers")
    r.update(version="1.0.8", max_fdr={"DCM": 0.027}, gwas_cases=14256, gwas_controls=1199156,
             imaging_n=dict(results=36203, methods=36083),
             imaging_rg=dict(LVESV=0.73, global_circumferential_strain=0.71, LVEF=-0.70),
             n_definition="Imaging cohort counts differ. Equal-case-control effective size is "
                          "described for SumHer heritability estimation. No MTAG N inferred.",
             method="DCM and three cardiac imaging traits after LDSC screening. The 1% GWAS FDR "
                    "threshold (P < 2.2e-6) is separate from MTAG maxFDR of 2.7%.",
             caution="LVEF rg is printed as -0.70 against |rg| > 0.7. Retain the listed traits.",
             loci=dict(gwas=26, mtag=54, mtag_sentinels=58, mtag_outside_gwas_fdr=18))
    return r


def ibd():
    r, verify, paragraphs = article("R048")
    verify(14, "7,022.*14,044.*28,088.*3,158", "20/80, 40/60, and 50/50",
           "162 genetic architecture scenarios", "20 replicates", r"PLINK.*mtag\.py.*RapidoPGS")
    verify(17, "4,647 and 5,400 UC and CD.*10,308 shared controls")
    verify(32, "lFDR", "area under the receiver operating characteristic curve")
    verify(36, "MTAG.*PRS-CS", "1,181/2,896 and 1,909/2,764", "squared correlation")
    verify(37, "MTAG by ∼11% and 39% for CD and UC")
    if any(re.search(r"max(?:imum)?[\s-]*(?:FDR|false[\s-]*discovery)", p, re.I) for p in paragraphs):
        raise ValueError("R048 reassess maxFDR claim")
    r.update(version=None, max_fdr={}, simulation_n=[7022, 14044, 28088],
             simulation_holdout=3158, simulation_splits=["20/80", "40/60", "50/50"],
             main_scenarios=162, replicates=20,
             training=dict(CD_cases=5400, UC_cases=4647, shared_controls=10308),
             validation=dict(CD_cases=1181, CD_controls=2896, UC_cases=1909, UC_controls=2764),
             method="PLINK summaries to mtag.py in simulations. MTAG is a comparator for PRS-CS in IBD. "
                    "Reported shaPRS gain over MTAG is about 11% for CD and 39% for UC.",
             n_definition="Simulation totals precede splitting. IBD training counts share controls. "
                          "Independent validation counts do not define MTAG input N.",
             caution="No explicit maxFDR in the body. Local FDR concerns shaPRS heterogeneity. "
                     "Figure 2B describes ROC AUC while the results text describes squared correlation.")
    return r


def audit():
    """Return published claims and their provenance, with maxFDR expressed as fractions."""
    return dict(P077=valve(), P088=dcm_three(), P090=dcm_four(), R048=ibd(),
                limits="Reported values only. No refit of study data. No substitution of cohort counts "
                       "or post-MTAG effective sizes for per-variant N, its mean or a reconstructed "
                       "GWAS-equivalent N. Paragraphs count all body p elements starting at 1.")
