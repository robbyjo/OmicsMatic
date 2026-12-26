#!/usr/bin/env python3
# SPDX-License-Identifier: GPL-3.0-or-later
"""Regenerate and audit a dated catalog using the preceding public tables and reviewed additions."""
import argparse
import collections
import csv
from datetime import date
import hashlib
import io
import json
from pathlib import Path
import re
from urllib.parse import urlsplit
import xml.etree.ElementTree as ET
import zipfile

ROOT = Path(__file__).resolve().parents[2] / "docs/literature"
TABLES = ("papers.tsv", "tool-uses.tsv", "version-evidence.tsv", "implementation-status.tsv")
ADDITIONAL_FIELDS = {"paper_id", "tool_id", "version", "use", "evidence_kind", "evidence_section",
                     "source_url", "source_sha256", "source_file"}


def require(condition, error):
    if not condition:
        raise ValueError(error)


def digest(data):
    return hashlib.sha256(data).hexdigest()


def read(path):
    with path.open(encoding="utf-8", newline="") as f:
        return list(csv.DictReader(f, delimiter="\t"))


def table(columns, records):
    buf = io.StringIO(newline="")
    writer = csv.DictWriter(buf, columns, delimiter="\t", lineterminator="\n")
    writer.writeheader()
    for row in records:
        require(set(row) == set(columns), "Unexpected columns")
        require(all(isinstance(v, str) and not any(c in v for c in "\t\r\n") for v in row.values()),
                "A table field contains a control character")
        writer.writerow(row)
    return buf.getvalue().encode("utf-8")


def pdf_pages(source):
    try:
        from pypdf import PdfReader
    except ImportError as exc:
        raise ValueError("Install pypdf 6.12.0 to verify the PDF page text") from exc
    return PdfReader(source).pages


def paragraphs(xml, word):
    root = ET.parse(xml)
    result = {tag: [" ".join("".join(p.itertext()).split()) for p in root.findall("./" + part + "//p")]
              for tag, part in (("body", "body"), ("back", "back"))}
    if word.suffix == ".pdf":
        result["supplement"] = [" ".join(p.extract_text().split()) for p in pdf_pages(word)]
        return result
    ns = "{http://schemas.openxmlformats.org/wordprocessingml/2006/main}"
    with zipfile.ZipFile(word) as z:
        document = ET.fromstring(z.read("word/document.xml"))
    result["supplement"] = [" ".join("".join(t.text or "" for t in p.iter(ns + "t")).split())
                            for p in document.iter(ns + "p")]
    return result


def verify_sources(record, directory):
    for name, metadata in record["files"].items():
        require(Path(name).name == name, "Invalid source name")
        data = (directory / name).read_bytes()
        require(len(data) == metadata["bytes"] and digest(data) == metadata["sha256"], name)
    xml = directory / record["xml"]
    pub = ET.parse(xml).find("./front/article-meta")
    article = record["paper"]
    ids = {v.attrib.get("pub-id-type"): v.text for v in pub.findall("article-id")}
    require(ids["doi"] == article["doi"] and ids["pmid"] == article["pmid"], "Persistent ID mismatch")
    title = "".join(pub.find("title-group/article-title").itertext())
    require(title == article["title"], "Title mismatch")
    posted = pub.find("pub-date[@pub-type='epub']")
    d = date(*(int(posted.findtext(field)) for field in ("year", "month", "day")))
    require(d.isoformat() == article["first_publication_date"], "Date mismatch")
    if record["supplement"].endswith(".pdf"):
        require(article["journal"] == ET.parse(xml).findtext("./front/journal-meta/journal-title-group/journal-title"),
                "Journal mismatch")
        require(record["license"] == "CC BY" and record["is_retracted_at_review"] is False,
                "Review the new article's reuse and retraction status")
        require(record["xml"] == article["pmcid"] + ".1.xml" and record["xml"] in record["files"]
                and record["supplement"] in record["files"], "Not a verified article and supplement pair")
        for info in record["files"].values():
            require(info["url"].startswith("https://pmc-oa-opendata.s3.amazonaws.com/" + article["pmcid"] + ".1/"),
                    "Source belongs to another article")
    sources = paragraphs(xml, directory / record["supplement"])
    for item in record["observations"]:
        anchor = item["anchor"]
        pdf = anchor["section"] == "supplement" and record["supplement"].endswith(".pdf")
        p = anchor["page" if pdf else "paragraph"]
        require(1 <= p <= len(sources[anchor["section"]]), "Bad paragraph index")
        text = sources[anchor["section"]][p - 1]
        require(text and digest(text.encode()) == anchor["sha256"], "Changed paragraph " + str(p))


def publish_sources(previous, manifest, tools):
    """Apply reviewed publications without changing the preceding edition."""
    path = previous.parent / ("public-source-backlog-" + manifest["previous"] + ".tsv")
    with path.open(encoding="utf-8", newline="") as f:
        reader = csv.DictReader(f, delimiter="\t")
        fields = reader.fieldnames
        require(fields and "implementation_source" in fields and "tool_id" in fields, "Missing backlog header")
        backlog = {}
        for row in reader:
            key = row["tool_id"]
            require(key in tools and key not in backlog, "Unrecognized or duplicate backlog entry " + key)
            require(tools[key]["source_publication"] == "pending publication", "Unexpected backlog state " + key)
            backlog[key] = row
    pending = {k for k, t in tools.items() if t["source_publication"] == "pending publication"}
    require(set(backlog) == pending, "Backlog and pending implementations differ")
    for key in manifest.get("publish_sources", []):
        require(key in backlog, "Unknown or repeated publication " + key)
        source = backlog.pop(key)["implementation_source"]
        require(source.startswith("src/main/java/") and source.endswith(".java")
                and all(part.isidentifier() for part in source[:-5].split("/")), "Invalid Java source path")
        tools[key] = dict(tools[key], source_publication="published",
                          public_source_url="https://github.com/robbyjo/OmicsMatic/blob/main/" + source)
    return fields, list(backlog.values())


def qualify_existing(manifest, tools):
    """Record a newly tested operation without changing the prior edition."""
    for item in manifest.get("qualified_tools", []):
        key = item["tool_id"]
        require(key in tools, "Unrecognized previous tool " + key)
        original = tools[key]
        prior = original["project_status"]
        scoped = prior in {"study-specific-workflow", "existing-adapter", "existing-lookup", "existing-export"}
        if scoped:
            require(isinstance(item.get("scope"), str) and item["scope"].strip(),
                    "Qualification needs an explicit operation scope for " + key)
        require((scoped or prior in {"missing", "needs-project-review"})
                and not original["source_publication"], "Invalid or repeated qualification " + key)
        status = item["project_status"]
        require(status in {"native-subset-validated", "upstream-adapter-validated"},
                "Expected a qualified implementation for " + key)
        source = item["implementation_source"]
        require(source.startswith("src/main/java/") and source.endswith(".java")
                and all(part.isidentifier() for part in source[:-5].split("/")), "Invalid Java source path")
        tools[key] = dict(original, project_status=status, source_publication="published",
                          public_source_url="https://github.com/robbyjo/OmicsMatic/blob/main/" + source)


# The paper's article-level uses and supplementary version citations stay untouched.
# A single Zenodo archive supports multiple distinct uses, including two already
# known packages used for different operations in different scripts.
P032_ZIP = "P032-scripts.zip"
P032_URL = "https://zenodo.org/records/13924126/files/Statistical_analyses.zip"
P032_SHA256 = "76920639f2941c920ef1ed46c7fc2924dd1e4bfe0955b08e66bda24ee1fc9d78"
P032_SCRIPTS = {
    1: ("01_write_signficiant_hits_table.R", "c2071c5b29ab1718ab503a2ed9c87396f24e9458db70a166232981372445031c"),
    2: ("02_DESeq2_H3K27ac_CUTnRUN_KOs_5000bp.R", "bad97e46cc202c6ad0ebce7f217b0176d483cc651b2a8edbbda7191db33382d5"),
    3: ("03_DESeq2_MED_KO_bulk_RNAseq.R", "ca685105b664d328605b26e05243160d666dbaa1b04cc397868af9608e291754"),
    5: ("05_normalize_gene_counts_aavs1_conditions.R", "bf529d46edd6cd0c1c80465553497ea800bdbac76e7cb734ac70fa7382234eb8"),
    6: ("06_PathfindR_analysis_bulk_RNAseq.R", "3e5d78206d830372432cee0cb3d1f862f61008235d9a2cf18009250d03cc77cb"),
    9: ("09_DESeq2_Teff_H3K4me1-3_SELA_treated.R", "5663ea679c0c5da06fc51f435bbdc68f11535cf5dff3ae735b71b48c57126427"),
    10: ("10_GSEA_analysis_MED12_KO.R", "6e43f327290353b2f9357ece08b3ced83062269c72ae57d02351811ee2cd588f"),
}
# Each entry gives the script number, one-based call sites, and the package
# attachment for unqualified calls. Loading a package alone is not a tool use.
P032_CALLS = {
    "limma": (9, {476: "limma::removeBatchEffect(", 564: "limma::removeBatchEffect("}, {}),
    "review-biocparallel": (3, dict.fromkeys((79, 87, 95, 103), "BiocParallel::MulticoreParam(10L)"), {}),
    "review-ggrepel": (1, {131: "geom_text_repel("}, {111: "library(ggrepel)"}),
    "readxl": (6, {11: "read_excel("}, {5: "library(readxl)"}),
    "dplyr": (6, {12: "dplyr::filter(", 44: "dplyr::select(", 64: "dplyr::filter(condition == ko)"}, {}),
    "tibble": (3, dict.fromkeys((125, 129, 133, 137), 'tibble::rownames_to_column("gene_id")'), {}),
    "tidyr": (5, {70: "gather(", 79: "spread("}, {3: "library(tidyverse)"}),
    "readr": (3, {18: "read_delim(", 38: "read_delim("}, {3: "library(tidyverse)"}),
    "deseq2": (9, {474: "vst(", 478: "plotPCA(", 562: "vst(", 571: "plotPCA("}, {7: "library(DESeq2)"}),
    "rtracklayer": (3, {25: "rtracklayer::import("}, {}),
    "enrichplot": (10, {45: "gseaplot(", 46: "gseaplot("}, {3: "library(enrichplot)"}),
    "stringr": (2, {145: 'str_extract(ko, "[^-]+")'}, {2: "library(stringr)"}),
}


def p032_member(number):
    return "Statistical_analyses/" + P032_SCRIPTS[number][0]


def verify_p032_observation(item, paper):
    key = item["tool_id"]
    require(item["paper_id"] == "P032" and paper["pmcid"] == "PMC11754113" and
            paper["doi"] == "10.1038/s41586-024-08314-y" and key in P032_CALLS, "Unlinked P032 script")
    number, calls, _ = P032_CALLS[key]
    section = p032_member(number) + "#" + ",".join(f"L{i}" for i in calls)
    require(item["source_file"] == P032_ZIP and item["source_url"] == P032_URL and
            item["source_sha256"] == P032_SHA256 and item["evidence_section"] == section and
            item["evidence_kind"] == "released analysis code" and item["version"] == "",
            "Incorrect P032 code evidence for " + key)


def verify_p032_scripts(data):
    """Verify the pinned R files and call sites in memory, without running the scripts."""
    with zipfile.ZipFile(io.BytesIO(data)) as archive:
        lines = {}
        for number, (_, checksum) in P032_SCRIPTS.items():
            member = p032_member(number)
            require(archive.namelist().count(member) == 1, "Missing or ambiguous P032 member " + member)
            script = archive.read(member)
            require(digest(script) == checksum, "Changed P032 script " + member)
            lines[number] = script.decode("utf-8-sig").splitlines()
    for key, (number, calls, imports) in P032_CALLS.items():
        for line, term in {**imports, **calls}.items():
            require(1 <= line <= len(lines[number]) and term in lines[number][line - 1]
                    and not lines[number][line - 1].lstrip().startswith("#"),
                    f"Missing P032 call or import for {key} on line {line}")


# P155 cites different panels in the Methods and released analysis code.
# Anchor the three published fits separately, keeping the article's own numbering.
P155_CODE = ("https://raw.githubusercontent.com/igorchern/jclabcode/"
             "9959035b61bc83ef55df2bc9d73ccb0938ad5daa/RaoEtAlNatureGenetics2025/Fig_1f_2ef_3fg_4abc/code/")
P155_METHODS = "Methods / Statistical analysis / Growth curves / body paragraph 60"
P155_MODELS = {
    "P155-Fig2f.r": (
        "3f0e28313faa7b47ed570f16333459f3081263bee384a4e7bd3ac7e8caa3ae5a",
        "Fig2f.r#L25,L75-L76", "likelihood-ratio test",
        {25: ("lme(", "volume^(1/3)", "~group*day", "random=~1|mouse"),
         75: ("lme(", "volume^(1/3)", "~day", "random=~1|mouse"),
         76: ("anova(", 'update(fit0,method="ML")', 'update(fit1,method="ML")')}),
    "P155-Fig3g.r": (
        "d765f65278e904e255024c47cdcbdb07c1d54f39861bfd6861bbf8941dc679ee",
        "Fig3g.r#L26", "correlated random intercept",
        {26: ("lme(", "volume^(1/3)", "~0+x1+x2+x3+x4+x5", "random=~day|mouse")}),
    "P155-Fig4a.r": (
        "3e79b5a81ee83c1d03a155dfd1ad3328ad612b635fc9654c2a0ca66429199d7f",
        "Fig4a.r#L25-L32", "random slope only",
        {25: ("dataw", "Fig4a"), 26: ("for(gw in 1:n.group)",), 27: ("$group==", "$day"),
         28: ('paste0("x",gw)',), 31: ("lme(log1p(volume)", "~ 0 + x1 + x2 + x3 + x4", "random=~day+0|mouse"),
         32: ("coef(summary(fit.lme))",)}),
}


def verify_p155_observation(item, paper):
    name = item["source_file"]
    require(item["paper_id"] == "P155" and paper["pmcid"] == "PMC12695649" and
            paper["doi"] == "10.1038/s41588-025-02389-7" and item["tool_id"] == "nlme" and
            not item["version"], "Incorrect P155 study, tool or version")
    if name == "P155.xml":
        require(item["evidence_kind"] == "article" and item["evidence_section"] == P155_METHODS
                and "2c and 4e" in item["use"], "Incorrect P155 Methods evidence")
        return
    require(name in P155_MODELS, "Unexpected P155 model script")
    checksum, location, operation, _ = P155_MODELS[name]
    require(item["source_url"] == P155_CODE + name.removeprefix("P155-") and
            item["source_sha256"] == checksum and item["evidence_section"] == location and
            item["evidence_kind"] == "released analysis code" and operation in item["use"],
            "Incorrect P155 model evidence for " + name)


# Fig. 4b uses NBI in the script and Poisson in the caption. Fig. 2e uses
# survdiff in the script and Mann–Whitney–Wilcoxon in the caption.
P155_OUTCOMES = {
    "code/Fig4b.r": (
        "ae31d9f73ec78f39164c43a197365a77d5977bb29464c8ab8b8367cb17e4bf04",
        {19: ("library(gamlss)",), 24: ("gamlss(n.met~group+log(n.day)", "data=Fig4b,family=NBI"),
         33: ("gamlss(n.met~group+log(n.day)", "data=data,family=NBI")}),
    "code/Fig4c.r": (
        "9c9fa5ca5de06b99268913099ed16459c5ccc4bdec8735ad88c86feceaaf050e",
        {19: ("library(gamlss)",), 20: ("library(gamlss.cens)",), 21: ('gen.cens(LOGNO,type="right")',),
         34: ("gamlss(n.day_surv~group,sigma.formula=~group",), 35: ("data=data,family=LOGNOrc",),
         61: ("survfit(n.day_surv~group,data=Fig4c)",), 67: ("censw", "sfitw"), 71: ("points(x.cens,y.cens",)}),
    "code/Fig2e.r": (
        "752372b06efa7946241b32a7ac377baf58dc49bf5196dd4185c3c22b9d57a3f3",
        {19: ("library(survival)",), 70: ("survdiff(Surv(n.day) ~ group, data = Fig2e)",)}),
}
P155_OUTCOME_ROLES = [
    ("gamlss", "Fig4b.r#L24,L33", ("NBI", "Poisson")),
    ("gamlss", "Fig4c.r#L34-L35", ("LOGNOrc", "location and scale")),
    ("gamlss-cens", "Fig4c.r#L20-L21,L34-L35", ("gen.cens", "LOGNOrc")),
    ("review-survival", "Fig4c.r#L61-L71", ("survfit", "Kaplan-Meier")),
    ("review-survival", "Fig2e.r#L19,L70", ("survdiff", "Mann-Whitney-Wilcoxon")),
]


def verify_p155_outcomes(manifest, retained, sources):
    """Bind each package to its own operation, keeping shared Fig4c.r evidence separate."""
    captions = manifest.get("p155_captions")
    if "window" not in manifest or edition_id(manifest) != "20261225-r9":
        require(captions is None, "Unexpected P155 captions for this edition")
        return
    paper = retained["P155"]
    items = manifest["additional_uses"]
    require(paper["pmcid"] == "PMC12695649" and paper["doi"] == "10.1038/s41588-025-02389-7" and
            len(items) == len(P155_OUTCOME_ROLES), "Incorrect P155 study or incomplete outcome review")
    for item, (tool, section, terms) in zip(items, P155_OUTCOME_ROLES):
        script = section.partition("#")[0]
        name = "code/" + script
        require(isinstance(item, dict) and item.get("paper_id") == "P155" and item.get("tool_id") == tool and
                item.get("version") == "" and item.get("evidence_section") == section and
                item.get("evidence_kind") == "released analysis code" and item.get("source_file") == name and
                item.get("source_url") == P155_CODE + script and item.get("source_sha256") == P155_OUTCOMES[name][0]
                and all(t in item.get("use", "") for t in terms), "Incorrect P155 script evidence at " + section)
    require(captions == {
        "source_file": "P155.xml", "figures": ["Fig2", "Fig4"],
        "source_url": "https://pmc-oa-opendata.s3.amazonaws.com/PMC12695649.1/PMC12695649.1.xml",
        "source_sha256": "86bbfd70dbb91573a010df7442e37325998a960e0170483af78867d7d8649445",
    }, "Missing or changed P155 caption evidence")
    if sources is not None:
        data = (sources / captions["source_file"]).read_bytes()
        require(digest(data) == captions["source_sha256"], "Changed P155 article")
        root = ET.fromstring(data)
        for figure, terms in {"Fig2": ("survival (e)", "Mann–Whitney–Wilcoxon"),
                              "Fig4": ("Poisson generalized model", "right-censored log-normal GLM")}.items():
            caption = root.find(f"./body//fig[@id='{figure}']/caption")
            require(caption is not None and all(t in "".join(caption.itertext()) for t in terms),
                    "Missing P155 evidence in " + figure)


def verify_p155_calls(name, data):
    """Check package attachment and one-based R call sites without executing author code."""
    lines = data.decode("utf-8-sig").splitlines()
    calls = (P155_OUTCOMES[name][1] if name in P155_OUTCOMES else
             {19: ("library(nlme)",), **P155_MODELS[name][3]})
    for number, terms in calls.items():
        line = lines[number - 1].strip() if number <= len(lines) else ""
        require(all(term in line.partition("#")[0] for term in terms),
                f"Missing P155 call or import in {name} on line {number}")


# One-based body paragraphs in the deposited article versions. A shared XML can support
# separate observations, each with its own evidence locations.
ARTICLE_ANCHORS = {
    ("P020", "webgestalt"): {46: ("log2(fold change) × P value", "GSEA analysis on Hallmarks",
                                  "community-contributed functional database", "WebGestalt")},
    ("P024", "psych"): {95: ("645 individuals", "AD contrast", "mediation (", "psych (", "cross-checked",
                             "estimated coefficients", "mediation effects")},
    ("P130", "psych"): {73: ("polychoric correlations", "NPE pairs", "hierarchical clustering",
                             "polycor 0.8-1", "psych", "pheatmap 1.0.12")},
    ("P131", "psych"): {44: ("LDSC covariance matrix", "‘fa’ function", "‘psych’ R package", "oblimin",
                             "maximum likelihood", "eigenvalues greater than one", "0.30")},
    ("P150", "psych"): {57: ("KMO test", "sampling adequacy", "R package psych v.2.1.9")},
    ("P155", "nlme"): {60: ("Figs. 2c and 4e", "function lme of the nlme R package",
                            "left truncation", "iterative bootstrap", "random slope model")},
    ("P173", "epismoker"): {12: ("EpiSmokEr R package", "smoking score (SSc)", "187 CpG sites",
                                 "summed for each individual", "fixed-effect covariates", "OSCA analysis")},
    ("P173", "bacon"): {12: ("six metabolic traits", "first 20 methylation-based principal components",
                             "inflation and bias", "DNAm-PC-adjusted models", "bacon package (v.1.18.0)")},
    ("P238", "bacon"): {35: ("BrainGVEX", "SpliTWAS and TWAS", "similar inflation values",
                             "lambdaGC and bacon", "Figure 3A")},
    ("P173", "kinship2"): {12: ("kinship matrix", "kinship2 (v.1.9.6", "maternal and paternal identifiers",
                                "0.5", "parent-offspring or sibling pairs")},
    ("P173", "coxme"): {12: ("six metabolic traits", "age, age2, sex, and family structure",
                             "lmekin function", "coxme package [v.2.2.18.1", "random effect",
                             "Residuals from the regression models")},
    ("P014", "ipa"): {74: ("IPA (QIAGEN)", "mammalian endogenous metabolites", "canonical pathways",
                           "biological functions and gene networks", "mouse, rat, and human")},
    ("P215", "ipa"): {26: ("Ingenuity-Pathway Analysis Suite", "IPA"),
                      43: ("differentially upregulated genes", "CSS cell lines at day 10", "determined by IPA"),
                      44: ("differentially downregulated genes", "CSS cell lines at day 10", "determined by IPA")},
    ("P233", "ipa"): {20: ("Ingenuity Pathway Analysis", "version 01-22-01", "Comparison analyses",
                           "activation Z scores", "stromal, endothelial, and perivascular")},
    ("P239", "ipa"): {12: ("Ingenuity Pathway Analysis", "significant genes", "MASLD", "S-PrediXcan",
                           "ordered by enrichment p-value", "diseases and functions", "regulatory networks")},
    ("P042", "genefu"): {62: ("gene expression", "duplicates and missing values", "molecular.subtyping",
                              "genefu", "PAM50 model", "five categories")},
    ("P042", "ic10"): {63: ("IntClust", "ic10 R package", "default parameters", "log2 copy number ratios")},
    ("R021", "scanpy"): {45: ("scVI", "continuous", "S_score", "G2M_score", "scanpy")},
    ("R043", "leiden"): {48: ("sc.tl.leiden", "0.03"), 50: ("sc.tl.leiden", "0.1 to 1.5", "MCC")},
    ("R045", "leiden"): {52: ("Harmony", "50 components", "100 neighbours", "Leiden")},
    ("P250", "tsne"): {20: ("t-SNE", "MILTON-derived FISs", "ICD10")},
    ("P250", "louvain"): {20: ("ICD10", "Louvain", "t-SNE")},
    ("P191", "aouprs"): {14: ("AoUPRS", "GRCh38")},
    ("P193", "siri"): {6: ("SIRI", "GTEx"), 7: ("SIRI",), 13: ("SIRI",)},
    ("P175", "maxentscan"): {12: ("VEP", "MaxEntScan", "GRCh38")},
    ("P193", "maxentscan"): {10: ("MaxEntScan",), 23: ("rs2335521", "XAB2", "MaxEnt", "6.75", "2.99")},
    ("P206", "maxentscan"): {12: ("VEP", "MaxEntScan", "SpliceAI")},
}


# Some papers use the same tool for distinct operations with different source paragraphs.
# Bind each operation to its own section, distinguishing summary term and XML anchors.
ARTICLE_ROLES = {
    ("P137", "jtools"): {
        "Methods / Statistical analysis / Multivariable regression / body paragraph 84": (
            "plot_summs", {84: ("plot_summs function from the package jtools",
                                "omitting the full list of coefficients assigned to patients",
                                "sample type for Extended Data Fig. 10a", "Fig. 5a,b",
                                "smallest and largest patient-associated coefficients")}),
    },
    ("P051", "review-mass"): {
        "Methods / Definition of hubs and Kernel density estimation / body paragraphs 91 and 92": (
            "q15 display", {91: ("q15 quantile", "85% of cells", "complete set of cells"),
                            92: ("MASS R package (v.7.3.61)", "two-dimensional kernel density estimation",
                                 "n = 100 grid points in each direction")}),
        "Methods / Gene module scoring and hub identification / body paragraph 117": (
            "core display", {117: ("UMAP coordinates", "density values per hub", "kde2d function",
                                   "MASS R package (n = 100 grid points) (v.7.3.61)",
                                   "above the 80th percentile of density")}),
    },
    ("P128", "review-mass"): {
        "Methods / Statistical analysis / body paragraph 56": (
            "neuropathological staging", {56: ("ordinal traits", "neuropathological staging",
                "ordinal logistic regression", "polr function from the MASS package (v7.3-60)")}),
    },
    ("P128", "gamm4"): {
        "Methods / Statistical analysis / body paragraph 57": (
            "centered age spline", {57: ("gamm4 R version 0.2-6", "centered at the sample median",
                "five basis functions (k = 5)", "Random intercepts and slopes", "age × PRS group",
                "ancestry and ten principal components")}),
    },
    ("P128", "ggeffects"): {
        "Methods / Statistical analysis / body paragraph 57": (
            "marginal predictions", {57: ("Marginal predictions and 95% CIs", "ggeffects R v2.0.0",
                                         "cognitive performance")}),
    },
    ("P128", "vgam"): {
        "Methods / Statistical analysis / body paragraph 56": (
            "four AT classes", {56: ("AT classification (A−T−, A+T−, A−T+ and A+T+)",
                                     "multinomial logistic regression in the VGAM R package (v1.1-6)",
                                     "continuous AD PRS", "ten principal components",
                                     "averaged over the study population")}),
    },
    ("P137", "betareg"): {
        "Methods / Statistical analysis / Multivariable regression / body paragraph 84": (
            "proportional burden", {84: ("betareg (for proportional burden)", "lm (for immune dNdS)",
                                         "categorical variables", "purity as a continuous variable",
                                         "smallest and largest patient-associated coefficients")}),
    },
    ("P011", "review-r-stats"): {
        "Methods / Sequence analysis of the breakpoint of rearrangement junctions in human tumours / body paragraph 70": (
            "TA repeats", {70: ("two-sided Pearson", "prop.test v4.3.2", "TA repeats", "ecDNA",
                                "other focal amplification types")}),
    },
    ("P036", "review-r-stats"): {
        "Methods / Identification of somatic copy number alterations and potential tumour contamination in individual samples / body paragraph 70": (
            "median across samples", {70: ("two-sided binomial test", "prop.test function",
                                          "SNPs that deviated from 0.5", "median proportion across samples")}),
    },
    ("P075", "pwr"): {
        "Methods / Statistics and reproducibility / body paragraph 83": (
            "sample sizes", {83: ("Sample size was calculated in advance", "R pwr package",
                                  "previous studies or pilots")}),
    },
    ("P054", "paralleldist"): {
        "Methods / Spatial thinning / body paragraph 69": (
            "distance decay", {69: ("distance decay", "genus level", "Hellinger-transformed",
                                    "Bray–Curtis dissimilarity", "parallelDist109 v.0.2.6 (function parDist)")}),
        "Methods / Diversity metrics / body paragraph 77": (
            "Jaccard", {77: ("eukaryotic communities", "Jaccard dissimilarity", "18S rRNA",
                             "parallelDist109 v.0.2.6 (function parDist)")}),
        "Methods / Gene-centric investigation of short-read metagenomes / body paragraph 92": (
            "nitrifier clade", {92: ("individual clades", "nitrifier distributions", "Hellinger-transformed",
                                    "Bray–Curtis dissimilarity", "parallelDist109 v.0.2.6 (function parDist)",
                                    "principal coordinate decomposition")}),
    },
    ("P156", "paralleldist"): {
        "Methods / Detection and quantification of footprints / body paragraph 52": (
            "Euclidean", {52: ("binary methylation values", "sliding average", "40 bp",
                               "Euclidean distances across molecules", "‘parDist’", "‘parallelDist’", "k-medoids")}),
    },
    ("R024", "bacon"): {
        "Results / Variance-control strategy to correct for inflation / body paragraph 82": (
            "polygenic null", {82: ("variance-control approach against BACON", "7,131 genes", "580 metabolites",
                                    "471 brain features", "polygenic null target trait")}),
        "Results / Variance control yields higher precision under the alternative hypothesis / body paragraph 87": (
            "precision and recall", {87: ("variance control", "BACON correction", "precision", "recall",
                                          "causal genes", "simulations")}),
        "Results / Inflation correction in real TWAS applications using GWAS summary statistics / body paragraph 92": (
            "110 real traits", {92: ("real data", "variance control", "BACON adjustment",
                                     "TWAS results", "110 traits")}),
    },
    ("P007", "ipa"): {
        "GAG metabolism is an evolutionary hotspot / body paragraph 17": (
            "MPRA", {17: ("ingenuity pathway analysis (IPA)", "MPRA differentially active cCREs",
                          "genes associated with other active cCREs")}),
        "Methods / Functional enrichment analyses / body paragraph 70": (
            "fold changes", {70: ("IPA enrichment analysis", "version 159584291, 6 May 2026",
                                  "4,463 human-derived differentially expressed genes", "fold change", "FDR-adjusted")}),
    },
    ("P014", "pubchem"): {
        "Methods / Metabolomics analysis / body paragraph 71": (
            "formula", {71: ("quality control", "PubChem", "formula, mass and compound name")}),
        "Methods / Analysis of exogenous metabolites / body paragraph 78": (
            "Taxonomy", {78: ("candidate sources", "Taxonomy section of PubChem", "PubChem ID 7470")}),
    }
}


def article_anchors(item):
    key = item["paper_id"], item["tool_id"]
    if key not in ARTICLE_ROLES:
        return ARTICLE_ANCHORS[key]
    section = item["evidence_section"]
    require(section in ARTICLE_ROLES[key], "Incorrect article location " + "/".join(key))
    term, anchors = ARTICLE_ROLES[key][section]
    require(term in item["use"], "Incorrect article role " + "/".join(key))
    return anchors


def verify_article_anchors(data, item):
    key = item["paper_id"], item["tool_id"]
    anchors = article_anchors(item)
    paragraphs = ET.fromstring(data).findall("./body//p")
    numbers = list(map(str, anchors))
    label = ("paragraph " + numbers[0] if len(numbers) == 1 else
             "paragraphs " + ", ".join(numbers[:-1]) + " and " + numbers[-1])
    require(item["evidence_section"].endswith(" / body " + label), "Incorrect article location " + "/".join(key))
    for number, terms in anchors.items():
        text = " ".join("".join(paragraphs[number - 1].itertext()).split()) if number <= len(paragraphs) else ""
        require(all(term in text for term in terms), f"Missing evidence for {key[0]}/{key[1]} in paragraph {number}")


def additional_uses(manifest, retained, tools, uses, sources=None):
    """Append primary observations only. Shared files may cite different pages."""
    items = manifest.get("additional_uses", [])
    require(isinstance(items, list), "additional_uses must be an array")
    verify_p155_outcomes(manifest, retained, sources)
    if not items:
        return []

    def identity(paper, tool, summary):
        return paper, tool, " ".join(summary.casefold().split())

    seen = {identity(r["paper_id"], r["tool_id"], r["use_summary"]) for r in uses}
    files, urls, rows, script_tools = {}, {}, [], []
    p155_sources = []
    role_locations = set()
    for item in items:
        require(isinstance(item, dict) and item.keys() == ADDITIONAL_FIELDS, "Invalid additional use fields")
        require(all(isinstance(v, str) and v.isprintable() and v == v.strip() and (v or k == "version")
                    for k, v in item.items()), "Invalid additional use text")
        paper, tool, summary = item["paper_id"], item["tool_id"], item["use"]
        require(paper in retained, "Additional use requires a retained paper " + paper)
        require(tool in tools, "Unknown additional tool " + tool)
        key = identity(paper, tool, summary)
        require(key not in seen, "Duplicate additional use " + paper + "/" + tool)
        seen.add(key)
        if (paper, tool) in ARTICLE_ROLES:
            article_anchors(item)
            location = paper, tool, item["evidence_section"]
            require(location not in role_locations, "Repeated article role " + paper + "/" + tool)
            role_locations.add(location)

        name, checksum, url = item["source_file"], item["source_sha256"], item["source_url"]
        if (paper, tool) == ("P155", "nlme") or name in P155_MODELS:
            verify_p155_observation(item, retained[paper])
            p155_sources.append(name)
        if name == P032_ZIP or url == P032_URL or checksum == P032_SHA256:
            verify_p032_observation(item, retained[paper])
            script_tools.append(tool)
        outcome = name in P155_OUTCOMES and edition_id(manifest) == "20261225-r9"
        require(outcome or re.fullmatch(re.escape(paper) + r"(?:-[A-Za-z0-9_-]+)?\.[A-Za-z0-9]+", name),
                "Invalid or unlinked source file " + name)
        require(re.fullmatch(r"[0-9a-f]{64}", checksum), "Invalid SHA-256 for " + name)
        base, marker, fragment = url.partition("#")
        parsed = urlsplit(base)
        require(parsed.scheme == "https" and re.fullmatch(r"[a-zA-Z0-9.-]+", parsed.netloc)
                and re.fullmatch(r"/[A-Za-z0-9_./-]+", parsed.path) and "?" not in base
                and all(p not in ("", ".", "..") for p in parsed.path.split("/")[1:])
                and parsed.path.endswith(Path(name).suffix), "Invalid primary source URL " + url)
        require(not marker or (name.endswith(".pdf") and re.fullmatch(r"page=[1-9][0-9]*", fragment)),
                "Invalid source page " + url)
        if parsed.hostname == "pmc-oa-opendata.s3.amazonaws.com":
            pmcid = retained[paper]["pmcid"]
            require(re.fullmatch(r"/" + re.escape(pmcid) + r"\.[1-9][0-9]*/[^/]+", parsed.path),
                    "Source does not match " + paper)
        if parsed.hostname == "raw.githubusercontent.com":
            require(re.fullmatch(r"/[^/]+/[^/]+/[0-9a-f]{40}/.+", parsed.path),
                    "Use an immutable revision for " + url)
        require(files.setdefault(name.casefold(), (name, base, checksum)) == (name, base, checksum)
                and urls.setdefault(base, name) == name, "Conflicting primary source " + name)
        rows.append(dict(paper_id=paper, tool_id=tool, tool=tools[tool]["tool"], version=item["version"],
                         use_summary=summary, evidence_kind=item["evidence_kind"],
                         evidence_section=item["evidence_section"], source_url=url))

    if p155_sources:
        require(p155_sources == ["P155.xml", *P155_MODELS], "Incomplete, repeated or reordered P155 model review")
    if script_tools:
        require(script_tools == list(P032_CALLS), "Incomplete, repeated or reordered P032 script review")
    if sources is not None:
        for name, _, checksum in files.values():
            source = sources / name
            require(source.is_file() and source.resolve().parent == sources.resolve() / Path(name).parent,
                    "Missing or misplaced primary source " + name)
            data = source.read_bytes()
            require(digest(data) == checksum, "Changed primary source " + name)
            if name in P155_MODELS or name in P155_OUTCOMES:
                verify_p155_calls(name, data)
                continue
            if name == P032_ZIP:
                verify_p032_scripts(data)
            for item in items:
                key = item["paper_id"], item["tool_id"]
                if item["source_file"] == name and (key in ARTICLE_ANCHORS or key in ARTICLE_ROLES):
                    verify_article_anchors(data, item)
    return rows


RELEASE_FIELDS = ("observation_row paper_id tool_id original_use_sha256 release scope source_kind "
                  "source_url source_file sha256 location anchor").split()


def release_units(file, kind):
    if kind in ("workflow", "author-code"):
        return file.read_text(encoding="utf8").splitlines()
    doc = ET.parse(file)
    # Bibliography markers may be adjacent to a dotted version. Preserve the following text.
    for ref in doc.iter("xref"):
        if ref.get("ref-type") == "bibr":
            tail = ref.tail
            ref.clear()
            ref.tail = tail
    return [" ".join("".join(p.itertext()).split()) for p in doc.findall(".//p")]


def apply_release_review(entries, retained, uses, citations, sources=None):
    """Only amend explicitly reviewed blanks. Retain both primary and secondary roles."""
    existing = {int(c["observation_row"]) for c in citations}
    by_row = collections.defaultdict(list)
    files = {}
    for item in entries:
        require(set(item) == set(RELEASE_FIELDS), "Unexpected release review fields")
        require(all(isinstance(v, str) and v == v.strip() and v.isprintable() and (v or k == "scope")
                    for k, v in item.items()), "Invalid release review value")
        row = int(item["observation_row"])
        require(0 < row <= len(uses), "Out-of-range release observation")
        obs = uses[row - 1]
        require(not obs["version"] and row not in existing and
                all(item[k] == obs[k] for k in ("paper_id", "tool_id")) and
                digest("\t".join(obs.values()).encode()) == item["original_use_sha256"],
                f"Changed, previously versioned or mislinked observation {row}")
        version, anchor = item["release"], item["anchor"]
        require(re.fullmatch(r"\d[A-Za-z0-9]*(?:[._+-][A-Za-z0-9]+)*", version)
                and version in anchor and not re.search(r"[()\t]", item["scope"]),
                f"Invalid literal release at {row}")
        paper = retained[item["paper_id"]]
        kind, filename = item["source_kind"], item["source_file"]
        loc = int(item["location"])
        url = urlsplit(item["source_url"])
        require(url.scheme == "https" and not url.query and loc > 0 and re.fullmatch(r"[a-f0-9]{64}", item["sha256"])
                and re.fullmatch(r"[\w.-]+\.(?:xml|txt|pdf)", filename), f"Invalid source at {row}")
        if kind in ("article", "article-methods", "pdf-visual"):
            pmc = paper["pmcid"]
            require(url.netloc == "pmc-oa-opendata.s3.amazonaws.com"
                    and re.fullmatch(r"/" + re.escape(pmc) + r"\.\d+/[^/]+", url.path), f"Wrong PMC record at {row}")
            if kind == "pdf-visual":
                require(filename.endswith(".pdf") and url.path.endswith("/" + filename)
                        and url.fragment == f"page={loc}", "Mismatched reporting form")
            else:
                require(filename == pmc + ".xml" and url.path.endswith("/" + url.path.split("/")[1] + ".xml")
                        and not url.fragment, "Mismatched article")
                if kind == "article":
                    require(pmc in obs["source_url"], "Article is not the observation's primary source")
        else:
            require(kind in ("workflow", "author-code") and url.netloc == "raw.githubusercontent.com"
                    and re.fullmatch(r"/[^/]+/[^/]+/[a-f0-9]{40}/.+", url.path)
                    and url.fragment == f"L{loc}" and filename == f"code-{row}.txt", "Unpinned code location")
            if kind == "workflow":
                require(item["source_url"] == obs["source_url"], "Changed primary workflow")
        fingerprint = item["sha256"]
        if filename not in files:
            units = None
            if sources is not None:
                file = sources / filename
                require(digest(file.read_bytes()) == fingerprint, "Changed release source " + filename)
                # PDF anchors are reviewed visually. Only the original file identity is checked here.
                if kind != "pdf-visual":
                    units = release_units(file, kind)
            files[filename] = (fingerprint, units)
        expected, units = files[filename]
        require(expected == fingerprint, "Conflicting source checksums")
        if units is not None:
            require(loc <= len(units) and anchor in units[loc - 1], f"Missing release anchor at {row}")
        by_row[row].append(item)

    for row, group in by_row.items():
        item = group[0]
        obs = uses[row - 1]
        if item["source_kind"] in ("author-code", "pdf-visual", "article-methods"):
            require(len(group) == 1 and not item["scope"], "Repeated or qualified secondary evidence")
            citations.append(dict(paper_id=obs["paper_id"], tool_id=obs["tool_id"], tool=obs["tool"],
                                  observation_row=str(row), version=item["release"],
                                  evidence_type=item["source_kind"], source_url=item["source_url"]))
        else:
            require(len({r["release"] for r in group}) == len(group) and
                    all(r["source_kind"] == item["source_kind"] and (len(group) == 1 or r["scope"])
                        for r in group), "Duplicate, mixed or unscoped releases")
            labels = [r["release"] + (" (" + r["scope"] + ")" if r["scope"] else "") for r in group]
            uses[row - 1] = dict(obs, version=", ".join(labels))


def release_review(previous, manifest, retained, uses, citations, sources):
    spec = manifest.get("release_review")
    if spec is None:
        return
    edition = date.fromisoformat(manifest["window"][1]).strftime("%Y%m%d")
    path = previous.parent / f"catalog-{edition}/release-review.tsv"
    require(digest(path.read_bytes()) == spec["sha256"], "Changed release review")
    entries = read(path)
    require(len(entries) == spec["anchors"] and len({e["observation_row"] for e in entries}) == spec["observations"],
            "Incorrect release review totals")
    apply_release_review(entries, retained, uses, citations, sources)


def apply_summary_correction(manifest, retained, uses):
    """Bind each reviewed correction to one retained row and its article."""
    correction = manifest.get("summary_correction")
    expected = {
        "2026-12-20": "e41acdb3aa83acece4d9ea16564779bb8a8870641b7a8f923408ee5dc66b2604",
        "2026-12-21": "e9df56f60f3682660339ad85928c265724974fdb82536af2df9bd2093bd2cc30",
    }.get(manifest["window"][1])
    if expected is None:
        require("summary_correction" not in manifest, "Unexpected summary correction for this edition")
        return
    require(digest(json.dumps(correction, sort_keys=True, separators=(",", ":")).encode()) == expected,
            "Missing or changed summary correction")
    i = correction["observation_row"] - 1
    require(i < len(uses) and digest("\t".join(uses[i].values()).encode()) == correction["original_use_sha256"],
            "Changed original observation for summary correction")
    paper = retained[correction["paper_id"]]
    require(paper["article_url"] == correction["source_url"] == uses[i]["source_url"]
            and all(uses[i][key] == correction[key] for key in ("paper_id", "tool_id")),
            "Summary correction does not match the article")
    uses[i] = dict(uses[i], use_summary=correction["use_summary"])


def cite_retained_use(manifest, retained, uses, citations, sources):
    """Preserve the Methods release and attach the separately reported Figure 22 release."""
    if manifest["window"][1] != "2026-12-21":
        require("supplementary_review" not in manifest, "Unexpected supplementary review for this edition")
        return
    review = manifest.get("supplementary_review")
    require(digest(json.dumps(review, sort_keys=True, separators=(",", ":")).encode()) ==
            "d2ff91b1ea8b4324fef021be99d7e589c0a2b244a37e64353927175973b7859e",
            "Missing or changed R015 limma supplementary review")
    row = review["observation_row"]
    require(row <= len(uses) and all(c["observation_row"] != str(row) for c in citations),
            "Missing or already cited R015 observation")
    obs = uses[row - 1]
    paper = retained[review["paper_id"]]
    require(digest("\t".join(obs.values()).encode()) == review["original_use_sha256"]
            and obs["source_url"] == paper["article_url"] and paper["pmcid"] == "PMC13364706"
            and obs["version"] == review["primary_version"]
            and all(obs[k] == review[k] for k in ("paper_id", "tool_id")), "Changed R015 limma observation")
    if sources is not None:
        data = (sources / review["source_file"]).read_bytes()
        require(len(data) == review["bytes"] and digest(data) == review["sha256"], "Changed R015 supplement")
        page = pdf_pages(io.BytesIO(data))[review["page"] - 1]
        text = " ".join(page.extract_text().split())
        require(review["figure"] in text and review["anchor"] in text, "Missing R015 limma caption")
    citations.append(dict(paper_id=obs["paper_id"], tool_id=obs["tool_id"], tool=obs["tool"],
                          observation_row=str(row), version=review["version"],
                          evidence_type=review["evidence_type"], source_url=review["source_url"]))


def edition_id(manifest):
    day = date.fromisoformat(manifest["window"][1]).strftime("%Y%m%d")
    revision = manifest.get("revision", 1)
    require(type(revision) is int and revision >= 1, "Invalid catalog revision")
    if revision == 1:
        return day
    prior = day if revision == 2 else f"{day}-r{revision - 1}"
    require(manifest["previous"] == prior, "Revision must follow preceding edition")
    return f"{day}-r{revision}"


def verify_p130_script(data):
    """Confirm the source of the heatmap matrix without running the R workflow."""
    lines = data.decode("utf-8-sig").splitlines()
    for number, term in [(7, "library(psych)"), (19, "setnames(pheno_pca, colnames(pheno_pca), labels)"),
                         (30, "cors <- polychoric(pheno_pca)"), (31, "pheatmap(cors$rho,")]:
        require(len(lines) >= number and term in lines[number - 1].partition("#")[0],
                f"Missing P130 package or matrix call on line {number}")
    require(len(re.findall(r'"[^"]+"', " ".join(lines[15:18]))) == 11, "Changed P130 trait labels")


def verify_p137_regression_calls(data):
    """Check the distinct model formulas and the patient contrasts used to summarize each fit."""
    lines = data.decode("utf8").splitlines()
    require(len(lines) >= 454, "Truncated P137 regression script")
    full = "all.test.mv <- betareg(PropBurden ~ SampleType + Tissue + Patient + Escape + Purity, data=burden.df)"
    reduced = "all.test.mv <- betareg(PropBurden ~ SampleType + Patient + Purity, data=ip.burden.df)"
    require(lines[13].strip() == lines[453].strip() == full and lines[57].strip() == reduced,
            "Changed P137 burden models")
    for start in (21, 66):
        for offset, fn in enumerate(("which.min", "which.max")):
            require(lines[start - 1 + offset].strip() == fn + "(all.test.mv$coefficients$mean[startsWith("
                    "names(all.test.mv$coefficients$mean), 'Patient')])", "Changed P137 patient contrasts")


def verify_p128_example(data):
    """Check the public package list and the actual model example separately."""
    rows = data.decode("utf8").splitlines()
    require(len(rows) >= 475, "Incomplete P128 example")
    packages = " ".join(line.strip() for line in rows[46:49])
    for release in ("MASS version 7.3-60", "gamm4 version 0.2-6", "ggeffect version 2.0.0"):
        require(release in packages, "Missing P128 release " + release)
    anchors = {434: "library(ggeffects)", 435: "library(gamm4)", 456: "0, 0.10, 0.50, 0.90, 1",
               460: "seq(60, 80, by = 0.5)", 464: "s( age_centered, by=prs_qtile, k=4)",
               466: "gamm_model <- gamm4(", 468: "random = ~(1 +age_centered | IDs)",
               474: "ggpredict(gamm_model$gam,", 475: "by=0.5]"}
    for line, term in anchors.items():
        require(term in rows[line - 1], f"Incorrect P128 example on line {line}")
    require(rows[452].strip() == 'covariates<-c("sex", "education", "apoe2dos", "apoe4dos",paste0("pc_",1:10))',
            "P128 example covariates have changed")


def verify_p137_plot_calls(data):
    """Distinguish the selected, range and full views in the released plotting code."""
    lines = data.decode("utf8").splitlines()
    require(len(lines) >= 73, "Incomplete P137 coefficient plotting script")
    for first, last, terms in ((16, 23, ["SampleTypeGland", "TissueAdenoma", "EscapeWeak", "EscapeYes", "Purity"]),
                               (60, 68, ["SampleTypenode", "SampleTypeinvasive", "Purity"])):
        patients = ["Patient=C518", "Patient=C519"] if first == 16 else ["Patient=C537", "Patient=C550"]
        for start, requested in ((first, terms), (last, terms + patients)):
            selection = " ".join(lines[start - 1:]).split("),", 1)[0]
            require(selection.startswith("plot_summs(all.test.mv, coefs=c("), "Wrong P137 plot model")
            pairs = re.findall(r"'([^']+)'\s*=\s*'([^']+)'", selection)
            require([term for label, term in pairs] == requested, "Changed P137 coefficient order or terms")
            if start == last:
                require([label for label, term in pairs[-2:]] == ["Patient (min/max)"] * 2,
                        "The two P137 patient terms must share a display label")
    for row in (30, 73):
        require(lines[row - 1].startswith("plot_summs(all.test.mv,") and
                "omit.coefs = c('(phi)','(Intercept)')" in lines[row - 1], "Changed P137 full-view exclusions")
    for row in (21, 66):
        for i, fn in enumerate(("which.min", "which.max")):
            line = lines[row - 1 + i]
            require(line.startswith(fn + "(all.test.mv$coefficients$mean[") and
                    "startsWith(names(all.test.mv$coefficients$mean), 'Patient')" in line,
                    "Changed P137 patient selection")


def verify_medaka_review(manifest, retained, uses):
    """P054 identifies a model, while the reported software release stays unknown."""
    if edition_id(manifest) != "20261226-r2":
        return
    require(not any(manifest.get(k) for k in ("retired", "added", "additional_uses", "new_tools", "publish_sources")),
            "Only an existing P054 operation may be qualified")
    items = manifest.get("qualified_tools", [])
    require(len(items) == 1 and items[0]["tool_id"] == "review-medaka" and
            items[0]["project_status"] == "native-subset-validated" and
            items[0]["implementation_source"] == "src/main/java/org/jlinalg/cli/MedakaModel.java",
            "Expected the native medaka model operation only")
    scope = items[0].get("scope", "")
    require("P054" in scope and "r941_min_sup_g507" in scope, "Identify the specific P054 model in the scope")
    roles = [u for u in uses if u["paper_id"] == "P054" and u["tool_id"] in {"review-medaka", "review-longread-umi"}]
    require(retained["P054"]["pmcid"] == "PMC12823411" and
            sorted((u["tool_id"], u["version"]) for u in roles) == [("review-longread-umi", "0.3.2"),
                                                                    ("review-medaka", "")] and
            any(u["tool_id"] == "review-medaka" and "r941_min_sup_g507" in u["use_summary"] for u in roles),
            "Preserve the model identifier, unreported medaka release and separate longread_umi record")


def verify_rerio_review(manifest, retained, uses):
    """Only the P110 model operation changes status. Guppy is a separate observation."""
    if edition_id(manifest) != "20261226":
        return
    require(manifest["previous"] == "20261225-r16" and
            not any(manifest.get(k) for k in ("retired", "added", "additional_uses", "new_tools", "publish_sources")),
            "Expected a qualification only, relative to the last December 25 edition")
    require(manifest.get("qualified_tools") == [{
        "tool_id": "review-rerio",
        "project_status": "native-subset-validated",
        "implementation_source": "src/main/java/org/jlinalg/cli/RerioModel.java",
        "scope": "P110 model retrieval, verification and unpacking for res_dna_r941_min_modbases-all-context_v001 "
                 "only. Licensed Guppy 6.5.7 execution remains skipped."
    }], "Only the reviewed P110 Rerio model operation is qualified")
    roles = [(u["tool_id"], u["version"]) for u in uses
             if u["paper_id"] == "P110" and u["tool_id"] in {"review-rerio", "guppy"}]
    require(retained["P110"]["pmcid"] == "PMC12695648" and
            sorted(roles) == [("guppy", "6.5.7"), ("review-rerio", "")],
            "Expected the original P110 model and separate Guppy release")


def verify_webgestalt_review(manifest, retained, uses):
    """The new provider record describes the existing GSEA proteomics analysis."""
    if edition_id(manifest) != "20261225-r16":
        return
    require(len(manifest["additional_uses"]) == len(manifest["new_tools"]) == 1,
            "Expected one P020 WebGestalt role and one new provider")
    item = manifest["additional_uses"][0]
    pmc = retained["P020"]["pmcid"] + ".1"
    require(item["paper_id"] == "P020" and item["tool_id"] == "webgestalt" and item["version"] == "" and
            item["source_file"] == "P020.xml" and item["evidence_kind"] == "article" and
            item["source_sha256"] == "ec1da78d69853eb2820f337702ebe4536d11260d934add189827c2475d764d92" and
            item["source_url"] == f"https://pmc-oa-opendata.s3.amazonaws.com/{pmc}/{pmc}.xml" and
            item["evidence_section"] == "Methods / Proteomics / body paragraph 46" and
            all(term in item["use"] for term in ("WebGestalt website", "community-contributed Hallmarks",
                "multiplied signed log2 fold change by the P value", "also indexed under GSEA")),
            "Wrong P020 WebGestalt role, release or source")
    method = [u for u in uses if u["paper_id"] == "P020" and u["tool_id"] == "gsea"]
    require(len(method) == 1 and "WebGestalt proteomic" in method[0]["use_summary"] and
            sum(u["paper_id"] == "P020" and u["tool_id"] == "webgestalt" for u in uses) == 1,
            "Expected one P020 GSEA record and one WebGestalt provider record")


def verify_p137_plot_review(manifest, retained, uses, sources):
    script = manifest.get("p137_plot_script")
    if edition_id(manifest) != "20261225-r15":
        require(script is None, "Unexpected P137 plot review")
        return
    require(digest(json.dumps(script, sort_keys=True, separators=(",", ":")).encode()) ==
            "0ee4f04817a25e12818aa7362f0a99b7896ce4559f6d837afb963fce4ced6e95", "Missing or changed P137 plotting script evidence")
    require(len(manifest["additional_uses"]) == 1 and len(manifest["new_tools"]) == 1,
            "Expected one P137 plotting use and one new label")
    item = manifest["additional_uses"][0]
    pmc = retained["P137"]["pmcid"] + ".1"
    require(item["paper_id"] == "P137" and item["tool_id"] == "jtools" and item["version"] == "" and
            item["source_file"] == "P137.xml" and item["evidence_kind"] == "article" and
            item["source_sha256"] == "7624e120d8d8c4dedd44a2c9747667ca0122063cd2a0795b72c14cb845420ddc" and
            item["source_url"] == f"https://pmc-oa-opendata.s3.amazonaws.com/{pmc}/{pmc}.xml" and
            list(article_anchors(item)) == [84] and all(term in item["use"] for term in
                ("Figure 5a,b", "smallest and largest patient coefficients", "Extended Data Figure 10",
                 "10a also omitted sample type")), "Wrong P137 plotting role, release or source")
    row = script["observation_row"]
    require(row == len(uses) and uses[row - 1]["paper_id"] == script["paper_id"] and
            uses[row - 1]["tool_id"] == script["tool_id"], "Mislinked P137 plotting script")
    if sources is not None:
        data = (sources / script["source_file"]).read_bytes()
        require(digest(data) == script["sha256"], "Changed P137 plotting script")
        verify_p137_plot_calls(data)


def verify_p051_density_review(manifest, retained):
    """One reported software version, two visualization rules and three body paragraphs."""
    if edition_id(manifest) != "20261225-r14":
        return
    items = manifest["additional_uses"]
    require(len(items) == 2 and not manifest["new_tools"], "Expected two existing MASS uses in P051")
    pmc = retained["P051"]["pmcid"] + ".1"
    expected = [
        ([91, 92], ("100 points per axis", "q15 display", "approximately 85%", "retained the full groups",
                    "Grid-to-point assignment and the treatment of ties at q15 are unspecified")),
        ([117], ("kde2d", "UMAP coordinates by hub", "100 grid points per axis",
                 "strictly above the 80th percentile", "Grid-to-point assignment is unspecified")),
    ]
    for item, (paragraphs, terms) in zip(items, expected):
        require(item["paper_id"] == "P051" and item["tool_id"] == "review-mass" and
                item["version"] == "7.3.61" and item["source_file"] == "P051.xml" and
                item["source_sha256"] == "2a6e5c91486015ebdbe1f0f237908c33e0123242a7744a88509de35143e6a1e9" and
                item["source_url"] == f"https://pmc-oa-opendata.s3.amazonaws.com/{pmc}/{pmc}.xml" and
                item["evidence_kind"] == "article" and list(article_anchors(item)) == paragraphs and
                all(term in item["use"] for term in terms), "Wrong P051 density role, release or source")


def verify_ordered_trajectories(manifest, retained, uses, citations, sources):
    example = manifest.get("p128_trajectory_example")
    if edition_id(manifest) != "20261225-r13":
        require(example is None, "Unexpected P128 trajectory review")
        return
    require(digest(json.dumps(example, sort_keys=True, separators=(",", ":")).encode()) ==
            "29a0bfc002a58d193e79fce451fcff475733b58823a77403dfe4d9aad4ddd5c0", "Missing or changed P128 example evidence")
    if sources is not None:
        data = (sources / example["source_file"]).read_bytes()
        require(digest(data) == example["sha256"], "Changed P128 example file")
        verify_p128_example(data)
    expectations = [
        ("review-mass", "7.3-60", 56, ("MASS polr", "proportional odds", "neuropathological staging")),
        ("gamm4", "0.2-6", 57, ("k=5 and ancestry adjustment", "k=4 and omits ancestry", "random intercepts and slopes")),
        ("ggeffects", "2.0.0", 57, ("marginal predictions", "95% confidence intervals", "ggpredict", "half-year")),
    ]
    items = manifest["additional_uses"]
    require(len(items) == 3, "Expected three P128 observations")
    pmc = retained["P128"]["pmcid"] + ".1"
    for item, row, (tool, version, paragraph, terms) in zip(items, example["observation_rows"], expectations):
        require(item["paper_id"] == "P128" and item["tool_id"] == tool and item["version"] == version and
                item["source_file"] == "P128.xml" and item["evidence_kind"] == "article" and
                item["source_url"] == f"https://pmc-oa-opendata.s3.amazonaws.com/{pmc}/{pmc}.xml" and
                list(article_anchors(item)) == [paragraph] and all(term in item["use"] for term in terms),
                "Wrong P128 role, version or specification for " + tool)
        require(row <= len(uses) and uses[row - 1]["paper_id"] == "P128" and
                uses[row - 1]["tool_id"] == tool and uses[row - 1]["version"] == version,
                "Mislinked P128 release citation for " + tool)
        citations.append(dict(paper_id="P128", tool_id=tool, tool=uses[row - 1]["tool"],
                              observation_row=str(row), version=version,
                              evidence_type="author-code", source_url=example["source_url"]))


def verify_study_regression_review(manifest, retained, uses, citations, sources):
    """P128 corroborates the package release. P137 records the R runtime only."""
    forms = manifest.get("study_regression_reporting_forms")
    script = manifest.get("p137_regression_script")
    if edition_id(manifest) != "20261225-r12":
        require(forms is None and script is None, "Unexpected regression sources for this edition")
        return
    require(digest(json.dumps([forms, script], sort_keys=True, separators=(",", ":")).encode()) ==
            "ab47609b7e9e8f6293e6817d2cafbd8b651242cb5ec7069322e41da7dd2499a2", "Missing or changed regression sources")
    items = manifest["additional_uses"]
    expected = [("P128", "vgam", "1.1-6", 56, ("multinomial logistic", "AD PRS", "predicted probabilities")),
                ("P137", "betareg", "", 84, ("beta regression", "FF-WGS", "FFPE-PS", "patient coefficients"))]
    require(len(items) == len(expected), "Expected one regression observation per paper")
    for item, (paper, tool, release, paragraph, terms) in zip(items, expected):
        pmc = retained[paper]["pmcid"] + ".1"
        require(item["paper_id"] == paper and item["tool_id"] == tool and item["version"] == release and
                all(term in item["use"] for term in terms) and item["evidence_kind"] == "article" and
                item["source_file"] == paper + ".xml" and
                item["source_url"] == f"https://pmc-oa-opendata.s3.amazonaws.com/{pmc}/{pmc}.xml" and
                list(article_anchors(item)) == [paragraph], f"Wrong regression role or release at {paper}/{paragraph}")
    if sources is not None:
        for entry in [*forms, script]:
            data = (sources / entry["source_file"]).read_bytes()
            require(digest(data) == entry["sha256"], "Changed regression source " + entry["source_file"])
            if entry is script:
                verify_p137_regression_calls(data)
    row = script["observation_row"]
    require(row <= len(uses) and uses[row - 1]["paper_id"] == script["paper_id"] and
            uses[row - 1]["tool_id"] == script["tool_id"], "Mislinked P137 script")
    form = forms[0]
    row, = form["observation_rows"]
    obs = uses[row - 1]
    require(obs["paper_id"] == form["paper_id"] and obs["tool_id"] == "vgam" and
            form["release_anchor"] == "VGAM R v" + obs["version"], "Mislinked VGAM reporting form")
    citations.append(dict(paper_id=obs["paper_id"], tool_id=obs["tool_id"], tool=obs["tool"],
                          observation_row=str(row), version=obs["version"],
                          evidence_type="pdf-visual", source_url=form["source_url"]))


def verify_proportion_power_review(manifest, retained, uses, sources):
    """P011 specifies a release in Methods. P075's form corroborates the role only."""
    forms = manifest.get("proportion_power_reporting_forms")
    if edition_id(manifest) != "20261225-r11":
        require(forms is None, "Unexpected proportion and power forms for this edition")
        return
    require(digest(json.dumps(forms, sort_keys=True, separators=(",", ":")).encode()) ==
            "019b14944ff9a41b8407b3aff8a08cebde15d97bb0946e9dc5941892ae7013ea", "Missing or changed proportion and power reporting forms")
    items = manifest["additional_uses"]
    expected = [("P011", "review-r-stats", "4.3.2", 70, ("prop.test", "two-sided", "ecDNA")),
                ("P036", "review-r-stats", "", 70, ("prop.test", "two-sided", "0.5")),
                ("P075", "pwr", "", 83, ("R pwr", "mouse experiments", "previous studies or pilots"))]
    require(len(items) == len(expected), "Expected two proportion tests and one power calculation")
    for item, form, (paper, tool, release, paragraph, terms) in zip(items, forms, expected):
        pmc = retained[paper]["pmcid"] + ".1"
        require(item["paper_id"] == paper and item["tool_id"] == tool and item["version"] == release and
                all(term in item["use"] for term in terms) and item["evidence_kind"] == "article" and
                item["source_file"] == paper + ".xml" and
                item["source_url"] == f"https://pmc-oa-opendata.s3.amazonaws.com/{pmc}/{pmc}.xml" and
                list(article_anchors(item)) == [paragraph], f"Wrong role or release at {paper}/{paragraph}")
        if "role_observation_row" in form:
            row = form["role_observation_row"]
            require(row <= len(uses) and uses[row - 1]["paper_id"] == paper and uses[row - 1]["tool_id"] == tool,
                    f"Mislinked power calculation at row {row}")
        if sources is not None:
            data = (sources / form["source_file"]).read_bytes()
            require(digest(data) == form["sha256"], "Changed reporting form for " + paper)


def verify_paralleldist_review(manifest, retained, uses, citations, sources):
    """Keep the Methods release separate from the older bibliography entry and R versions."""
    forms = manifest.get("paralleldist_reporting_forms")
    if edition_id(manifest) != "20261225-r10":
        require(forms is None, "Unexpected parallelDist forms for this edition")
        return
    require(digest(json.dumps(forms, sort_keys=True, separators=(",", ":")).encode()) ==
            "f9dc8c78741f70ab0a72dec262c45152919c94ef8790bb6ebb8fae9610f12b3b", "Missing or changed parallelDist reporting forms")
    items = manifest["additional_uses"]
    require(len(items) == 4, "Expected four parallelDist roles")
    expected = [("P054", "0.2.6", "Bray-Curtis", 69), ("P054", "0.2.6", "Jaccard", 77),
                ("P054", "0.2.6", "Bray-Curtis", 92), ("P156", "", "40-bp", 52)]
    for item, (paper, release, term, paragraph) in zip(items, expected):
        pmc = retained[paper]["pmcid"] + ".1"
        require(item["paper_id"] == paper and item["tool_id"] == "paralleldist" and
                item["version"] == release and term in item["use"] and "parDist" in item["use"] and
                item["evidence_kind"] == "article" and item["source_file"] == paper + ".xml" and
                item["source_url"] == f"https://pmc-oa-opendata.s3.amazonaws.com/{pmc}/{pmc}.xml" and
                list(article_anchors(item)) == [paragraph], f"Wrong parallelDist role at {paper}/{paragraph}")
    for form in forms:
        if sources is not None:
            data = (sources / form["source_file"]).read_bytes()
            require(digest(data) == form["sha256"], "Changed reporting form for " + form["paper_id"])
        # Only P054 gives the package release. Its form corroborates each of the three primary uses.
        for row in form["observation_rows"]:
            obs = uses[row - 1]
            require(obs["paper_id"] == form["paper_id"] and obs["tool_id"] == "paralleldist"
                    and form["release_anchor"] == "parallelDist v" + obs["version"],
                    f"Mislinked parallelDist reporting form at row {row}")
            citations.append(dict(paper_id=obs["paper_id"], tool_id=obs["tool_id"], tool=obs["tool"],
                                  observation_row=str(row), version=obs["version"],
                                  evidence_type="pdf-visual", source_url=form["source_url"]))


def verify_psych_review(manifest, retained, uses, citations, sources):
    """Attach the reporting forms to their primary observations without extra rows."""
    script = manifest.get("p130_script")
    forms = manifest.get("psych_reporting_forms")
    if edition_id(manifest) != "20261225-r8":
        require(script is None and forms is None, "Unexpected psych review for this edition")
        return
    require(digest(json.dumps([script, forms], sort_keys=True, separators=(",", ":")).encode()) ==
            "077ab090a8c698b8f9a783ae97ca7dd65223d1c54453f89c12c2900995cd029b", "Missing or changed psych source review")
    row = script["observation_row"]
    require(0 < row <= len(uses) and uses[row - 1]["paper_id"] == "P130" and
            uses[row - 1]["tool_id"] == "psych" and "polychoric" in uses[row - 1]["use_summary"],
            "Unlinked P130 script")
    if sources is not None:
        data = (sources / script["source_file"]).read_bytes()
        require(digest(data) == script["sha256"], "Changed P130 script")
        verify_p130_script(data)
    apply_release_review(forms, retained, uses, citations, sources)


def build(previous, manifest, sources=None, release_sources=None):
    papers, uses, evidence, status = [read(previous / name) for name in TABLES]
    tools = {t["tool_id"]: t for t in status}
    require(len(tools) == len(status), "Repeated tool")
    first, last = map(date.fromisoformat, manifest["window"])
    require(last.replace(year=last.year - 3) == first, "Not a three-year window")
    expired = {p["paper_id"] for p in papers if date.fromisoformat(p["first_publication_date"]) < first}
    require(expired == set(manifest["retired"]), "Retirement list differs from expired publications")
    excluded = manifest.get("scope_exclusions", [])
    if manifest["window"][1] == "2026-12-21":
        require([v["paper_id"] for v in excluded] == ["P022"], "Expected the reviewed structural RNA exclusion")
    else:
        require(not excluded, "Unreviewed scope exclusion")
    for decision in excluded:
        key = decision["paper_id"]
        original = next((p for p in papers if p["paper_id"] == key), None)
        require(original and key not in expired and original["pmcid"] == decision["pmcid"] == "PMC11779638"
                and decision["reason"].strip(), "Unlinked scope exclusion")
        if sources:
            name = decision["xml"]
            require(name == original["pmcid"] + ".1.xml", "Incorrect scope source")
            data = (sources / name).read_bytes()
            require(digest(data) == decision["source"]["sha256"] and len(data) == decision["source"]["bytes"],
                    "Changed scope source")
            require(ET.fromstring(data).findtext("./front/article-meta/article-id[@pub-id-type='doi']") ==
                    original["doi"], "Unlinked scope article")
        expired.add(key)
    result = [p for p in papers if p["paper_id"] not in expired]
    retained = {p["paper_id"]: p for p in result}
    kept = []
    index = {}
    for row, item in enumerate(uses, 1):
        if item["paper_id"] not in expired:
            kept.append(item)
            index[row] = len(kept)

    apply_summary_correction(manifest, retained, kept)
    citations = []
    for v in evidence:
        line = int(v["observation_row"])
        require(1 <= line <= len(uses) and all(v[k] == uses[line - 1][k] for k in ("paper_id", "tool_id", "tool")),
                "Prior citation does not match its observation")
        if line in index:
            citations.append(dict(v, observation_row=str(index[line])))

    cite_retained_use(manifest, retained, kept, citations, sources)
    backlog_fields, old = publish_sources(previous, manifest, tools)
    qualify_existing(manifest, tools)
    for tool in manifest["new_tools"]:
        key = tool["tool_id"]
        require(key not in tools, "Reused label " + key)
        tools[key] = tool
    for record in manifest["added"]:
        paper = record["paper"]
        result.append(paper)
        for item in record["observations"]:
            t = tools[item["tool_id"]]
            anchor = item["anchor"]
            source = record["supplement"] if anchor["section"] == "supplement" else record["xml"]
            kind = "supplementary methods" if source == record["supplement"] else "article"
            pdf = anchor["section"] == "supplement" and source.endswith(".pdf")
            field = "page" if pdf else "paragraph"
            require(anchor["section"] in {"body", "back", "supplement"} and
                    type(anchor.get(field)) is int and anchor[field] >= 1 and
                    re.fullmatch(r"[a-f0-9]{64}", anchor["sha256"]), "Invalid evidence location")
            location = f"{field} {anchor[field]}"
            suffix = "#page=" + str(anchor["page"]) if pdf else ""
            row = dict(paper_id=paper["paper_id"], tool_id=item["tool_id"], tool=t["tool"],
                       version=item["version"], use_summary=item["use"], evidence_kind=kind,
                       evidence_section=f"{item['section']} / {anchor['section']} {location}",
                       source_url=record["files"][source]["url"] + suffix)
            kept.append(row)
            if "report" in item:
                report = item["report"]
                url = record["files"][record["reporting_summary"]]["url"]
                citations.append(dict(paper_id=row["paper_id"], tool_id=row["tool_id"], tool=row["tool"],
                                      observation_row=str(len(kept)), version=report["version"],
                                      evidence_type="pdf-visual", source_url=url + "#page=" + str(report["page"])))

    release_review(previous, manifest, retained, kept, citations, release_sources)
    kept.extend(additional_uses(manifest, retained, tools, kept, sources))
    verify_psych_review(manifest, retained, kept, citations, sources)
    verify_paralleldist_review(manifest, retained, kept, citations, sources)
    verify_proportion_power_review(manifest, retained, kept, sources)
    verify_study_regression_review(manifest, retained, kept, citations, sources)
    verify_ordered_trajectories(manifest, retained, kept, citations, sources)
    verify_p051_density_review(manifest, retained)
    verify_p137_plot_review(manifest, retained, kept, sources)
    verify_webgestalt_review(manifest, retained, kept)
    verify_rerio_review(manifest, retained, kept)
    verify_medaka_review(manifest, retained, kept)
    require(len(result) == 250, "Expected 250 papers")
    for name in ("paper_id", "doi", "pmid", "pmcid"):
        ids = [p[name].strip().casefold() for p in result]
        require(all(ids) and len(set(ids)) == 250, "Duplicate or missing " + name)
    require(all(first <= date.fromisoformat(p["first_publication_date"]) <= last for p in result), "Out of window")
    require({p["journal"] for p in result} == {p["journal"] for p in papers}, "Unexpected journals")
    require({p["paper_id"] for p in result} == {row["paper_id"] for row in kept}, "Unlinked paper")
    require(len(citations) == len({v["observation_row"] for v in citations}), "Duplicate secondary citation")
    count = collections.Counter(r["tool_id"] for r in kept)
    distinct = collections.defaultdict(set)
    for u in kept:
        require(u["tool"] == tools[u["tool_id"]]["tool"] and u["use_summary"].strip() and u["source_url"],
                "Incomplete or inconsistent use")
        distinct[u["tool_id"]].add(u["paper_id"])
    current = [dict(t, papers=str(len(distinct[key])), observations=str(count[key]))
               for key, t in tools.items() if count[key]]
    by_id = {r["tool_id"]: r for r in current}
    output = {}
    for name, original, updated in zip(TABLES, (papers, uses, evidence, status), (result, kept, citations, current)):
        output[name] = table(original[0].keys(), updated)
    backlog = [dict(t, papers=by_id[t["tool_id"]]["papers"], observations=by_id[t["tool_id"]]["observations"])
               for t in old if t["tool_id"] in by_id]
    output["../public-source-backlog-" + edition_id(manifest) + ".tsv"] = table(backlog_fields, backlog)
    return output


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--edition", default="20261226-r2")
    parser.add_argument("--sources", type=Path, help="Folder containing the exact public reference files")
    parser.add_argument("--release-sources", type=Path, help="Verify the separately reviewed release files and text anchors")
    parser.add_argument("--write", action="store_true", help="Create missing tables. Existing tables must agree.")
    args = parser.parse_args()
    if not re.fullmatch(r"[0-9]{8}(?:-r(?:[2-9]|[1-9][0-9]+))?", args.edition):
        parser.error("Expected YYYYMMDD with an optional revision starting at -r2")
    date.fromisoformat(args.edition[:8])
    dest = ROOT / ("catalog-" + args.edition)
    manifest = json.loads((dest / "review.json").read_bytes())
    require(edition_id(manifest) == args.edition, "Wrong edition")
    previous = ROOT / ("catalog-" + manifest["previous"])
    for filename, checksum in manifest["baseline"].items():
        require(digest((previous / filename).read_bytes()) == checksum, "Changed baseline " + filename)
    for record in manifest["added"]:
        if args.sources:
            verify_sources(record, args.sources)
            print(record["paper"]["paper_id"], "verified original files and", len(record["observations"]), "anchors")
    if args.release_sources:
        require("release_review" in manifest, "No release review for this edition")
    outputs = build(previous, manifest, args.sources, args.release_sources)
    if manifest.get("supplementary_review"):
        print("R015 limma caption verified." if args.sources else
              "R015 limma caption was not checked. Use --sources to verify the supplementary PDF.")
    if args.release_sources:
        print("Verified release sources and text anchors. PDF pages require visual review.")
    if manifest.get("p137_plot_script"):
        print("Verified P137 plotting calls and article." if args.sources else
              "P137 sources unchecked. Supply --sources with P137.xml and fig5.R.")
    if args.edition == "20261225-r14" and not args.sources:
        print("P051 article unchecked. Supply --sources with P051.xml to check the three paragraphs.")
    if manifest.get("p128_trajectory_example"):
        print("Verified P128 article and released example." if args.sources else
              "P128 source files unchecked. Supply --sources with P128.xml and README.md.")
    if args.sources and manifest.get("study_regression_reporting_forms"):
        print("Verified P137 model calls and both reporting form hashes. Check page 1 of each form visually.")
    if args.sources and manifest.get("proportion_power_reporting_forms"):
        print("Verified three reporting form hashes. Review P011 and P036 page 1 and P075 pages 2–3 visually.")
    if args.sources and manifest.get("paralleldist_reporting_forms"):
        print("Verified P054 and P156 reporting form hashes. Check software fields visually on page 1.")
    if args.sources and manifest.get("psych_reporting_forms"):
        print("Verified P130 script and both reporting form hashes. Check PDF anchors visually.")
    if args.sources and manifest.get("additional_uses"):
        print("Verified primary files for", len(manifest["additional_uses"]), "additional observations")
    for name, data in outputs.items():
        path = dest / name
        if args.write and not path.exists():
            with path.open("xb") as f:
                f.write(data)
        require(path.read_bytes() == data, "Unexpected contents in " + name)
        print(name, len(data.splitlines()) - 1, digest(data))
    if args.edition == "20261226-r2":
        print("Checked the P054 model record. The medaka release is unknown and longread_umi remains skipped.")
    elif args.edition == "20261226":
        print("Checked the existing P110 model and Guppy records. No new article observations.")
    elif not args.sources:
        print("New study and additional-use files were not checked. Use --sources for their hashes and paragraph anchors.")


if __name__ == "__main__":
    main()
