"""Audit spatial GWAS roles and the gsMap results reported in the two cataloged studies."""
import argparse
import gzip
import hashlib
import io
import json
from pathlib import Path
import re
import sys
import xml.etree.ElementTree as ET

import openpyxl

sys.path.insert(0, str(Path(__file__).resolve().parents[1]))
from catalog_fixed_cohort import verify_fixed_cohort
from collect_omics_review import paragraphs
from missense_predictors_lookup import download, write_tsv

ROOT = Path(__file__).resolve().parents[3]
DATA = ROOT / "docs/literature/omics-2023-2026"
TOOL = re.compile(r"(?<![A-Za-z0-9_])gsMap(?![A-Za-z0-9_])", re.I)
BASE_URL = "https://pmc-oa-opendata.s3.amazonaws.com/PMC13553304.1/41588_2026_2735_MOESM"
BOOKS = {4: "b2aae2080cfc9cdbde50f786d41b94e98c6f2bb09b531d75efb10af83a7152f0",
         8: "9adbbe11e60c87810ccc8c79a1a85447fdd3f90e1dec8fbbaaa8a8661aff8bbf"}
FACTORS = ("CVD", "Metabolic", "Gastrointestinal", "Immune", "MDD")
NICHES = ("vascular infiltrating", "lesion rim", "lesion core", "periplaque white matter")
ROLE = {
    "P123": {
        "role": "spot-level spatial GWAS followed by Cauchy combination across slides within lesion condition",
        "use_summary": "The authors ran gsMap jointly on eight active and four inactive multiple sclerosis lesion slides with European-ancestry GWAS results. After learning latent representations, computing spot-specific gene scores and fitting spatial LD score regression, they pooled spot P values within each condition for six niche annotations.",
        "scope": "The aggregation uses per-spot LDSC P values and niche labels. Four paired niche results are reported in the text. The original spot-level regression results and exact gsMap version are unresolved.",
        "version_reported": None, "primary_paragraph_index": 50},
    "P131": {
        "role": "cell-type aggregation of spatial genetic associations in frontal cortex",
        "use_summary": "The authors integrated frontal-cortex CosMx data with GWAS for four disease–depression factors and depression alone. They used Cauchy P values to test 14 cell-type annotations at 0.05/14, then used separate gene-correlation and MAGMA criteria to prioritize genes.",
        "scope": "Supplementary Tables 47–51 and Figure 5c specify the 70 combinations of trait and cell annotation. Spot-level inputs and the study's gsMap version remain unresolved. The ACAT across tissues for Figure 5a and gene prioritization for Figure 5d are separate analyses.",
        "version_reported": None, "primary_paragraph_index": 46}}


def sha(data):
    return hashlib.sha256(data).hexdigest()


def require(ok, message):
    if not ok:
        raise ValueError(message)


def source_census(cache):
    papers = json.loads((DATA / "papers.json").read_bytes())
    verify_fixed_cohort(ROOT, DATA, papers)
    records = {}
    reported = None
    for paper in papers:
        raw = gzip.decompress((cache / (paper["pmcid"] + ".xml.gz")).read_bytes())
        require(sha(raw) == paper["xml_sha256"], "Changed full text for " + paper["pmcid"])
        contexts = []
        for row in paragraphs(ET.fromstring(raw)):
            if paper["paper_id"] == "P123" and row["paragraph_index"] == 21:
                reported = row
            match = TOOL.search(row["match_text"])
            if match:
                contexts.append(dict(paragraph_index=row["paragraph_index"], section=row["section"],
                                     paragraph_sha256=sha(row["text"].encode()), matched_text=match[0]))
        if contexts:
            pid = paper["paper_id"]
            require(pid in ROLE, "Additional named study: " + pid)
            records[pid] = dict(**ROLE[pid], **{key: paper[key] for key in ("doi", "pmcid", "xml_sha256")},
                                named_paragraphs=contexts)
    require(records.keys() == ROLE.keys() and reported is not None, "Unexpected named study set.")
    return dict(checked_papers=len(papers), roles=dict(gsmap=records)), reported


def reported_ms(row, work):
    text = row["text"]
    quoted = re.findall(r"\(P = ([^;)]+)", text)
    require(len(quoted) == 2 and "active lesion" in text and "inactive lesion" in text and
            "VI, LR, LC and periplaque white matter" in text, "Published niche ordering changed.")
    values = []
    for condition, clause in zip(("active", "inactive"), quoted):
        numbers = re.findall(r"(?:\d+(?:\.\d+)? × 10−\d+|0\.\d+)", clause)
        require(len(numbers) == 4, "Unexpected published niche P values.")
        values.extend((condition, label, t.replace(" × 10−", "e-")) for label, t in zip(NICHES, numbers))
    write_tsv(work / "P123-reported-niches.tsv", ("condition", "niche", "paper_reported_p"), values)
    return dict(source="https://doi.org/10.1038/s41588-026-02741-5", result_section=row["section"],
                paragraph_index=row["paragraph_index"], paragraph_sha256=sha(text.encode()), reported_niches=4,
                total_niches_modeled=6, active_slides=8, inactive_slides=4,
                comparisons=[dict(condition=c, annotation=n, paper_reported_p=p) for c, n, p in values],
                limitation="These eight printed, rounded results are targets for a replay. An exact spot-level recalculation requires the original per-slide spatial LDSC P values and niche labels.")


def workbook(number):
    url = BASE_URL + str(number) + "_ESM.xlsx"
    blob = download(url)
    require(sha(blob) == BOOKS[number], "Published workbook checksum changed.")
    return openpyxl.load_workbook(io.BytesIO(blob), read_only=True, data_only=True), dict(
        url=url, sha256=BOOKS[number], bytes=len(blob))


def reported_mdd(work):
    supplement, source = workbook(4)
    figure, fig_source = workbook(8)
    groups = {}
    records = []
    try:
        panel = list(figure["Figure_5c"].values)
        header = ("p_cauchy", "p_median", "annotation")
        for index, factor in enumerate(FACTORS):
            sheet = "ST" + str(47 + index)
            block = index * 17
            rows = list(supplement[sheet].values)
            require(len(rows) == 17 and rows[2][:3] == header and panel[block][0].strip() == factor and
                    panel[block+1] == header, "Figure or supplement headings differ.")
            data = [row[:3] for row in rows[3:]]
            require(data == panel[block+2:block+16] and len({r[2] for r in data}) == 14,
                    "Published workbooks disagree on " + factor)
            significant = [label for p, median, label in data if p < 0.05/14]
            groups[factor] = dict(supplement_sheet=sheet, annotations=14, significant=significant)
            records.extend((factor, label, p, median, str(p < 0.05/14).lower()) for p, median, label in data)
    finally:
        supplement.close()
        figure.close()
    write_tsv(work / "P131-reported-cell-types.tsv", ("trait", "annotation", "p_cauchy", "p_median",
                                                     "below_paper_threshold"), records)
    common = set.intersection(*(set(g["significant"]) for g in groups.values()))
    return dict(source="https://doi.org/10.1038/s41588-026-02735-3", figure="5c", workbooks=[source, fig_source],
                annotations=14, traits=5, compared_trait_annotation_pairs=len(records),
                matched_numeric_cells=2*len(records), threshold_operation="p_cauchy < 0.05 / 14",
                groups=groups, significant_in_all_five=sorted(common),
                limitation="These comparisons verify reported outputs and their interpretation. The deposited workbooks do not contain the pre-aggregation per-spot P values.")


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--xml-cache", required=True, type=Path)
    parser.add_argument("--work", required=True, type=Path)
    args = parser.parse_args()
    args.work.mkdir(exist_ok=False)
    roles, row = source_census(args.xml_cache)
    results = dict(P123=reported_ms(row, args.work), P131=reported_mdd(args.work))
    for name, payload in (("SOURCE-ROLES.json", roles), ("PAPER-RESULTS.json", results)):
        (args.work / name).write_bytes((json.dumps(payload, indent=2, ensure_ascii=False) + "\n").encode())


if __name__ == "__main__":
    main()
