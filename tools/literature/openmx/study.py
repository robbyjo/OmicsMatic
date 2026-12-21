# SPDX-License-Identifier: GPL-3.0-or-later
"""Extract the published R049 ACE estimates, without reconstructing participant data."""
import csv
import io
from pathlib import Path
import re
import runpy
import xml.etree.ElementTree as ET
import zipfile


# Use the same two pinned inputs and sparse workbook reader as the R049 poolr audit.
# Both modules are named study.py and can be run from outside the source tree.
_poolr = runpy.run_path(str(Path(__file__).resolve().parents[1] / "poolr" / "study.py"))
_read, _sheet = _poolr["_read"], _poolr["_sheet"]
_check, _text = _poolr["_check"], _poolr["_text"]
_CELLS = "adipocyte,macrophage,MVEC"
_COVARIATES = {
    "age": "age",
    "age_cell_types": "age," + _CELLS,
    "age_bmi": "age,BMI",
    "age_bmi_cell_types": "age,BMI," + _CELLS,
}
_MODELS = {"B": "age_cell_types", "C": "age_bmi", "D": "age_bmi_cell_types"}
_PAIRS = {"adipose": (105, 138), "serum": (88, 107)}


def _record(source, row, column, label, raw, tissue="adipose", model="age", common_name=""):
    trait = label.split()[0]
    kind = "ratio" if "/" in trait else "sum" if trait in ("SFA", "MUFA", "PUFA") else "acid"
    mz, dz = _PAIRS[tissue]
    # Some worksheet cells contain the binary floating point expansion of two-decimal results.
    # Preserve the source text and compare published values at the table's precision.
    value = float(raw)
    _check(0 <= value <= 1 and abs(value - round(value, 2)) < 1e-12, f"Unexpected h2 in {source} {column}{row}")
    return dict(estimate_id=f"R049.{tissue}.{trait}.{model}", source=source, row=row, column=column,
                source_label=label, common_name=common_name, trait_id=trait, kind=kind, tissue=tissue,
                model=model, covariates=_COVARIATES[model], mz_pairs=mz, dz_pairs=dz,
                h2_raw=raw, h2=f"{value:.2f}")


def _main(article):
    rows = []
    for n in (1, 2):
        table = article.find(f".//table-wrap[@id='tbl{n}']")
        footnote = _text(table.find("table-wrap-foot"))
        _check("486 twins (210 MZ and 276 DZ)" in footnote and "adjusted for age" in footnote,
               f"Check Table {n} adipose pairs or model")
        if n == 1:
            _check("390 twins (214 DZ and 176 MZ)" in footnote, "Check Table 1 serum pairs")
        # Article row and column references count from the first header row and leftmost column.
        for i, tr in enumerate(table.iter("tr"), 1):
            cells = list(map(_text, tr))
            if i == 1:
                expected = ["Adipose fatty acid h2", "Serum fatty acid h2"] if n == 1 else ["h2"]
                _check(cells[-len(expected):] == expected, f"Check Table {n} h2 header")
            elif n == 1:
                trait, name, _, _, _, _, adipose, serum = cells
                rows.append(_record("T1", i, "G", trait, adipose, common_name=name))
                if serum != "–":
                    rows.append(_record("T1", i, "H", trait, serum, tissue="serum", common_name=name))
            else:
                label, value = cells
                rows.append(_record("T2", i, "B", label, value))
    return rows


def _sensitivity(workbook):
    strings = [_text(node) for node in ET.fromstring(workbook.read("xl/sharedStrings.xml"))]
    rows = []
    for n, count in ((3, 21), (4, 15)):
        cells = dict(_sheet(workbook, n, strings))
        headers = ["(1) adj. age and cell types", "(2) adj. age and BMI", "(3) adj. age, BMI and cell types"]
        _check([cells[2][c] for c in _MODELS] == headers, f"Check Table S{n} covariate order")
        note = cells[count + 3]["A"]
        _check("486 twins (210 MZ and 276 DZ)" in note, f"Check Table S{n} pairs")
        if n == 4:
            _check("h2>=0.15" in note, "Check Table S4 selection threshold")
        for i in range(3, count + 3):
            for c, model in _MODELS.items():
                rows.append(_record(f"S{n}", i, c, cells[i]["A"], cells[i][c], model=model))
    return rows


def _link(rows):
    # The names in S3/S4 expand some abbreviations. Join on the published fatty acid
    # identifier (including the direction of the ratio), never on row position.
    index = {(r["tissue"], r["trait_id"], r["model"]): r for r in rows}
    _check(len(index) == len(rows), "Duplicate published trait, tissue and model")
    for r in rows:
        trait, tissue = r["trait_id"], r["tissue"]
        age = index[tissue, trait, "age"]
        _check(age["source"] == ("T2" if r["kind"] == "ratio" else "T1"), "Check age-only crosslink")
        other = index.get(("serum" if tissue == "adipose" else "adipose", trait, "age"))
        if tissue == "serum":
            _check(other is not None, f"Unmatched serum trait {trait}")
        r.update(age_id=age["estimate_id"], age_h2=age["h2"],
                 delta_from_age=f"{float(r['h2']) - float(age['h2']):.2f}",
                 other_tissue_age_id=other["estimate_id"] if other else "NA")
    return index


def _summary(article, rows, index):
    ids = {node.get("pub-id-type"): _text(node) for node in article.iter("article-id")}
    totals = {s: sum(r["source"] == s for r in rows) for s in ("T1", "T2", "S3", "S4")}
    _check(totals == {"T1": 36, "T2": 15, "S3": 63, "S4": 45}, "Check published h2 counts")
    adipose = [r for r in rows if r["source"] == "T1" and r["tissue"] == "adipose"]
    serum = [r for r in rows if r["tissue"] == "serum"]
    ratios = [r for r in rows if r["source"] == "T2"]
    acids = [float(r["h2"]) for r in adipose if r["kind"] == "acid"]
    _check((len(acids), len(adipose), len(serum)) == (18, 21, 15), "Check Table 1 traits")
    article_text = _text(article.find("body"))
    screened = int(re.search(r"heritability of (\d+) product-to-precursor ratios", article_text)[1])
    _check(screened == 41 and "Fifteen product-to-precursor ratios were heritable" in article_text
           and all(float(r["h2"]) >= .15 for r in ratios), "Check the age-adjusted ratio selection")
    _check("ranged from 5% to 59%" in _text(article.find(".//abstract")), "Check abstract h2 range")
    checks = {}
    for model in _MODELS.values():
        subset = [r for r in rows if r["model"] == model]
        largest = max(subset, key=lambda r: abs(float(r["delta_from_age"])))
        checks[model] = dict(rows=len(subset),
                             differs_from_age=sum(r["h2"] != r["age_h2"] for r in subset),
                             max_absolute_change=abs(float(largest["delta_from_age"])),
                             largest_change_id=largest["estimate_id"],
                             selected_ratios_below_0_15=sum(r["kind"] == "ratio" and float(r["h2"]) < .15
                                                           for r in subset))
    changed = sum(index["adipose", r["trait_id"], "age_cell_types"]["h2"] !=
                  index["adipose", r["trait_id"], "age_bmi_cell_types"]["h2"] for r in adipose + ratios)
    return dict(
        paper="R049", doi=ids["doi"], pmid=ids["pmid"], pmcid=ids["pmcid-ver"], sha256=_poolr["PINS"].copy(),
        rows=len(rows), by_source=totals, covariates=_COVARIATES.copy(),
        complete_pairs={k: dict(mz=m, dz=d, total=m + d) for k, (m, d) in _PAIRS.items()},
        age_only=dict(adipose_acids=len(acids), adipose_sums=len(adipose) - len(acids),
                      adipose_ratios=len(ratios), serum_acids=len(serum),
                      serum_range=[min(float(r["h2"]) for r in serum), max(float(r["h2"]) for r in serum)]),
        ratios=dict(screened=screened, published=len(ratios), unpublished=screened-len(ratios),
                    age_h2_minimum=.15, exactly_at_threshold=sum(r["h2"] == "0.15" for r in ratios)),
        sensitivity=checks,
        discrepancies=dict(abstract_range=[.05, .59], adipose_acid_range=[min(acids), max(acids)],
                           adipose_acids_below_abstract_minimum=sum(v < .05 for v in acids),
                           zero_adipose_acids=acids.count(0), cell_adjusted_estimates_changed_with_bmi=changed),
        limitations=[
            "These are published estimates. Re-estimation requires the individual TwinsUK data.",
            "Only the selected age-adjusted ratios have rows. Unlisted ratios have no assigned values.",
            "Differences use the published two-decimal values and do not measure statistical significance.",
            "The article does not specify the rank offset, tie handling, or OpenMx covariate implementation.",
        ])


def prepare(refs: Path, dest: Path) -> dict:
    """Write published.tsv in source order to an existing directory and return JSON-ready counts."""
    article = ET.fromstring(_read(refs, "PMC13087407.1.xml"))
    rows = _main(article)
    with zipfile.ZipFile(io.BytesIO(_read(refs, "mmc2.xlsx"))) as workbook:
        rows.extend(_sensitivity(workbook))
    index = _link(rows)
    summary = _summary(article, rows, index)
    with (dest / "published.tsv").open("x", encoding="utf-8", newline="") as out:
        writer = csv.DictWriter(out, fieldnames=list(rows[0]), delimiter="\t", lineterminator="\n")
        writer.writeheader()
        writer.writerows(rows)
    return summary
