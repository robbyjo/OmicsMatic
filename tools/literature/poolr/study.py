# SPDX-License-Identifier: GPL-3.0-or-later
"""Read the published R049 results without reconstructing the unreported trait matrix."""
import csv
import hashlib
import io
import math
from pathlib import Path
import re
import xml.etree.ElementTree as ET
import zipfile


# https://pmc-oa-opendata.s3.amazonaws.com/PMC13087407.1/
PINS = {
    "PMC13087407.1.xml": "e58ec91d08302b3621f42d9746c16c98d5899787d970ceefe024c0696bebe860",
    "mmc2.xlsx": "3de4249c0950a89b9d93c7e30dfc100cd90fee448ea29a565784d8ab05a05636",
}
NS = "{http://schemas.openxmlformats.org/spreadsheetml/2006/main}"
MODELS = {"K": "age_cell_types", "O": "age_bmi", "S": "age_bmi_cell_types"}
GENOME = 5e-8
SUGGESTIVE = 1e-6
STUDY = GENOME / 18


def _check(condition, message):
    if not condition:
        raise ValueError("R049: " + message)


def _read(refs, name):
    data = (refs / name).read_bytes()
    _check(hashlib.sha256(data).hexdigest() == PINS[name], f"Restore the pinned copy of {name}")
    return data


def _text(node):
    return "".join(node.itertext()).strip()


def _probability(raw):
    # Retain the source precision for the Java decimal comparison.
    raw = raw.replace("−", "-").strip()
    _check(0 <= float(raw) <= 1, f"Invalid probability {raw!r}")
    return raw


def _sheet(workbook, name, strings):
    """Read the sparse cells of the three pinned sheets by column letter."""
    xml = ET.fromstring(workbook.read(f"xl/worksheets/sheet{name}.xml"))
    for row in xml.find(NS + "sheetData"):
        cells = {}
        for cell in row.findall(NS + "c"):
            value = cell.findtext(NS + "v")
            if value is not None:
                col = re.match("[A-Z]+", cell.attrib["r"])[0]
                cells[col] = strings[int(value)] if cell.get("t") == "s" else value
        if cells:
            yield int(row.attrib["r"]), cells


def _locus(source, row, trait, variant, chrom, position, p):
    return dict(source=source, row=row, trait=trait, variant=variant, chr=chrom,
                pos=int(position.replace(",", "")), p=_probability(p))


def _discovery(article, sheet5):
    table = article.find(".//table-wrap[@id='tbl3']")
    note = article.find(".//fn[@id='tblfn1']")
    _check(_text(note.find("label")) == "a" and "Bonferroni" in _text(note), "Check Table 3 footnote a")
    data = []
    for i, row in enumerate(table.iter("tr"), 1):
        cells = row.findall("td")
        if len(cells) != 12:
            continue
        # The P cell can have both footnotes a and b. Only the leading text is numeric.
        p = cells[10]
        record = _locus("T3", i, *map(_text, cells[:4]), p.text)
        marked = p.find("xref[@rid='tblfn1']") is not None
        _check(marked == (float(record["p"]) < STUDY), f"Table 3 marker disagreement on row {i}")
        data.append(dict(record, marker_a=int(marked)))
    _check(len(data) == 17 and sum(r["marker_a"] for r in data) == 6, "Check Table 3 lead rows")
    _check(all(float(r["p"]) < GENOME for r in data), "Unexpected genome-wide P in Table 3")
    for i, cells in sheet5:
        if i <= 2 or "I" not in cells:
            continue
        record = _locus("S5", i, cells["A"], "NA", cells["B"], cells["C"], cells["I"])
        _check(GENOME <= float(record["p"]) < SUGGESTIVE, f"Check suggestive P in S5 row {i}")
        data.append(dict(record, marker_a="NA"))
    _check(len(data) == 319, "Expected 302 additional suggestive associations in S5")
    return data


def _sensitivity(sheet6):
    data = []
    for i, cells in sheet6:
        if i <= 3 or "B" not in cells:
            continue
        for col, model in MODELS.items():
            record = _locus("S6", i, cells["A"], cells["B"], cells["C"], cells["D"], cells[col])
            data.append(dict(record, model=model))
    _check(len(data) == 60, "Expected 20 sensitivity rows across three models")
    return data


def _pgs(sheet12):
    rows = []
    groups = {}
    for i, cells in sheet12:
        if i <= 2:
            continue
        record = dict(source="S12", row=i, trait=cells["A"], pgs=cells["B"], n=int(cells["C"]),
                      p=_probability(cells["F"]), fdr=_probability(cells["G"]))
        rows.append(record)
        groups.setdefault(record["pgs"], []).append(record)
    _check(len(groups) == 13, "Expected 13 PGS groups")
    for group in groups.values():
        _check(len(group) == len({r["trait"] for r in group}) == 21, "Expected 21 traits per PGS")
        group.sort(key=lambda r: float(r["p"]))
        # The methods give 13 effective fatty acids per score. S12 calls its column FDR.
        # Check the observed rank formula independently of the stated Bonferroni rule.
        running = 1.0
        for rank in range(len(group), 0, -1):
            r = group[rank - 1]
            scaled = 13 * float(r["p"])
            running = min(running, scaled / rank)
            r["step_up"] = running
            r["bonferroni"] = min(1.0, scaled)
            fdr = float(r["fdr"])
            _check(abs(running - fdr) < 1e-12, f"Check S12 FDR in row {r['row']}")
            r["discrepancy"] = "FDR_differs_from_Bonferroni" if abs(r["bonferroni"] - fdr) > 1e-12 else "agree"
    return rows


def _counts(records):
    values = [float(r["p"]) for r in records]
    return dict(rows=len(values), genome_wide=sum(p < GENOME for p in values),
                suggestive=sum(p < SUGGESTIVE for p in values), study_wide=sum(p < STUDY for p in values))


def _results(refs):
    article = ET.fromstring(_read(refs, "PMC13087407.1.xml"))
    with zipfile.ZipFile(io.BytesIO(_read(refs, "mmc2.xlsx"))) as workbook:
        strings = [_text(s) for s in ET.fromstring(workbook.read("xl/sharedStrings.xml"))]
        discovery = _discovery(article, _sheet(workbook, 5, strings))
        sensitivity = _sensitivity(_sheet(workbook, 6, strings))
        pgs = _pgs(_sheet(workbook, 12, strings))
    by_model = {model: _counts(r for r in sensitivity if r["model"] == model) for model in MODELS.values()}
    summary = {
        "paper": "R049", "doi": "10.1016/j.ajhg.2025.12.008", "sha256": PINS.copy(),
        "thresholds": dict(reported_effective_tests=18, genome_wide=GENOME, suggestive=SUGGESTIVE,
                           study_wide=STUDY, printed_study_wide=2.8e-9, comparison="strictly less than"),
        "discovery": dict(_counts(discovery), table3=17, marker_a=6, marker_mismatches=0, table_s5=302),
        "sensitivity": dict(_counts(sensitivity), by_model=by_model),
        "pgs": dict(rows=len(pgs), scores=13, traits_per_score=21, reported_effective_traits=13,
                    bonferroni_below_0_05=sum(r["bonferroni"] < .05 for r in pgs),
                    fdr_below_0_05=sum(float(r["fdr"]) < .05 for r in pgs),
                    discrepant_values=sum(r["discrepancy"] != "agree" for r in pgs),
                    max_step_up_error=max(abs(r["step_up"] - float(r["fdr"])) for r in pgs),
                    discrepancy="The methods state Bonferroni. The S12 FDR column matches the minimum "
                                "13*p[j]/j over ranks j at or above each rank within each score."),
        "limitations": [
            "These are selected published associations. Counts include repeated loci across traits and models.",
            "The discovery methods mention 38 traits but enumerate 18 acids, 3 sums and 15 ratios (36 traits).",
            "The two sources omit the trait correlation matrix, poolr version, estimator and missing-data rule. "
            "Using the reported count checks the cutoffs only.",
            "S6 is a separate sensitivity analysis. The discovery thresholds are applied for comparison.",
            "The S12 step-up match is numerical. It does not identify the software or method used by the authors.",
        ],
    }
    return summary, {"discovery.tsv": discovery, "sensitivity.tsv": sensitivity, "pgs.tsv": pgs}


def prepare(refs: Path, dest: Path) -> dict:
    """Write TSV inputs for PoolrHits in source order and return the study checks."""
    summary, tables = _results(refs)
    dest.mkdir(parents=True, exist_ok=True)
    for name in tables:
        if (dest / name).exists():
            raise FileExistsError(dest / name)
    for name, records in tables.items():
        with (dest / name).open("x", encoding="utf-8", newline="") as out:
            writer = csv.DictWriter(out, fieldnames=list(records[0]), delimiter="\t", lineterminator="\n")
            writer.writeheader()
            writer.writerows(records)
    return summary
