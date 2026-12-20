#!/usr/bin/env python3
# SPDX-License-Identifier: GPL-3.0-or-later
"""Check multi-ancestry binary pooling against Wang et al. Supplementary Table 16."""
import argparse
import csv
import hashlib
import io
import json
import math
import re
import shutil
import subprocess
import tempfile
import urllib.request
import zipfile
from collections import Counter
from pathlib import Path
from xml.etree import ElementTree as ET

URL = "https://pmc-oa-opendata.s3.amazonaws.com/PMC8458098.1/41586_2021_3855_MOESM3_ESM.zip"
ZIP_SHA = "2e30a23fb6e8a5c13cd0ed0719aee92547ff988140857a6feca8d2b3e1ff1926"
BOOK = "Supp table 16 - Pan-ancestry binary collapsing.xlsx"
BOOK_SHA = "a790e24315abf284b0fb918d4a4e1ad626956b5e5bbebad896e6b6ce7c4db4ab"
NS = "{http://schemas.openxmlformats.org/spreadsheetml/2006/main}"
ANCESTRIES = ("EUR", "AFR", "SAS", "EAS")
COLUMNS = ("CaseQ", "CaseNQ", "CtrlQ", "CtrlNQ")
TARGETS = dict(estimate="cmh_odds_ratio", lower="cmh_lci", upper="cmh_uci", p="cmh_pValue")
REFINED = dict(refined_or="cmh_odds_ratio", refined_lower="cmh_lci", refined_upper="cmh_uci")
FIELDS = {**TARGETS, **REFINED}


def require(ok, reason):
    if not ok:
        raise ValueError(reason)


def sha(path):
    h = hashlib.sha256()
    with path.open("rb") as stream:
        for block in iter(lambda: stream.read(1048576), b""):
            h.update(block)
    return h.hexdigest()


def rows():
    with urllib.request.urlopen(URL, timeout=180) as response:
        payload = response.read(58810152)
    require(hashlib.sha256(payload).hexdigest() == ZIP_SHA, "Different Wang supplementary ZIP")
    with zipfile.ZipFile(io.BytesIO(payload)) as archive:
        book = archive.read(BOOK)
    del payload
    require(hashlib.sha256(book).hexdigest() == BOOK_SHA, "Different Table 16 workbook")
    with zipfile.ZipFile(io.BytesIO(book)) as archive:
        names = [s.get("name") for s in ET.fromstring(archive.read("xl/workbook.xml")).iter(NS + "sheet")]
        require(names == ["Supp table 16"], "Unexpected worksheet")
        shared = ["".join(x.itertext()) for x in ET.fromstring(archive.read("xl/sharedStrings.xml")).iter(NS + "si")]
        with archive.open("xl/worksheets/sheet1.xml") as stream:
            for _, row in ET.iterparse(stream, events=("end",)):
                if row.tag != NS + "row":
                    continue
                line = int(row.attrib["r"])
                cells = {}
                for c in row.iter(NS + "c"):
                    text = c.findtext(NS + "v")
                    if text:
                        col = re.match("[A-Z]+", c.attrib["r"])[0]
                        cells[col] = shared[int(text)] if c.get("t") == "s" else text
                row.clear()
                if line == 1:
                    header = cells
                    required = {"phenotype", "genotype", "ngroups", "model", *TARGETS.values()}
                    required.update(a + "_" + k for a in ANCESTRIES for k in COLUMNS)
                    require(required <= set(header.values()), "Missing Table 16 columns")
                elif cells:
                    yield line, {header[k]: v for k, v in cells.items() if k in header}


def design(row):
    """Eligibility uses counts only. No reference estimates or Java outputs enter the selection."""
    strata = []
    if not row.get("ngroups", "").isdigit() or int(row["ngroups"]) < 2:
        return "fewer_than_two_groups"
    for group in ANCESTRIES:
        values = [row.get(group + "_" + col, "NA") for col in COLUMNS]
        if all(v == "NA" for v in values):
            continue
        if not all(v.isdigit() for v in values):
            return "incomplete_counts"
        a, b, c, d = map(int, values)
        if a + b < 5 or c + d == 0:
            return "ineligible_stratum"
        strata.append((group, a, b, c, d))
    if len(strata) != int(row["ngroups"]):
        return "group_count_mismatch"
    # Largest supports first bound convolution work for any ordering, including degenerate strata.
    widths = sorted((1 + min(a+b, c+d, a+c, b+d) for _, a, b, c, d in strata), reverse=True)
    states, terms = 1, 0
    for width in widths:
        terms += states * width
        states += width - 1
    if states > 100000 or terms > 25000000:
        return "work_bound"
    if states == 1:
        return "constant_conditional_support"
    return strata, states, terms


def panel():
    eligible, excluded = [], Counter()
    for line, row in rows():
        item = design(row)
        if isinstance(item, str):
            excluded[item] += 1
        else:
            eligible.append((line, row, *item))
    require(len(eligible) >= 200, "Too few eligible comparisons for fixed design")
    # First hundred eligible rows, then the centers of 100 equal bins of the remaining rows.
    selected = eligible[:100] + [eligible[100 + (2 * i + 1) * (len(eligible) - 100) // 200] for i in range(100)]
    require(len(eligible) == 60052 and excluded == {"work_bound": 2, "ineligible_stratum": 10},
            "Unexpected Table 16 eligibility population")
    cases = {}
    for line, row, strata, states, terms in selected:
        key = (f"Wang{line:07d}", row["genotype"], row["model"])
        require(key not in cases, "Repeated worksheet row")
        cases[key] = line, row, strata, states, terms
    return cases, dict(eligible=len(eligible), excluded=dict(excluded),
                       design="First 100 eligible rows plus midpoints of 100 bins over the remainder",
                       max_states=max(v[3] for v in cases.values()), max_terms=max(v[4] for v in cases.values()))


def number(value):
    if value in ("NA", "", None):
        return None
    x = float(value)
    return x if math.isfinite(x) else str(x)


def compare(cases, pooled, path):
    with pooled.open(encoding="utf-8", newline="") as stream:
        actual = list(csv.DictReader(stream, delimiter="\t", strict=True))
    keys = [(r["trait"], r["gene"], r["mask"]) for r in actual]
    require(keys == sorted(cases), "Output identities or row order differ from the chosen panel")
    metrics = {name: [] for name in FIELDS}
    records = []
    for key, output in zip(keys, actual):
        line, raw, strata, states, terms = cases[key]
        require(output["method"] == "EXACT_CMH" and int(output["eligible"]) == len(strata),
                f"Unexpected method or group count at row {line}")
        informative = sum(min(a+b, c+d, a+c, b+d) > 0 for _, a, b, c, d in strata)
        require(int(output["informative"]) == informative, f"Mismatch in informative strata at row {line}")
        record = dict(panel="first" if len(records) < 100 else "spaced", sheet_row=line,
                      trait=key[0], phenotype=raw["phenotype"], gene=key[1], mask=key[2],
                      ancestries=",".join(s[0] for s in strata), states=states, terms_bound=terms,
                      eligible=len(strata), informative=int(output["informative"]), status=output["status"])
        for name, source in FIELDS.items():
            published, computed = number(raw.get(source)), number(output[name])
            record[source], record[name] = published, computed
            absolute = relative = None
            if isinstance(published, float) and isinstance(computed, float):
                absolute = abs(computed - published)
                if published:
                    relative = absolute / abs(published)
                elif computed == 0:
                    relative = 0.0
            record[name + "_absolute_error"] = absolute
            record[name + "_relative_error"] = relative
            metrics[name].append((line, absolute, relative))
        records.append(record)
    with path.open("x", encoding="utf-8", newline="") as stream:
        writer = csv.DictWriter(stream, fieldnames=list(records[0]), delimiter="\t", lineterminator="\n")
        writer.writeheader()
        writer.writerows(records)
    hbb = records[0]
    require(hbb["sheet_row"] == 2 and hbb["gene"] == "HBB" and hbb["eligible"] == 4 and
            hbb["mask"] == "ptv5pcnt", "Missing prespecified HBB benchmark")
    summary = {}
    for name, series in metrics.items():
        absolute = [(a, i) for i, a, _ in series if a is not None]
        relative = [(r, i) for i, _, r in series if r is not None]
        summary[name] = dict(finite_pairs=len(absolute), nonfinite_or_missing=len(series)-len(absolute),
                             unequal_finite_pairs=sum(a != 0 for a, _ in absolute),
                             max_absolute_error_and_row=max(absolute, default=None),
                             max_relative_error_and_row=max(relative, default=None))
    return dict(discrepancies=summary, hbb=hbb, statuses=dict(Counter(r["status"] for r in records)),
                groups=dict(Counter(r["eligible"] for r in records)), rows=len(records))


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--java", required=True)
    parser.add_argument("--jar", type=Path, required=True)
    parser.add_argument("--out", type=Path, required=True)
    args = parser.parse_args()
    if args.out.exists() or args.out.is_symlink():
        parser.error("--out must be a new directory")
    executable = shutil.which(args.java)
    if not executable:
        parser.error("--java must identify a Java executable")
    java = str(Path(executable).resolve(strict=True))
    jar = args.jar.resolve(strict=True)
    jar_hash = sha(jar)
    cases, selection = panel()
    args.out.mkdir()
    comparison = args.out / "comparison.tsv"
    with tempfile.TemporaryDirectory(prefix="wang-") as temp:
        folder = Path(temp)
        data = folder / "binary.tsv"
        with data.open("x", encoding="utf-8", newline="") as stream:
            writer = csv.writer(stream, delimiter="\t", lineterminator="\n")
            writer.writerow(["trait", "gene", "mask", "ancestry", "case_carriers", "case_noncarriers",
                             "control_carriers", "control_noncarriers"])
            for key in sorted(cases):
                # Preserve panel order in the workbook. Tiny masses can round differently after reordering.
                for stratum in cases[key][2]:
                    writer.writerow([*key, *stratum])
        out = folder / "pooled"
        subprocess.run([java, "-jar", str(jar), "ukb-collapse-meta", "binary", "--input", str(data),
                        "--out", str(out), "--no-config", "--no-log"], cwd=temp, stdin=subprocess.DEVNULL,
                       check=True, timeout=900)
        report = compare(cases, out / "pooled.tsv", comparison)
        report.update(input_sha256=sha(data), pooled_sha256=sha(out / "pooled.tsv"))
        # Expose sensitivity to reordering as an independent, explicitly labelled run.
        with data.open(encoding="utf-8", newline="") as stream:
            header, *body = csv.reader(stream, delimiter="\t")
        ordered = folder / "alphabetical.tsv"
        with ordered.open("x", encoding="utf-8", newline="") as stream:
            writer = csv.writer(stream, delimiter="\t", lineterminator="\n")
            writer.writerow(header)
            writer.writerows(sorted(body, key=lambda r: r[:4]))
        alternate = folder / "alphabetical"
        subprocess.run([java, "-jar", str(jar), "ukb-collapse-meta", "binary", "--input", str(ordered),
                        "--out", str(alternate), "--no-config", "--no-log"], cwd=temp, stdin=subprocess.DEVNULL,
                       check=True, timeout=900)
        report["alphabetical_order"] = compare(cases, alternate / "pooled.tsv",
                                               args.out / "alphabetical-comparison.tsv")
        report["alphabetical_order"]["input_sha256"] = sha(ordered)
        report["alphabetical_order"]["pooled_sha256"] = sha(alternate / "pooled.tsv")
    require(sha(jar) == jar_hash, "JAR changed during comparison")
    hbb = report["hbb"]
    # Only the prespecified row gates numerical success. Keep every other discrepancy visible.
    passed = all(hbb[k + "_relative_error"] is not None and hbb[k + "_relative_error"] <= 1e-7 for k in TARGETS)
    with comparison.open(encoding="utf-8", newline="") as stream:
        checks = list(csv.DictReader(stream, delimiter="\t"))
    for record in checks:
        for original, actual in (("cmh_odds_ratio", "estimate"), ("cmh_lci", "lower"),
                                 ("cmh_uci", "upper"), ("cmh_pValue", "p")):
            x, y = float(record[original]), float(record[actual])
            if x != y and (x == 0 or abs(y / x - 1) > 1e-7 or not 0 < y / x):
                passed = False
    report.update(paper="10.1038/s41586-021-03855-y", source_url=URL, archive_sha256=ZIP_SHA,
                  workbook=BOOK, workbook_sha256=BOOK_SHA, selection=selection,
                  jar_sha256=jar_hash, verifier_sha256=sha(Path(__file__)), comparison_sha256=sha(comparison),
                  status="PASS" if passed else "FAIL", gate="All 200 source-style odds ratios, limits and p-values within 1e-7 relative, exact zero and infinity",
                  scope="Wang 2021 binary pan-ancestry controls, distinct from R047. Refined inversion is descriptive.")
    with (args.out / "summary.json").open("x", encoding="utf-8") as stream:
        json.dump(report, stream, indent=2, allow_nan=False)
        stream.write("\n")
    require(passed, "Wang panel comparison failed. Inspect summary.json and comparison.tsv.")
    print("Checked Wang Table 16. See comparison.tsv for all 200 rows and summary.json for discrepancy counts.")


if __name__ == "__main__":
    main()
