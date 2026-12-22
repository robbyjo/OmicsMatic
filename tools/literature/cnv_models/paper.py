# SPDX-License-Identifier: GPL-3.0-or-later
"""Audit P211's public four-model association summaries and selected traits."""
import argparse
import csv
import hashlib
import io
import json
import math
from pathlib import Path
import re
import shutil
import subprocess
import sys
import xml.etree.ElementTree as ET
from zipfile import BadZipFile, ZipFile

SOURCE = {
    "doi": "10.1016/j.ajhg.2024.08.014",
    "url": "https://pmc-oa-opendata.s3.amazonaws.com/PMC11568757.1/mmc2.xlsx",
    "bytes": 131408,
    "sha256": "a20284c41eeeb6b36a06ab8f843af69ee5188e862bfc8f262002f43f1a1cef4a",
}
COLUMNS = {"M": "DEFGH", "U": "IJKLM", "DEL": "NOPQR", "DUP": "STUVW"}
VALUES = ("estimate", "std_error", "lower95", "upper95", "p_value")
INPUT = ("trait", "family", "model", *VALUES)
OUTPUT = (*INPUT, "n", "cases", "log_p_value")
DECISIONS = ("significant", "strict_significant", "tied_models")


class Unavailable(Exception):
    """A prerequisite is absent."""


def require(condition, message):
    if not condition:
        raise ValueError(message)


def read_sheets(data):
    require(len(data) == SOURCE["bytes"] and hashlib.sha256(data).hexdigest() == SOURCE["sha256"],
            "Unexpected workbook. Restore the original unmodified " + SOURCE["url"])
    # The pinned XLSX uses workbook relationships, shared strings and sparse rows.
    with ZipFile(io.BytesIO(data)) as book:
        def xml(name):
            return ET.fromstring(book.read("xl/" + name))

        strings = ["".join(s.itertext()) for s in xml("sharedStrings.xml").iterfind("{*}si")]
        rel = "{http://schemas.openxmlformats.org/officeDocument/2006/relationships}id"
        paths = {r.get("Id"): r.get("Target") for r in xml("_rels/workbook.xml.rels")}
        sheets = {s.get("name"): paths[s.get(rel)] for s in xml("workbook.xml").iterfind("{*}sheets/{*}sheet")}

        def rows(number, first):
            path = sheets[f"Table_S{number}"].removeprefix("/xl/")
            result = []
            for row in xml(path).iterfind("{*}sheetData/{*}row"):
                if int(row.get("r")) < first:
                    continue
                cells = {}
                for c in row.iterfind("{*}c"):
                    v = c.findtext("{*}v")
                    if v:
                        column = re.sub("[0-9]", "", c.get("r"))
                        cells[column] = strings[int(v)] if c.get("t") == "s" else v
                if cells:
                    result.append(cells)
            return result

        return rows(1, 4), rows(3, 4), rows(5, 5), rows(6, 5)


def extract(workbook):
    s1, s3, s5, s6 = read_sheets(workbook.read_bytes())
    require(len(s1) == len(s3) == 117, "Expected all 117 traits in S1 and S3")
    models, winners = [], {}
    for row in s1:
        trait, family = row["A"], row["C"]
        require(trait not in winners and family in ("binary", "quantitative"),
                f"Duplicate trait or unknown outcome type in S1 for {trait}")
        candidates = []
        for label, columns in COLUMNS.items():
            # Retain the published decimal strings, including very small tail probabilities.
            record = dict(zip(INPUT, (trait, family, label, *(row[c] for c in columns)), strict=True))
            beta, se, lower, upper, p = (float(record[key]) for key in VALUES)
            require(all(math.isfinite(float(record[key])) for key in VALUES)
                    and lower <= beta <= upper and se > 0 and 0 < p <= 1,
                    f"Invalid S1 estimate for {trait} {label}")
            candidates.append(record)
        models.extend(candidates)
        candidates.sort(key=lambda r: float(r["p_value"]))
        require(float(candidates[0]["p_value"]) < float(candidates[1]["p_value"]),
                f"Unexpected minimum P tie in S1 for {trait}")
        winners[trait] = candidates[0]

    # S3 has covariate-adjusted fits. Only its exact trait labels and model names are comparable.
    labels = {row["A"]: row["B"] for row in s3}
    require(len(labels) == len(s3), "S3 has duplicate trait labels")
    common = winners.keys() & labels.keys()
    disagreements = sorted(t for t in common if winners[t]["model"] != labels[t])
    s1_only = sorted(winners.keys() - labels.keys())
    s3_only = sorted(labels.keys() - winners.keys())
    require(not disagreements and len(common) == 115
            and s1_only == ["bilirubin_disease", "mineral"]
            and s3_only == ["bilirubin_disorder", "mineral_disorder"],
            "Unexpected S1/S3 model or exact-name mismatch")

    primary = 0.05 / len(s1)
    strict = 0.05 / len(models)
    significant = {t for t, row in winners.items() if float(row["p_value"]) <= primary}
    stringent = {t for t, row in winners.items() if float(row["p_value"]) <= strict}
    lost = sorted(significant - stringent)
    require((len(significant), len(stringent)) == (46, 41)
            and lost == ["HDL", "T1D", "WHRadjBMI", "depression", "heart_rate"],
            "Unexpected primary or four-model sensitivity results")
    report = {
        "source": SOURCE,
        "scope": "Published association summaries only. No individual-level refitting.",
        "traits": len(winners), "models": len(models),
        "winning_models": counts(winners.values()),
        "primary_threshold": primary, "strict_threshold": strict,
        "primary": len(significant), "strict": len(stringent), "primary_only": lost,
        "s3": {"exact_model_agreements": len(common), "model_disagreements": disagreements,
               "s1_only": s1_only, "s3_only": s3_only},
    }
    for family, roster, name in [("quantitative", s5, "S5"), ("binary", s6, "S6")]:
        traits = {t for t, row in winners.items() if row["family"] == family}
        expected = traits & significant
        require(len(expected) == len(roster) and expected == {row["A"] for row in roster},
                f"Primary {family} traits differ from the {name} matched-control roster")
        report[family] = {
            "traits": len(traits), "models": len(traits) * len(COLUMNS),
            "winning_models": counts(winners[t] for t in traits),
            "primary": len(expected), "strict": len(traits & stringent),
            "primary_only": sorted(expected - stringent), "matched_roster": name,
        }
    return models, list(winners.values()), report


def counts(rows):
    totals = dict.fromkeys(COLUMNS, 0)
    for row in rows:
        totals[row["model"]] += 1
    return totals


def write_input(path, models):
    with path.open("x", encoding="utf-8", newline="") as out:
        writer = csv.DictWriter(out, INPUT, delimiter="\t", quoting=csv.QUOTE_NONE, lineterminator="\n")
        writer.writeheader()
        writer.writerows(models)


def verify(path, expected, report, selected):
    pending = {(r["trait"], r["model"]): r for r in expected}
    with path.open(encoding="utf-8", newline="") as stream:
        reader = csv.DictReader(stream, delimiter="\t")
        header = reader.fieldnames or []
        fields = (*OUTPUT, *DECISIONS) if selected else OUTPUT
        require(len(set(header)) == len(header) and set(fields) <= set(header),
                f"Missing or duplicate fields in {path.name}")
        for row in reader:
            where = f"{path.name} row {reader.line_num}"
            require(None not in row and None not in row.values(), f"Malformed {where}")
            reference = pending.pop((row["trait"], row["model"]), None)
            require(reference is not None and row["family"] == reference["family"],
                    f"Duplicate or unexpected trait, family or model in {where}")
            for key in VALUES:
                require(float(row[key]) == float(reference[key]), f"Changed {key} in {where}")
            p = float(reference["p_value"])
            require(math.isclose(float(row["log_p_value"]), math.log(p), rel_tol=1e-14, abs_tol=1e-14),
                    f"Incorrect log P in {where}")
            require(all(row[k] in {"", "NA"} for k in ("n", "cases")),
                    f"Unexpected sample counts in {where}. S1 does not provide these counts")
            if selected:
                require(row["tied_models"] == reference["model"], f"Incorrect tie status in {where}")
                for flag, threshold in [("significant", "primary_threshold"),
                                        ("strict_significant", "strict_threshold")]:
                    require(row[flag] == str(p <= report[threshold]).lower(), f"Wrong {flag} in {where}")
    require(not pending, f"Missing {len(pending)} records from {path.name}")


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--workbook", required=True, type=Path)
    parser.add_argument("--java", default="java")
    parser.add_argument("--jar", required=True, type=Path)
    parser.add_argument("--out", required=True, type=Path)
    args = parser.parse_args()
    try:
        if not args.workbook.is_file():
            raise Unavailable("Restore the public workbook from " + SOURCE["url"])
        models, winners, report = extract(args.workbook)
        if not args.jar.is_file():
            raise Unavailable(f"Supply the OmicsMatic executable JAR at {args.jar}")
        java = shutil.which(args.java)
        if not java:
            raise Unavailable("Install Java or supply --java with the executable path")
        args.out.mkdir(parents=True, exist_ok=False)
        source = args.out / "input.tsv"
        run = args.out / "run"
        write_input(source, models)
        proc = subprocess.run([java, "-jar", args.jar, "logistf", "cnv-summary", "--input", source,
                               "--out", run, "--no-config", "--no-log"], timeout=300)
        if proc.returncode == 3:
            raise Unavailable("Java skipped cnv-summary. Restore the prerequisites in its warnings")
        require(proc.returncode == 0, f"Java cnv-summary exited with code {proc.returncode}")
        verify(run / "models.tsv", models, report, False)
        verify(run / "selected.tsv", winners, report, True)
        with (args.out / "audit.json").open("x", encoding="utf-8", newline="\n") as out:
            json.dump(report, out, indent=2, sort_keys=True, allow_nan=False)
            out.write("\n")
    except Unavailable as exc:
        print(f"SKIP3. {exc}. Retry with a new --out directory.", file=sys.stderr)
        return 3
    except (ValueError, OSError, KeyError, BadZipFile, ET.ParseError, csv.Error, subprocess.TimeoutExpired) as exc:
        print(f"FAIL2. {exc}. Check inputs and results and retry with a new --out directory.", file=sys.stderr)
        return 2
    print(f"Verified {len(models)} estimates and {len(winners)} selections against P211.")
    return 0


if __name__ == "__main__":
    sys.exit(main())
