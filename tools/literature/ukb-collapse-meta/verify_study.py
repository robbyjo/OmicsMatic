#!/usr/bin/env python3
# SPDX-License-Identifier: GPL-3.0-or-later
"""R047 single-contributing-ancestry controls from published aggregate Tables 12 and 14."""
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

BASE = "https://pmc-oa-opendata.s3.amazonaws.com/PMC12443626.1/41586_2025_9272_MOESM"
SOURCES = {
    12: (BASE + "7_ESM.xlsx", 78092, "e987f86ebd1cb5df19083ecc8a5a9612f1db751c7a09a923a6c8f32d38c1de14"),
    14: (BASE + "8_ESM.xlsx", 393135, "3e014d07a029f00a5977aa9203d2346078d51e28fb606059374bbcbe84da3d26"),
}
NS = "{http://schemas.openxmlformats.org/spreadsheetml/2006/main}"
KEY = ("trait", "gene", "mask")
COUNTS = ("case_carriers", "case_noncarriers", "control_carriers", "control_noncarriers")
POOLED = ("trait gene mask eligible informative method estimate lower upper se statistic p "
          "corrected_statistic corrected_p q q_p i_squared status asymptotic_statistic asymptotic_p asymptotic_or log10_p "
          "refined_or refined_lower refined_upper").split()
Z95 = 1.959963984540054


def require(ok, message):
    if not ok:
        raise ValueError(message)


def digest(path):
    h = hashlib.sha256()
    with path.open("rb") as stream:
        for chunk in iter(lambda: stream.read(1 << 20), b""):
            h.update(chunk)
    return h.hexdigest()


def workbook(table):
    """Read the two relevant sheets only, after verifying the entire response in memory."""
    url, size, sha = SOURCES[table]
    with urllib.request.urlopen(url, timeout=90) as response:
        payload = response.read(size + 1)
    require(len(payload) == size and hashlib.sha256(payload).hexdigest() == sha,
            f"Supplementary Table {table} has changed. Check its edition before proceeding.")
    result = {}
    with zipfile.ZipFile(io.BytesIO(payload)) as archive:
        shared = ["".join(x.itertext()) for x in ET.fromstring(archive.read("xl/sharedStrings.xml")).iter(NS + "si")]
        sheets = ET.fromstring(archive.read("xl/workbook.xml")).iter(NS + "sheet")
        for index, sheet in enumerate(sheets, 1):
            name = sheet.attrib["name"]
            if name not in ("Binary", "Quantitative"):
                continue
            header, rows = {}, []
            root = ET.fromstring(archive.read(f"xl/worksheets/sheet{index}.xml"))
            for row in root.iter(NS + "row"):
                number = int(row.attrib["r"])
                cells = {}
                for cell in row.iter(NS + "c"):
                    text = cell.findtext(NS + "v")
                    if text is None:
                        continue
                    column = re.match("[A-Z]+", cell.attrib["r"])[0]
                    cells[column] = shared[int(text)] if cell.get("t") == "s" else text
                if number == 1:
                    header = cells
                elif cells:
                    rows.append((number, {header[k]: v for k, v in cells.items() if k in header}))
            result[name.lower()] = rows
    return result


def controls(kind, traits, tests):
    binary = kind == "binary"
    traits_by_id = {r["FieldID"]: (i, r) for i, r in traits}
    require(len(traits_by_id) == len(traits), f"Duplicate Table 12 {kind} phenotype")
    require(len(tests) == (222 if binary else 1137), f"Unexpected Table 14 {kind} population")
    selected, eligible = {}, Counter()
    for line, row in tests:
        for source in ("wes", "wgs"):
            def field(name):
                return row[name + "." + source]
            if int(field("k")) != 1:
                continue
            trait = row["Phenotype"].split("#", 1)[0]
            reference_line, info = traits_by_id[trait]
            key = (trait, row["Gene"], source.upper() + "_" + field("model"))
            require(key not in selected, f"Repeated control {key}")
            eligible[source] += 1
            if binary:
                groups = {anc: int(info[anc + "_cases"]) for anc in ("NFE", "ASJ", "AFR", "EAS", "SAS")}
                included = [anc for anc, n in groups.items() if n >= 5]
                cases, controls_n = int(field("Ncases")), int(field("Ncontrols"))
                require(included == ["NFE"] and groups["NFE"] == cases, f"Unresolved ancestry for {key}")
                x, y = int(field("QVcases")), int(field("QVcontrols"))
                require(x + y == int(field("ncarriers")) and cases + controls_n == int(field("nSamples")),
                        f"Inconsistent carrier totals for {key}")
                data = (x, cases - x, y, controls_n - y)
                require(min(data) > 0, f"Unexpected empty cell for {key}")
                ancestry = "NFE"
                targets = ("cmh_odds_ratio", "cmh_lci", "cmh_uci", "cmh_p")
            else:
                # Table 12 gives phenotype sample counts, not the ancestry contributing a usable fit.
                ancestry = "UNREPORTED"
                data = (float(field("beta_inv_var")), float(field("se_inv_var")))
                targets = ("beta_inv_var", "LCI", "UCI", "p_inv_var")
            published = tuple(float(field(k)) for k in targets)
            selected[key] = (ancestry, data, published, reference_line, line)
    expected = {"wes": 6, "wgs": 6} if binary else {"wes": 28, "wgs": 27}
    require(eligible == expected, f"Table 14 {kind} k=1 counts changed: {eligible}")
    return selected


def fisher(a, b, c, d):
    """Two-sided conditional tail by integer hypergeometric weights for these small margins."""
    cases, controls_n, carriers = a + b, c + d, a + c
    masses = [math.comb(cases, i) * math.comb(controls_n, carriers - i)
              for i in range(min(cases, carriers) + 1)]
    return sum(x for x in masses if x <= masses[a]) / sum(masses)


def independent(binary, data):
    if binary:
        a, b, c, d = data
        estimate = a * d / (b * c)
        radius = 1.96 * math.sqrt(sum(1 / x for x in data))
        return estimate, estimate * math.exp(-radius), estimate * math.exp(radius), fisher(*data)
    beta, se = data
    return beta, beta - Z95 * se, beta + Z95 * se, math.erfc(abs(beta / se) / math.sqrt(2))


def compare(kind, selected, pooled, target):
    binary = kind == "binary"
    with pooled.open(encoding="utf-8", newline="") as stream:
        reader = csv.DictReader(stream, delimiter="\t", strict=True)
        require(reader.fieldnames == POOLED, "Unexpected pooled.tsv schema")
        rows = list(reader)
    require([tuple(r[k] for k in KEY) for r in rows] == sorted(selected), f"Missing, reordered or extra {kind} keys")
    fields = ("estimate", "lower", "upper", "p")
    errors = {k: [] for k in (*fields, "log10_p", "relative_p")}
    with target.open("x", encoding="utf-8", newline="") as stream:
        writer = csv.writer(stream, delimiter="\t", lineterminator="\n")
        writer.writerow([*KEY, "ancestry", "table12_row", "table14_row", "method", "status",
                         "reported_se", "computed_se",
                         *("reported_" + k for k in fields), *("computed_" + k for k in fields),
                         *("abs_delta_" + k for k in errors)])
        for key, row in zip(sorted(selected), rows):
            ancestry, data, reported, line12, line14 = selected[key]
            require(row["eligible"] == row["informative"] == "1", f"Incorrect eligible counts for {key}")
            require(row["method"] == ("FISHER" if binary else "WALD"), f"Wrong method for {key}")
            actual = tuple(float(row[k]) for k in fields)
            expected = independent(binary, data)
            for k, observed, value in zip(fields, actual, expected):
                require(math.isfinite(observed) and math.isclose(observed, value, rel_tol=1e-8),
                        f"{key} {k}: {observed} differs from independent {value}")
            if not binary:
                require(math.isclose(float(row["se"]), data[1], rel_tol=1e-12) and
                        math.isclose(actual[0], data[0], rel_tol=1e-12), f"Single-effect identity failed for {key}")
            deltas = [abs(x - y) for x, y in zip(actual, reported)]
            deltas += [abs(math.log10(actual[3]) - math.log10(reported[3])), deltas[3] / reported[3]]
            if binary:
                require(max(deltas[:3]) <= 5.01e-5 and deltas[-1] < 5e-4,
                        f"Binary result exceeds published precision for {key}")
            for field, delta in zip(errors, deltas):
                errors[field].append(delta)
            writer.writerow([*key, ancestry, line12, line14, row["method"], row["status"],
                             "NA" if binary else data[1], row["se"], *reported, *actual, *deltas])
    return {"rows": len(rows), "eligible_by_source": dict(Counter(k[2].split("_")[0] for k in selected)),
            "published_max_absolute_differences": {k: max(v) for k, v in errors.items()},
            "statuses": dict(Counter(r["status"] for r in rows)),
            "comparison_sha256": digest(target), "pooled_sha256": digest(pooled)}


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--java", required=True)
    parser.add_argument("--jar", type=Path, required=True)
    parser.add_argument("--out", type=Path, required=True)
    args = parser.parse_args()
    if args.out.exists() or args.out.is_symlink():
        parser.error("--out must be a new directory")
    java = shutil.which(args.java)
    if not java:
        parser.error("--java must identify an available Java executable")
    java = str(Path(java).resolve(strict=True))
    jar = args.jar.resolve(strict=True)
    jar_sha = digest(jar)
    traits, tests = workbook(12), workbook(14)
    report = {
        "paper": "10.1038/s41586-025-09272-9", "jar_sha256": jar_sha, "verifier_sha256": digest(Path(__file__)),
        "sources": {k: dict(url=u, bytes=n, sha256=h) for k, (u, n, h) in SOURCES.items()},
        "scope": "Table 14 k=1 controls only. Multi-ancestry CMH and inverse-variance pooling require unavailable strata.",
        "binary_scope": "Table 12 identifies NFE alone with at least five cases. Compare two-sided Fisher and Wald OR intervals.",
        "quantitative_scope": "Pooled beta and SE reused as single-effect inputs. Ancestry unknown. "
                              "Differences from published P values and intervals are reported separately.",
    }
    args.out.mkdir()
    with tempfile.TemporaryDirectory(prefix="r047-") as temp:
        for kind in ("binary", "quantitative"):
            selected = controls(kind, traits[kind], tests[kind])
            input_file = Path(temp) / (kind + ".tsv")
            with input_file.open("x", encoding="utf-8", newline="") as stream:
                writer = csv.writer(stream, delimiter="\t", lineterminator="\n")
                writer.writerow([*KEY, "ancestry", *(COUNTS if kind == "binary" else ("beta", "se"))])
                for key in sorted(selected):
                    ancestry, data = selected[key][:2]
                    writer.writerow([*key, ancestry, *data])
            out = Path(temp) / kind
            subprocess.run([java, "-jar", str(jar), "ukb-collapse-meta", kind, "--input", str(input_file),
                            "--out", str(out), "--no-config", "--no-log"], cwd=temp, stdin=subprocess.DEVNULL,
                           check=True, timeout=120)
            report[kind] = compare(kind, selected, out / "pooled.tsv", args.out / (kind + "-comparison.tsv"))
            report[kind]["input_sha256"] = digest(input_file)
    require(digest(jar) == jar_sha, "JAR changed during verification")
    report["status"] = "PASS"
    with (args.out / "summary.json").open("x", encoding="utf-8") as stream:
        json.dump(report, stream, indent=2, allow_nan=False)
        stream.write("\n")
    print("Verified 12 binary and 55 quantitative single-ancestry controls. See summary.json for published differences.")


if __name__ == "__main__":
    main()
