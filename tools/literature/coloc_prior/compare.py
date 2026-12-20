# SPDX-License-Identifier: GPL-3.0-or-later
"""Check published P212 calls, original R sensitivity and direct multi-prior BF reruns."""
import argparse
import csv
import hashlib
import json
import math
from pathlib import Path
import subprocess
import tempfile
import xml.etree.ElementTree as ET
import zipfile

HERE = Path(__file__).resolve().parent


def require(ok, detail):
    if not ok:
        raise ValueError(detail)


def sha(path):
    with path.open("rb") as handle:
        return hashlib.file_digest(handle, "sha256").hexdigest()


def table(path):
    with path.open(encoding="utf-8", newline="") as handle:
        yield from csv.DictReader(handle, delimiter="\t", quoting=csv.QUOTE_NONE)


def sheet(path, number):
    with zipfile.ZipFile(path) as book:
        strings = ["".join(t.text or "" for t in x.findall(".//{*}t"))
                   for x in ET.fromstring(book.read("xl/sharedStrings.xml"))]
        with book.open(f"xl/worksheets/sheet{number}.xml") as stream:
            for _, row in ET.iterparse(stream, events=("end",)):
                if not row.tag.endswith("}row"):
                    continue
                record = {}
                for cell in row.findall("{*}c"):
                    v = cell.findtext("{*}v")
                    if v is None:
                        continue
                    key = cell.get("r").rstrip("0123456789")
                    record[key] = strings[int(v)] if cell.get("t") == "s" else v
                yield int(row.get("r")), record
                row.clear()


def prepare(src, tmp, pins):
    name = "FinnGen-R12-GRCh38-LDLR-60kb.zip"
    for key, item in pins.items():
        path = src / key
        if key == name and not path.exists():
            continue
        require(path.stat().st_size == item["bytes"] and sha(path) == item["sha256"], key)
    for endpoint, digest in pins[name]["slices"].items():
        if (src / name).exists():
            with zipfile.ZipFile(src / name) as archive:
                data = archive.read(endpoint + "/range.tsv")
        else:
            data = (src / (endpoint + ".tsv")).read_bytes()
        require(hashlib.sha256(data).hexdigest() == digest, endpoint)
        (tmp / (endpoint + ".tsv")).write_bytes(data)
    xlsx = src / "P212.xlsx"
    with zipfile.ZipFile(xlsx) as book:
        ns = ET.fromstring(book.read("xl/workbook.xml")).findall(".//{*}sheet")
        require(ns[7].get("name") == "S7" and ns[9].get("name") == "S9", "Workbook changed")
    s7 = {i: r for i, r in sheet(xlsx, 8) if 5 <= i <= 4510}
    require(len(s7) == 4506, "S7 coverage")
    with (tmp / "s7.tsv").open("w", encoding="utf-8", newline="") as stream:
        writer = csv.writer(stream, delimiter="\t", lineterminator="\n")
        writer.writerow("comparison nsnps h0 h1 h2 h3 h4 p1 p2 p12 lead_r2".split())
        for i, r in s7.items():
            writer.writerow([f"S7-{i}"] + [r[k] for k in "AE AF AG AH AI AJ".split()]
                            + ["1e-4", "1e-4", "1e-5", r["AD"]])
    return s7


def check_s7(dest, s7):
    calls = 0
    invalid = []
    negative = 0
    genes = set()
    for (i, r), d in zip(s7.items(), table(dest / "decisions.tsv"), strict=True):
        require(d["comparison"] == f"S7-{i}" and d["p212_call"] == r["AL"], ("S7 call", i))
        require(abs(float(d["source_pass_fraction"]) - float(r["AK"])) < 1e-12, ("S7 fraction", i))
        require(d["base_pass"] == str(float(r["AJ"]) >= .7).lower(), ("H4 decision", i))
        if d["p212_call"] == "Yes":
            calls += 1
            genes.add(r["O"])
        negative += int(d["negative_prior_points"])
        if d["status"] == "SOURCE_ONLY":
            invalid.append(i)
    require((calls, len(genes), len(invalid), negative) == (2252, 1342, 152, 14730), "Audit counts")
    require("SOURCE_ONLY" in (dest / "WARNINGS.md").read_text(encoding="utf8"), "Missing warning")
    return dict(rows=len(s7), reported_fraction_matches=len(s7), call_matches=len(s7),
                positives=calls, distinct_gene_ids=len(genes), source_only_excel_rows=invalid,
                negative_prior_points=negative)


def audit_s9(src, s7):
    # S9 omits H0. Only check the H4-only approximation, without replacing any missing H0.
    counts = {}
    matched = {(r["B"], r["O"], r["U"]): (r["AJ"], r["AK"])
               for r in s7.values() if r["A"] == "T2D_EUR" and r["AL"] == "Yes"}
    for i, row in sheet(src / "P212.xlsx", 10):
        if not 5 <= i <= 713:
            continue
        tissue = row["K"]
        x = counts.setdefault(tissue, dict(rows=0, differences_at_07=0, differences_at_05=0))
        x["rows"] += 1
        h, reported = float(row["AA"]), float(row["AB"])
        if tissue == "Muscle":
            expected = matched[row["B"], row["M"], row["O"]]
            require((h, reported) == tuple(map(float, expected)), ("S7/S9", i))
        for cutoff, key in ((.7, "differences_at_07"), (.5, "differences_at_05")):
            odds = [h * 10**(-3 + 4*j/99) for j in range(100)]
            frac = sum(z/(1-h+z) >= cutoff for z in odds)/100
            x[key] += abs(frac-reported) > 1e-12
    require(sum(v["rows"] for v in counts.values()) == 709 and len(matched) == 179, "S9 coverage")
    require(sum(v["differences_at_07"] for v in counts.values()) == 421, "S9 discrepancy changed")
    return counts


def comparison(args, tmp, name, filename, extra):
    out = tmp / (name + "-out")
    subprocess.run([args.java, "-jar", args.jar, "coloc-signals", "sensitivity",
                    "--summary", tmp / (filename + ".tsv"), "--out", out, "--no-config", "--no-log",
                    *extra], check=True, timeout=300)
    require(ET.parse(out / "sensitivity.svg").getroot().tag == "{http://www.w3.org/2000/svg}svg", "Invalid SVG")
    expected = table(tmp / (name + "-ref.tsv"))
    actual = table(out / "sensitivity.tsv")
    worst, negpriors, invalid = 0., 0, {}
    passing = 0
    total = 0
    ids = set()
    for a, b in zip(actual, expected, strict=True):
        total += 1
        require(a["comparison"] == b["comparison"] and a["pass"] == b["pass"].lower(), (name, total, "rule"))
        ids.add(a["comparison"])
        passing += a["pass"] == "true"
        fields = [(f"h{i}", f"PP.H{i}.abf") for i in range(5)] + [("p12", "p12")]
        if name in ("s7", "examples"):
            fields += [(f"prior_h{i}", f"H{i}") for i in range(5)]
            negpriors += float(b["H0"]) < 0
        else:
            fields += [("p1", "p1"), ("p2", "p2")]
            require(a["point"] == b["point"] and a["prior_h0"] == "NA", "Triplet mismatch")
        is_invalid = any(not 0 <= float(b[f"PP.H{i}.abf"]) <= 1 for i in range(5))
        require(is_invalid == (a["status"] == "INVALID_POSTERIOR"), (name, total, "status"))
        if is_invalid:
            k = a["comparison"]
            invalid[k] = invalid.get(k, 0) + 1
        for col, rcol in fields:
            error = abs(float(a[col])-float(b[rcol]))
            require(error <= 1e-10, (name, total, col, error))
            worst = max(worst, error)
    require(total == dict(s7=450600, examples=800, skin=24, other=18)[name], "Truncated grid")
    return dict(comparisons=len(ids), points=total, max_abs_error=worst, passes=passing,
                invalid=invalid, negative_prior_points=negpriors,
                decisions_sha256=sha(out / "decisions.tsv"), grid_sha256=sha(out / "sensitivity.tsv"))


def main():
    p = argparse.ArgumentParser(description=__doc__)
    for option in ("jar", "java", "rscript", "inputs", "report"):
        p.add_argument("--"+option, type=Path, required=True)
    args = p.parse_args()
    require(not args.report.exists(), "Use a new report path")
    pins = json.loads((HERE / "inputs.json").read_text(encoding="utf-8"))
    result = dict(jar_sha256=sha(args.jar), inputs_sha256=sha(HERE / "inputs.json"),
                  reference_sha256=sha(HERE / "reference.R"))
    with tempfile.TemporaryDirectory(prefix="coloc-prior-") as folder:
        tmp = Path(folder)
        s7 = prepare(args.inputs, tmp, pins)
        result["s9_h4_only"] = audit_s9(args.inputs, s7)
        subprocess.run([args.rscript, "--vanilla", HERE / "reference.R", args.inputs, tmp],
                       timeout=600, check=True)
        result["runtime"] = (tmp / "runtime.txt").read_text().splitlines()
        cases = {
            "s7": ("s7", ["--mode", "p212"]),
            "examples": ("examples", ["--rule", "H4 > 3*H3 & H0 < 0.1"]),
            "skin": ("pairs", ["--mode", "p219"]),
            "other": ("pairs", ["--mode", "recombine", "--grid", tmp / "grid.tsv", "--rule", "H4 > 0.5"]),
        }
        result["cases"] = {name: comparison(args, tmp, name, *values) for name, values in cases.items()}
        result["s7"] = check_s7(tmp / "s7-out", s7)
        require(sum(result["cases"]["s7"]["invalid"].values()) == 95, "Negative posterior counts")
    require(sha(args.jar) == result["jar_sha256"], "JAR changed")
    result["status"] = "PASS"
    with args.report.open("x", encoding="utf8") as stream:
        json.dump(result, stream, indent=2, sort_keys=True)
        stream.write("\n")
    print("PASS", sum(x["points"] for x in result["cases"].values()), "grid points including all P212 S7 rows")


if __name__ == "__main__":
    main()
