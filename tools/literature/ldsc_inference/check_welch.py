# SPDX-License-Identifier: GPL-3.0-or-later
"""Audit the six P203 S9 records. Test Welch only on separate synthetic data."""

import csv
import hashlib
import io
import json
import math
from pathlib import Path
import statistics
import subprocess
from urllib.request import urlopen
from xml.etree import ElementTree as ET
from zipfile import ZipFile

BOOK = ("https://pmc-oa-opendata.s3.amazonaws.com/PMC11568756.1/mmc2.xlsx", 607984,
        "07941f3c544cce9ed37f70ca9377e9521f4d13226135c53eb052b7377d8c9904")
HEADER = "ID FAMILY GROUP PROP_SNPS PROP_H2 ENRICHMENT"
SAMPLES = {
    "demo1": {"east": [1., 1.25, 1.5, 1.75], "west": [.5, 1., .625, 1.25, .75]},
    "demo2": {"west": [.125, .375, .5, .625, 1.5], "east": [.75, 1., 1.25]},
}


def _require(ok, message):
    if not ok:
        raise ValueError(message)


def _paper():
    with urlopen(BOOK[0], timeout=90) as response:
        data = response.read()
    _require((len(data), hashlib.sha256(data).hexdigest()) == BOOK[1:], "Changed P203 workbook")
    with ZipFile(io.BytesIO(data)) as z:
        sheet = ET.fromstring(z.read("xl/workbook.xml")).find("{*}sheets")[9]
        _require(sheet.get("name") == "Table S9", "Unexpected P203 sheet")
        strings = ["".join(node.itertext()) for node in ET.fromstring(z.read("xl/sharedStrings.xml"))]
        table = ET.fromstring(z.read("xl/worksheets/sheet10.xml"))
    _require(table.find("{*}dimension").get("ref") == "A1:F8", "Check S9 extent")
    cells = {}
    for c in table.findall(".//{*}c"):
        value = c.findtext("{*}v")
        if value is not None:
            cells[c.get("r")] = strings[int(value)] if c.get("t") == "s" else value
    _require([cells[k+"2"] for k in "ABCDEF"] == ["eQTL_type", "Prop._SNPs", "Prop._h2",
             "Prop._h2_std_error", "Enrichment", "GWAS_type"], "Check S9 columns")
    result = []
    for i in range(3, 9):
        group, snps, h2, reported, family = (cells[k+str(i)] for k in "ABCEF")
        _require(group == ("EUR", "EAS", "AA")[(i-3) % 3] and family == ("EAS.SCZ" if i <= 5 else "EUR.SCZ"),
                 f"Check S9 group at row {i}")
        result.append((f"S9_{i}", family, group, snps, h2, reported))
    _require(float(result[1][-1]) > float(result[0][-1]) and float(result[3][-1]) > float(result[4][-1]),
             "Check matched-population directions in Table S9")
    return result


def _tsv(path, header, rows):
    with path.open("x", encoding="utf-8", newline="") as f:
        writer = csv.writer(f, delimiter="\t", lineterminator="\n")
        writer.writerow(header.split())
        writer.writerows(rows)


def _data(path):
    with path.open(encoding="utf-8", newline="") as f:
        return list(csv.DictReader(f, delimiter="\t"))


def _check(row, **values):
    for k, expected in values.items():
        _require(math.isclose(float(row[k]), expected, rel_tol=2e-11, abs_tol=1e-14),
                 f"{row['FAMILY']} {k} expected {expected}, observed {row[k]}")


def _audit(path, expected, conflicts):
    found = _data(path / "audit.tsv")
    _require(len(found) == len(expected), "Missing or extra audit rows")
    for row, (key, name, group, snps, h2, reported) in zip(found, expected, strict=True):
        _require((row["ID"], row["FAMILY"], row["GROUP"]) == (key, name, group), "Audit identity")
        ratio = float(h2) / float(snps)
        diff = ratio - float(reported)
        _check(row, PROP_SNPS=float(snps), PROP_H2=float(h2), ENRICHMENT=float(reported),
               CALCULATED=ratio, DELTA=diff)
        flag = key in conflicts
        _require((abs(diff) > 1e-7) == flag, f"Unexpected S9 discrepancy for {key}")
        _require((row["Status"], row["Reason"]) == (("CONFLICT", "RATIO_MISMATCH") if flag else ("OK", "OK")),
                 f"Audit decision for {key}")


def _welch(a, b):
    delta = statistics.mean(a) - statistics.mean(b)
    x, y = statistics.variance(a)/len(a), statistics.variance(b)/len(b)
    t = delta/math.sqrt(x+y)
    df = (x+y)**2 / (x*x/(len(a)-1) + y*y/(len(b)-1))
    # Integrate the central t density directly by composite Simpson quadrature.
    width = abs(t)/4096
    norm = math.gamma((df+1)/2) / (math.sqrt(df*math.pi)*math.gamma(df/2))
    central = math.fsum((1 if i in (0, 4096) else 2 if i % 2 == 0 else 4)
                        * (1+(i*width)**2/df)**(-(df+1)/2) for i in range(4097))
    return dict(DIFFERENCE=delta, T=t, DF=df, P=1-2*norm*width*central/3)


def _hashes(paths):
    return {p.name: hashlib.sha256(p.read_bytes()).hexdigest() for p in paths}


def validate(cmd, root):
    root = Path(root).resolve()
    root.mkdir(parents=True, exist_ok=False)
    summary, synth, reps = (root / p for p in ("summary.tsv", "synthetic.tsv", "replicates.tsv"))
    audit, result = root / "unaudited", root / "result"
    original = _paper()
    _tsv(summary, HEADER, original)
    args = [*cmd, "--profile", "p203"]
    subprocess.run([*args, "--input", summary, "--out", audit], check=True)
    _audit(audit, original, {"S9_5"})
    skipped = _data(audit / "welch.tsv")
    _require([row["FAMILY"] for row in skipped] == ["EAS.SCZ", "EUR.SCZ"], "Expected two GWASs")
    for row in skipped:
        _require(row["Status"] == "SKIP" and row["Reason"] == "MISSING_REPLICATES"
                 and all(row[k] == "NA" for k in ("DIFFERENCE", "T", "DF", "P")),
                 "Do not infer the published Welch test from Table S9")
    warning = (audit / "WARNINGS.md").read_text(encoding="utf-8")
    _require("CONFLICT" in warning and "--replicates" in warning and "SKIPPED" in warning, "Missing actions")
    values, controls = [], []
    for family, groups in SAMPLES.items():
        for group, sample in groups.items():
            mean = statistics.mean(sample)
            controls.append((family+"_"+group, family, group, .25, mean/4, mean))
            values.extend((family, group, f"{group}{i}", x) for i, x in enumerate(sample))
    controls.append(("extra", "demo2", "third", .25, .125, .5))
    _tsv(synth, HEADER, controls)
    _tsv(reps, "FAMILY GROUP REPLICATE ENRICHMENT", values)
    subprocess.run([*args, "--input", synth, "--replicates", reps, "--out", result], check=True)
    _audit(result, controls, set())
    compared = _data(result / "welch.tsv")
    _require([row["FAMILY"] for row in compared] == list(SAMPLES), "Unexpected compared families")
    for row in compared:
        groups = SAMPLES[row["FAMILY"]]
        _require([row["GROUP_A"], row["GROUP_B"]] == list(groups)
                 and row["Status"] == row["Reason"] == "OK", "Comparison order or status")
        x, y = groups.values()
        _check(row, N_A=len(x), N_B=len(y), **_welch(x, y))
    for path in (audit, result):
        status = json.loads((path / "analysis-status.json").read_text(encoding="utf-8"))
        _require(status["exit_code"] == 0, "P203 execution failed")
    return dict(inputs=_hashes([summary, synth, reps]), outputs=_hashes([result/"audit.tsv", result/"welch.tsv"]),
                unaudited=_hashes([audit/"audit.tsv", audit/"welch.tsv"]), paper_rows=len(original), conflicts=1,
                conflict_id="S9_5", conflict_reported=float(original[2][-1]),
                conflict_calculated=float(original[2][4])/float(original[2][3]), comparisons=len(compared),
                paper_skipped=len(skipped), synthetic_replicates=len(values), source_sha256=BOOK[2])
