# SPDX-License-Identifier: GPL-3.0-or-later
"""Check R037 Table S20 and the independent S6/S9 trait join with published aggregates."""

import csv
import hashlib
import io
import math
from pathlib import Path
from statistics import correlation, mean, median
import subprocess
from urllib.request import urlopen
from xml.etree import ElementTree as ET
from zipfile import ZipFile


PMC = "https://pmc-oa-opendata.s3.amazonaws.com/PMC12675292.1/"
BOOK = (PMC + "41586_2025_9350_MOESM3_ESM.xlsx", 2093726,
        "40854e9ee36bdce7ed60e923180addc21fa514eaeaa328e28ce7ebdc361001f7")
DOC = (PMC + "41586_2025_9350_MOESM1_ESM.docx", 16706414,
       "20702a9f3e14b8b508c4b95d3b65f31122814c9a8b6f0d26e6271fbac958453c")
PAIR = "FAMILY COMPARISON ID X X_SE Y Y_SE"


def _require(ok, message):
    if not ok:
        raise ValueError(message)


def _source(pin):
    url, size, sha = pin
    with urlopen(url, timeout=120) as response:
        data = response.read()
    _require(len(data) == size and hashlib.sha256(data).hexdigest() == sha, f"Changed R037 file {url}")
    return ZipFile(io.BytesIO(data))


def _hashes(*paths):
    return {p.name: hashlib.sha256(p.read_bytes()).hexdigest() for p in paths}


def _write(path, header, records):
    with path.open("x", encoding="utf-8", newline="") as f:
        writer = csv.writer(f, delimiter="\t", lineterminator="\n")
        writer.writerow(header.split())
        writer.writerows(records)


def _read(path, header):
    with path.open(encoding="utf-8", newline="") as f:
        reader = csv.DictReader(f, delimiter="\t")
        keys = reader.fieldnames
        _require(keys and len(set(keys)) == len(keys) and set(header.split()) <= set(keys),
                 f"Missing or repeated columns in {path}")
        for row in reader:
            _require(None not in row and None not in row.values(), f"Malformed row {reader.line_num} in {path}")
            yield row


def _check(row, **values):
    for key, value in values.items():
        observed = row[key]
        ok = (observed == "NA" if value == "NA" else
              math.isclose(float(observed), float(value), rel_tol=2e-10, abs_tol=0))
        _require(ok, f"{row.get('COMPARISON', '')} {row.get('ID', '')} {key}: got {observed}, expected {value}")


def _pairs():
    def text(cell):
        return "".join(node.text or "" for node in cell.findall(".//{*}t")).strip()

    with _source(DOC) as z:
        body = ET.fromstring(z.read("word/document.xml")).find("{*}body")
    table = body.findall("{*}tbl")[2]
    rows = [[text(cell) for cell in row.findall("{*}tc")] for row in table.findall("{*}tr")]
    _require(len(rows) == 27 and rows[0][0].startswith("Table S20.") and
             rows[2] == ["Trait", "LDSC", "LDPred2", "SbayesS", "LDSC", "LDSC", "LDSC"],
             "Unexpected S20 layout")
    # LDpred2-auto has no uncertainty column. Do not infer one. SBayesS's reported
    # uncertainty is carried through, never used for weighting or a significance test.
    series = {"LDpred2-auto": 3, "SBayesS": 4, "TWB": 6, "BBJ": 8, "UKB": 10}
    pairs = {}
    for label, j in series.items():
        for row in rows[3:]:
            _require(len(row) == 12 and row[0] and row[1] and row[2], "Malformed S20 estimate")
            key = "TPMI", label, row[0]
            _require(key not in pairs, f"Repeated S20 key {key}")
            # The PLT BBJ cell contains a plain 0.017 without the usual plus-minus prefix.
            error = "NA" if j == 3 else row[j+1].removeprefix("±") or "NA"
            _require(j == 3 or bool(row[j]) == (error != "NA"), f"Unpaired uncertainty {key}")
            pairs[key] = (*key, row[1], row[2].removeprefix("±"), row[j] or "NA", error)
    _require(len(pairs) == 120, "S20 test count")
    return pairs


def _p_value(r, n):
    # Two-sided Pearson t test, evaluated independently via the power series for
    # I_(1-r^2)((n-2)/2, 1/2). Convergence is rapid for all five S20 comparisons.
    x, a = 1-r*r, (n-2)/2
    _require(0 < x < .6 and a > 0, "R037 test outside the expected range")
    term = 1.
    summands = []
    for i in range(120):
        summands.append(term/(a+i))
        term *= x*(i+.5)/(i+1)
    log_beta = math.lgamma(a)+math.lgamma(.5)-math.lgamma(a+.5)
    return x**a * math.fsum(summands) / math.exp(log_beta)


def _statistics(pairs):
    stats = {}
    for label, count in zip(("LDpred2-auto", "SBayesS", "TWB", "BBJ", "UKB"), (24, 24, 21, 17, 17)):
        group = [v for v in pairs.values() if v[1] == label and v[5] != "NA"]
        x = [float(v[3]) for v in group]
        y = [float(v[5]) for v in group]
        _require(len(group) == count, f"Unexpected overlap for {label}")
        r = correlation(x, y)
        stats[label] = dict(N=count, SKIPPED=24-count, R=r, P=_p_value(r, count),
                            MEAN_DIFFERENCE=mean(b-a for a, b in zip(x, y)),
                            MEDIAN_RATIO=median(b/a for a, b in zip(x, y)),
                            LOWER=sum(b < a for a, b in zip(x, y)),
                            HIGHER=sum(b > a for a, b in zip(x, y)),
                            EQUAL=sum(b == a for a, b in zip(x, y)))
    # Retain the differences with the supplementary narrative rather than changing the sample.
    exceptions = [v[2] for v in pairs.values() if v[1] == "SBayesS" and float(v[5]) >= float(v[3])]
    _require(exceptions == ["T-BIL"], "Changed SBayesS exception")
    for label, r, p in [("TWB", .88, 1.05e-7), ("BBJ", .90, 1.12e-6), ("UKB", .84, 2.56e-5)]:
        _require(round(stats[label]["R"], 2) == r and float(format(stats[label]["P"], ".3g")) == p,
                 f"Unexpected S20 biobank correlation {label}")
    return stats, dict(sbayess_not_lower=exceptions, twb_reported_p=1.05e-5,
                       twb_recomputed_p=stats["TWB"]["P"])


def _check_pairs(dest, pairs, stats):
    remaining = pairs.copy()
    for row in _read(dest / "pairs.tsv", PAIR+" DIFFERENCE RATIO Status Reason"):
        key = row["FAMILY"], row["COMPARISON"], row["ID"]
        _require(key in remaining, f"Unexpected or repeated S20 estimate {key}")
        _, _, _, x, sx, y, sy = remaining.pop(key)
        missing = y == "NA"
        _require(row["Status"] == ("SKIP" if missing else "OK"), f"S20 status {key}")
        _check(row, X=x, X_SE=sx, Y=y, Y_SE=sy, DIFFERENCE="NA" if missing else float(y)-float(x),
               RATIO="NA" if missing else float(y)/float(x))
    _require(not remaining, "Missing S20 estimates")
    expected = stats.copy()
    for row in _read(dest / "summary.tsv", "FAMILY COMPARISON N SKIPPED R P MEAN_DIFFERENCE MEDIAN_RATIO LOWER HIGHER EQUAL"):
        key = row["COMPARISON"]
        _require(row["FAMILY"] == "TPMI" and key in expected, f"Unexpected or repeated S20 group {key}")
        _check(row, **expected.pop(key))
    _require(not expected, "Missing S20 comparisons")


def _capture():
    with _source(BOOK) as z:
        names = [s.get("name") for s in ET.fromstring(z.read("xl/workbook.xml")).findall(".//{*}sheet")]
        strings = ["".join(t.text or "" for t in s.findall(".//{*}t"))
                   for s in ET.fromstring(z.read("xl/sharedStrings.xml"))]

        def sheet(n):
            _require(names[n-1] == f"Table.S{n}", f"S{n} moved")
            rows = {}
            xml = ET.fromstring(z.read(f"xl/worksheets/sheet{n}.xml"))
            for row in xml.findall(".//{*}row"):
                index = int(row.get("r"))
                cells = {}
                for c in row.findall("{*}c"):
                    value = c.findtext("{*}v")
                    if value is not None:
                        key = c.get("r")[:-len(str(index))]
                        cells[key] = strings[int(value)] if c.get("t") == "s" else value
                if cells:
                    rows[index] = cells
            _require(sorted(rows) == list(range(1, 293)), f"S{n} row range changed")
            return rows

        h, s = sheet(6), sheet(9)
    _require(h[2]["C"] == "TPMI" and h[3]["E"] == "observed.h2" and h[3]["J"] == "liability.h2"
             and s[2]["I"] == "r2" and s[3]["I"] == "PRS", "Unexpected S6 or S9 column mapping")
    traits, scores = {}, {}
    for i in range(4, 293):
        key, score_key = h[i]["A"], s[i]["A"]
        _require(key not in traits and score_key not in scores, "Repeated trait ID in S6 or S9")
        binary = i <= 268
        _require(("J" in h[i]) == binary and ("D" in h[i]) == binary, f"S6 trait type at row {i}")
        traits[key] = (key, "binary" if binary else "quantitative", h[i]["E"], h[i].get("J", "NA"))
        scores[score_key] = (score_key, s[i]["I"])
    _require(traits.keys() == scores.keys() and "070" in traits, "Changed S6/S9 identifiers")
    _require(sum(a != b for a, b in zip(traits, scores)) == 23, "S6/S9 order changed")
    return traits, scores


def _check_capture(path, traits, scores):
    remaining = traits.copy()
    included = {"binary": 0, "quantitative": 0}
    skipped, above = [], []
    for row in _read(path, "ID KIND H2 R2 FRACTION Decision Reason"):
        key = row["ID"]
        _require(key in remaining, f"Unexpected or repeated S6/S9 trait {key}")
        _, kind, obs, liability = remaining.pop(key)
        h2 = float(liability if kind == "binary" else obs)
        r2 = float(scores[key][1])
        decision = "SKIP" if h2 <= 0 else "INCLUDE" if r2/h2 > .5 else "EXCLUDE"
        _require(row["KIND"] == kind and row["Decision"] == decision, f"Wrong S6/S9 decision {key}")
        _check(row, H2=h2, R2=r2, FRACTION="NA" if h2 <= 0 else r2/h2)
        if decision == "SKIP":
            skipped.append(key)
        elif decision == "INCLUDE":
            included[kind] += 1
            if r2/h2 > 1:
                above.append(key)
    _require(not remaining and len(skipped) == 19 and included == {"binary": 25, "quantitative": 11},
             "Changed heritability capture totals")
    _require(sorted(above) == ["575", "714", "714.1", "715", "715.2", "T-BIL"], "Ratio over one changed")
    return dict(capture_rows=len(traits), capture_skipped=len(skipped), capture_included=sum(included.values()),
                capture_excluded=len(traits)-len(skipped)-sum(included.values()), included_by_kind=included,
                over_one=sorted(above), nonpositive=sorted(skipped), order_differences=23)


def validate(cmd, root):
    """Check all five Table S20 contrasts and all 289 exact-key S6/S9 matches."""
    root = Path(root).resolve()
    root.mkdir(parents=True, exist_ok=False)
    pairs = _pairs()
    stats, discrepancies = _statistics(pairs)
    traits, scores = _capture()
    paired, h2, prs = root / "pairs.tsv", root / "h2.tsv", root / "scores.tsv"
    dest, capture = root / "result", root / "capture"
    _write(paired, PAIR, pairs.values())
    _write(h2, "ID KIND OBSERVED_H2 LIABILITY_H2", traits.values())
    _write(prs, "ID R2", scores.values())
    subprocess.run([*cmd, "--profile", "paired", "--input", paired, "--out", dest], check=True)
    _check_pairs(dest, pairs, stats)
    subprocess.run([*cmd, "--profile", "capture", "--input", h2, "--scores", prs, "--out", capture], check=True)
    counts = _check_capture(capture / "capture.tsv", traits, scores)
    return dict(inputs=_hashes(paired, h2, prs), outputs=_hashes(dest / "pairs.tsv", dest / "summary.tsv"),
                capture_outputs=_hashes(capture / "capture.tsv"), rows=len(pairs), comparisons=len(stats),
                paired=sum(v["N"] for v in stats.values()), skipped=sum(v["SKIPPED"] for v in stats.values()),
                stats=stats, discrepancies=discrepancies, doc_sha256=DOC[2], book_sha256=BOOK[2], **counts)
