# SPDX-License-Identifier: GPL-3.0-or-later
"""R047 Table S24. Recompute lane and field decisions from the pinned Word table."""
import argparse
from collections import Counter
from decimal import Decimal, localcontext
import hashlib
import json
from pathlib import Path
import shutil
import subprocess
import tempfile
from xml.etree import ElementTree
from zipfile import ZipFile


SUPPLEMENT = "6321a014eb442239930e6ccc830256e4cf351950671a9c5f0c484a9b286d4b13"
LANES = "sample_id lane status flags unavailable_count failure_flags joint_calling_flags strict_flags"
METRICS = "sample_id lane metric observed min max code result"
MISSING = ("", ".", "NA", "n/A", "null", "NaN", "+NaN", "-nan")
CODES = "CQNGBADUPoImdcO"
# Dense bamqc_summary.py uses end=' ' in distinct groups for write_header and write_line.
COMMON_PAD = {5, 8, *range(10, 27, 2), 27, 28, 29, 30, 33, 36, 38, 41, 44, 47, 49, 51, 54, 57}


def sha(path):
    with path.open("rb") as f:
        return hashlib.file_digest(f, "sha256").hexdigest()


def extract(supplement):
    assert sha(supplement) == SUPPLEMENT, "Supply PMC12443626.1, 41586_2025_9272_MOESM1_ESM.docx"
    with ZipFile(supplement) as z:
        doc = ElementTree.fromstring(z.read("word/document.xml"))
    # Word table positions include nested objects. Select the unique lane table by its fields.
    table, = (t for t in doc.findall(".//{*}tbl") if len(t.findall("{*}tr")) == 58
              and {"SAMPLE_ID", "LANE", "TOTAL_BPS", "NZ_INSERTIONS"}.issubset(
                  "".join(x.text or "" for x in r.find("{*}tc").findall(".//{*}t")).strip()
                  for r in t.findall("{*}tr")))
    rows = []
    for tr in table.findall("{*}tr"):
        cells = ["".join(t.text or "" for t in tc.findall(".//{*}t")).strip()
                 for tc in tr.findall("{*}tc")[:4]]
        assert len(cells) == 4
        rows.append(cells)
    assert rows[0] == ["Column", "Min", "Max", "Flag"]
    header = [r[0] for r in rows[1:]]
    assert len(header) == len(set(header)) == 57
    assert header[:5] == ["SAMPLE_ID", "LANE", "FAILURE_FLAGS", "JOINT_CALLING_FLAGS", "STRICT_FLAGS"]
    assert all(all(r[1:]) or not any(r[1:]) for r in rows[1:])
    bounds = [r for r in rows[1:] if r[3]]
    assert len(bounds) == 42 and "".join(dict.fromkeys(r[3] for r in bounds)) == CODES
    digest = hashlib.sha256("".join("\t".join(r) + "\n" for r in rows).encode()).hexdigest()
    return header, bounds, digest


def fixtures(header, bounds):
    good = dict.fromkeys(header, "0")
    good.update(SAMPLE_ID="S1", LANE="L1", FAILURE_FLAGS="", JOINT_CALLING_FLAGS="", STRICT_FLAGS="",
                TOTAL_READ_PAIRS="5000000", READ_LENGTH="150", PROPER_PAIRS="97")
    for field, low, high, _ in bounds:
        good[field] = format((max(Decimal(0), Decimal(low)) + Decimal(high)) / 2, "f")
    trials = []
    # One changing metric per row isolates classification and attribution.
    with localcontext() as context:
        context.prec = 60
        for i, (field, low, high, _) in enumerate(bounds):
            step = Decimal("1e-24")
            lo, hi = Decimal(low), Decimal(high)
            values = [low, high, format(lo + step, "f"), format(hi - step, "f"),
                      format(lo - step, "f"), format(hi + step, "f"), MISSING[i % len(MISSING)]]
            for k, value in enumerate(values):
                trials.append({**good, "LANE": f"L{i:02}-{k}", field: value})
    high = {r[0]: str(Decimal(r[2]) + 1) for r in bounds}
    flagged = [
        {**good, **high, "LANE": "all"},
        dict(good, LANE="repeat", MEAN_BASE_QUAL_PER_READ="12", STD_BASE_QUAL_PER_READ="20"),
        dict(good, LANE="both", TOTAL_BPS="299999999", STD_COVERAGE="nUlL")
    ]
    unavailable = [{**good, "LANE": "missing", **{r[0]: "NA" for r in bounds}}]
    supplied = [
        dict(good, FAILURE_FLAGS="C", JOINT_CALLING_FLAGS="QG", STRICT_FLAGS="mc", READ_LENGTH="variable",
             PROPER_PAIRS="0", MAPPING_QUAL_60="99", STD_INSERT_SIZE="1e9"),
        dict(good, SAMPLE_ID="S2", STRICT_FLAGS="-", FAILURE_FLAGS="-", JOINT_CALLING_FLAGS="-"),
        dict(good, LANE="L2", TOTAL_BPS="3.000000000e+8", MEAN_COVERAGE="1E-1", NZ_DELETIONS=".10")
    ]
    return trials, flagged, unavailable, supplied


def evaluate(rows, bounds):
    lanes, metrics = [], []
    missing_tokens = {s.lower() for s in MISSING}
    for row in rows:
        key = (row["SAMPLE_ID"], row["LANE"])
        flags = ""
        unavailable = 0
        for metric, low, high, code in bounds:
            observed = row[metric]
            if observed.lower() in missing_tokens:
                unavailable += 1
                state = "UNAVAILABLE"
            elif Decimal(low) <= Decimal(observed) <= Decimal(high):
                state = "PASS"
            else:
                state = "FLAG"
                if code not in flags:
                    flags += code
            metrics.append(key + (metric, observed, low, high, code, state))
        decision = "EXCLUDE" if flags else "REVIEW" if unavailable else "PASS"
        lanes.append(key + (decision, flags or "-", str(unavailable), row["FAILURE_FLAGS"],
                            row["JOINT_CALLING_FLAGS"], row["STRICT_FLAGS"]))
    return lanes, metrics


def encode(header, rows, padded=False):
    def line(items, pad):
        return "\t".join(s + (" " if padded and i in pad else "") for i, s in enumerate(items, 1)) + "\n"
    body = line(header, COMMON_PAD | {31, 32, 34, 35})
    for row in rows:
        body += line([row[k] for k in header], COMMON_PAD | {40})
    return body.encode()


def compare(path, columns, expected):
    lines = path.read_text(encoding="utf8").splitlines()
    assert lines and lines[0].split("\t") == columns.split(), path.name
    assert len(lines) == len(expected) + 1, (path.name, len(lines) - 1, len(expected))
    for i, want in enumerate(expected, 1):
        got = tuple(lines[i].split("\t"))
        assert want == got, (path.name, i, want, got)


def verify(root, command, name, data, expected=None):
    source = root / f"{name}.tsv"
    dest = root / name
    if data is not None:
        source.write_bytes(data)
    p = subprocess.run([*command, "--input", source, "--out", dest, "--no-log", "--no-config"],
                       cwd=root, capture_output=True, timeout=90)
    if data is not None:
        assert source.read_bytes() == data
    code = 3 if data is None else 2 if expected is None else 0
    status = "skipped" if code == 3 else "failed" if code == 2 else "completed" if expected[0] else "no_result"
    assert p.returncode == code, (name, p.returncode, p.stderr[-600:])
    info = json.loads((dest / "analysis-status.json").read_bytes())
    assert info["status"] == status and info["exit_code"] == code, (name, info)
    warnings = (dest / "WARNINGS.md").read_text(encoding="utf8").strip()
    assert warnings and (dest / "manifest.yaml").read_text(encoding="utf8").strip()
    result = dict(status=status, exit_code=code, input_sha256=sha(source) if data is not None else None)
    if code:
        marker = "FAIL2" if code == 2 else "SKIP3"
        assert marker in warnings and marker.encode() in p.stderr, name
        assert not list(dest.glob("*.tsv")), name
        return result
    lanes, metrics = expected
    compare(dest / "lanes.tsv", LANES, lanes)
    compare(dest / "metrics.tsv", METRICS, metrics)
    decisions = Counter(r[2] for r in lanes)
    states = Counter(r[-1] for r in metrics)
    for marker, required in [("NO_RESULT", not lanes), ("UNAVAILABLE", states["UNAVAILABLE"]),
                             ("EXCLUDE", decisions["EXCLUDE"])]:
        if required:
            assert marker in warnings.upper() and marker.encode() in p.stderr.upper(), (name, marker)
    result.update(lanes=len(lanes), metrics=len(metrics), decisions=dict(decisions), results=dict(states),
                  lanes_sha256=sha(dest / "lanes.tsv"), metrics_sha256=sha(dest / "metrics.tsv"))
    return result


def main():
    if not __debug__:
        raise SystemExit("Run with assertions enabled.")
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--java", required=True)
    for key in ("jar", "supplement", "out"):
        parser.add_argument("--" + key, type=Path, required=True)
    args = parser.parse_args()
    if args.out.exists():
        raise SystemExit("Choose a new output JSON.")
    java = shutil.which(args.java)
    if not java:
        raise SystemExit("Supply a Java executable.")
    paths = dict(java=Path(java).resolve(), jar=args.jar.resolve(strict=True),
                 supplement=args.supplement, verifier=Path(__file__))
    digests = {k + "_sha256": sha(v) for k, v in paths.items()}
    command = [paths["java"], "-jar", paths["jar"], "bamqc", "assess"]
    header, bounds, table_digest = extract(args.supplement)
    trials, flagged, unavailable, supplied = fixtures(header, bounds)
    cases = {}
    with tempfile.TemporaryDirectory(prefix="bamqc-s24-") as tmp:
        root = Path(tmp)
        for name, inputs in [("bounds", trials), ("excluded", flagged), ("missing_values", unavailable),
                             ("dense", supplied), ("reordered", supplied + flagged), ("empty", [])]:
            columns = header[::-1] if name == "reordered" else header
            expected = evaluate(inputs, bounds)
            if name == "bounds":
                assert Counter(r[2] for r in expected[0]) == {"PASS": 168, "EXCLUDE": 84, "REVIEW": 42}
            if name == "excluded":
                assert [r[3] for r in expected[0]] == [CODES, "Q", "C"]
            if name == "dense":
                assert all(r[2] == "PASS" for r in expected[0])
            cases[name] = verify(root, command, name, encode(columns, inputs, padded=name == "dense"), expected)
        row = supplied[0]
        invalid = dict(row, LANE="bad", NZ_INSERTIONS="Infinity")
        for name, data in [
                ("invalid_value", encode(header, [row, invalid])),
                ("absent_column", encode(header[:-1], [row])),
                ("wrong_case", encode(header, [row]).replace(b"TOTAL_BPS", b"total_bps")),
                ("duplicate_lane", encode(header, [row, row])),
                ("missing_input", None)]:
            cases[name] = verify(root, command, name, data)
    assert digests == {k + "_sha256": sha(v) for k, v in paths.items()}, "A verification input changed"
    report = dict(status="verified", source="PMC12443626.1 Table S24", source_table="S24",
                  first_four_columns_sha256=table_digest, columns=len(header), thresholds=len(bounds),
                  flag_codes=CODES, cases=cases, **digests)
    with args.out.open("x", encoding="utf8") as output:
        json.dump(report, output, indent=2, sort_keys=True)
        output.write("\n")


if __name__ == "__main__":
    main()
