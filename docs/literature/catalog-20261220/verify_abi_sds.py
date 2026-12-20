#!/usr/bin/env python3
# SPDX-License-Identifier: GPL-3.0-or-later
"""Offline comparison with HTqPCR and Wang 32706510.v1 expression controls."""
import argparse
import csv
import gzip
import hashlib
import json
import math
from pathlib import Path
from statistics import mean, median, variance
import subprocess
import sys
import tempfile
from zipfile import ZipFile

control = 'https://ndownloader.figshare.com/files/'
sdsurl = ('https://raw.githubusercontent.com/bioc/HTqPCR/'
          '67758db5ea7667c219f61355a6d93e4a0f935a2a/inst/exData/SDS_sample.txt')
raws=[('SDS_sample.txt',sdsurl,'4776824d63bfabd511232afeae9b3d0a92b286ad4e52a7edf504b55b903dd413'),
 ('wang1.eds',control+'65629542','9b1ea3f4988c1bca1784e5d8ce11072ed3796cdeacadba467035c4980e36ed9c'),
 ('wang1.xls',control+'65629548','9b3e6059b16528bcd364fbf3af5296adb8fb5115bc0c9587898aa4682ea88626'),
 ('wang2.eds',control+'65629566','de8962a8b178f6e5980538fe49a182c38f6badfd0b118def380a6f57416f0399'),
 ('wang2.xls',control+'65629569','1e6ec027b41aa2236572cebebee85ab53a06e69e5c1d21a25b67935f000b390c'),
 ('wang3.eds',control+'65629578','54c7959d2d9f849336bfefd40eecd435a227e9c05356b4410fd3b2b03f69ab99'),
 ('wang3.xls',control+'65629587','03573ea82759bb5550d3b1fbd8cf728ff05ade7629eff7b9d3c7a04e5d5b7f34'),
 ('s003.xlsx','https://pmc-oa-opendata.s3.amazonaws.com/PMC4380439.1/pone.0122515.s003.xlsx',
  'c351ba6b5dd65bbd70510fd4fb22b1283b39c1aea53931b179f422c9be2366ad')]

exporter = Path(__file__).with_name('export_abi_thresholds.py')


def sha(file):
    with file.open("rb") as f:
        return hashlib.file_digest(f, "sha256").hexdigest()


def rows(path):
    with path.open(encoding="utf-8", newline="") as f:
        return list(csv.DictReader(f, delimiter="\t", quoting=csv.QUOTE_NONE))


def invoke(command, expected=0):
    p = subprocess.run(list(map(str, command)), capture_output=True, timeout=180)
    if p.returncode != expected:
        raise ValueError(f"Expected exit {expected}, got {p.returncode}. "
                         + p.stderr.decode(errors="replace")[-600:])
    return p.stderr


def check_plate(source, run, base):
    # The original file is CR separated and has a variable number of optional QC cells.
    data = [line.split("\t") for line in source.read_text(encoding="utf8").splitlines()]
    assert data[0] == ["SDS 2.3 RQ Results", "1.2"]
    original = [line for line in data if line[0].isdigit()]
    out = run("plate", "results", "--input", source)
    packed = base / "compressed"
    packed.write_bytes(gzip.compress(source.read_bytes(), mtime=0))
    replay = run("gzip", "results", "--input", packed)
    tables = {name: sha(out / name) for name in ["summary.tsv", "wells.tsv", "delta-ct.tsv"]}
    assert all(sha(replay / name) == h for name, h in tables.items())
    stats, = rows(out / "summary.tsv")
    assert list(stats.values()) == "2.3 1.2 384 1 1 191 353 31 65 0 46 4 319".split()
    groups = {}
    for line, parsed in zip(original, rows(out / "wells.tsv"), strict=True):
        flags = ";".join(data[16][i] for i in range(16, len(line)) if line[i] == "TRUE")
        assert list(parsed.values()) == line[:8] + [line[15], flags]
        groups.setdefault(line[5], []).append(line)
    assert len(original) == 384 and len(groups) == 191
    summaries = rows(out / "delta-ct.tsv")
    assert [g["detector"] for g in summaries] == list(groups)

    def numbers(detector):
        return [float(r[7]) for r in groups[detector] if r[7] != "Undetermined" and r[15] == "FALSE"]

    ref = numbers("Gene1")
    assert len(ref) == 4
    errors, se_errors, withheld = [], [], 0
    for g in summaries:
        name = g["detector"]
        observed = numbers(name)
        assert int(g["n"]) == len(observed) and int(g["omitted"]) == 0
        assert int(g["undetermined"]) == len(groups[name]) - len(observed)
        assert int(g["flagged_used"]) == sum(r[3] == "Flagged" and r[7] != "Undetermined" for r in groups[name])
        if observed:
            assert abs(float(g["mean_ct"]) - mean(observed)) < 1e-12
        if name == "Gene1":
            assert g["status"] == "CONTROL"
            continue
        assert g["control"] == "Gene1"
        vendor = groups[name][0]
        assert all(r[9:11] == vendor[9:11] for r in groups[name])
        if not observed:
            assert abs(float(vendor[9]) - (40 - mean(ref))) < 5e-6
            assert g["status"] == "NO_CT" and g["mean_ct"] == g["delta_ct"] == g["se"] == "NA"
            withheld += 1
            continue
        value = float(g["delta_ct"])
        assert abs(value - (mean(observed) - mean(ref))) < 1e-12
        errors.append(abs(value - float(vendor[9])))
        if len(observed) == 2:
            se = math.sqrt(variance(observed) / 2 + variance(ref) / 4)
            assert g["status"] == "OK" and abs(se - float(g["se"])) < 1e-12
            se_errors.append(abs(float(g["se"]) - float(vendor[10])))
        else:
            assert g["status"] == "NO_SE" and g["se"] == "NA"
    assert (len(errors), len(se_errors), withheld) == (180, 169, 10)
    assert max(errors) < 5e-6 and max(se_errors) < 2e-6
    return dict(counts=stats, delta_compared=len(errors), se_compared=len(se_errors),
                delta_max_abs=max(errors), se_max_abs=max(se_errors),
                no_measured_ct=withheld, table_sha256=tables)


def check_curves(i, folder, base, run, xlrd):
    name = f"wang{i}"
    eds, xls = [folder / (name + k) for k in (".eds", ".xls")]
    thresholds = base / (name + ".tsv")
    extract = [sys.executable, "-B", exporter, "--xls", xls, "--out", thresholds]
    invoke(extract)
    before = sha(thresholds)
    invoke(extract, 2)
    assert before == sha(thresholds)
    out = run(name, "curves", "--eds", eds, "--thresholds", thresholds)
    reported = rows(out / "curves.tsv")
    sheet = xlrd.open_workbook(str(xls)).sheet_by_name("Results")
    lookup = {}
    for r in range(1, sheet.nrows):
        row = sheet.row_values(r)
        lookup[row[1], row[0], row[2]] = row[19], row[9]
    assert len(reported) == len(lookup) == sheet.nrows - 1 == [21, 34, 36][i - 1]
    with ZipFile(eds) as z:
        data = z.read("apldbio/sds/analysis_result.txt").decode().splitlines()
    traces = {}
    for j, line in enumerate(data):
        if line.startswith("Delta Rn values\t"):
            info = data[j - 2].split("\t")
            y, x = divmod(int(info[0]), 12)
            key = info[1], "ABCDEFGH"[y] + str(x + 1), info[2]
            assert key not in traces
            traces[key] = info[4], list(map(float, line.split("\t")[1:]))
    differences = []
    for row in reported:
        key = row["sample_id"], row["well"], row["detector"]
        ct, signals = traces.pop(key)
        threshold, reported_xls = lookup.pop(key)
        assert float(row["threshold"]) == threshold and row["reported_ct"] == ct
        assert abs(float(ct) - reported_xls) < 5e-5 and len(signals) == int(row["cycles"])
        assert row["status"] == "OK" and row["crossings"] == "1"
        j, = [k for k in range(1, len(signals)) if 0 < signals[k-1] < threshold <= signals[k]]
        cq = j + math.log(threshold / signals[j-1]) / math.log(signals[j] / signals[j-1])
        assert abs(cq - float(row["cq"])) < 1e-11
        difference = abs(float(ct) - cq)
        assert abs(float(row["abs_difference"]) - difference) < 1e-11
        differences.append(difference)
    assert not traces and not lookup
    # Differences describe the published controls only. No thresholds fitted to reported Ct.
    assert 0 < min(differences) and max(differences) < 0.11
    return dict(wells=len(differences), median_abs=median(differences), max_abs=max(differences),
                thresholds_sha256=before, curves_sha256=sha(out / "curves.tsv"))


def check_biopsy(source, run, base):
    # De Spiegelaere et al., S1 single-threshold measurements. Exclude cell lines.
    from xml.etree import ElementTree as ET
    with ZipFile(source) as z:
        sst = ["".join(x.itertext()) for x in ET.fromstring(z.read("xl/sharedStrings.xml"))]
        sheet = ET.fromstring(z.read("xl/worksheets/sheet1.xml"))
    values = {}
    for node in sheet.findall(".//{*}c"):
        value = node.findtext("{*}v")
        if value:
            values[node.get("r")] = sst[int(value)] if node.get("t") == "s" else value
    cols = {values[c+"3"]: c for c in "BCDEFGHIJKLMNO"}
    data = ["sample_id\tACTB\tHPRT1"]
    for i in range(4, 10):
        data.append("\t".join(["cis" + str(i-3), values[cols["ACTB"] + str(i)], values[cols["HPRT1"] + str(i)]]))
    source_tsv = base / "biopsy.tsv"
    source_tsv.write_bytes(("\n".join(data) + "\n").encode())
    out = run("biopsy", "references", "--input", source_tsv)
    assert rows(out / "cycles.tsv") == rows(source_tsv)
    for sample, summary in zip(rows(source_tsv), rows(out / "references.tsv"), strict=True):
        assert sample["sample_id"] == summary["sample_id"]
        ref = math.sqrt(float(sample["ACTB"]) * float(sample["HPRT1"]))
        assert abs(ref - float(summary["geometric_mean_cq"])) < 1e-12
    return {"samples": 6, "assays": 2, "source_sha256": sha(source)}


def check_handoff(args, base, run):
    def write(name, text):
        path = base / name
        path.write_bytes(text.encode())
        return path

    measured = write("cq.tsv", "sample_id\tACTB\tHPRT1\tPLA2G2D\nctrl\t16\t25\t30\ncase\t18\t23\t28\n")
    ref = run("ref", "references", "--input", measured)
    assert measured.read_bytes() == (ref / "cycles.tsv").read_bytes()
    for result, expected in zip(rows(ref / "references.tsv"), (20, math.sqrt(18*23)), strict=True):
        assert abs(float(result["geometric_mean_cq"]) - expected) < 1e-12
    norm = base / "genorm"
    invoke([args.java, "-jar", args.jar, "genorm", "normalize", "--input", ref / "cycles.tsv",
            "--scale", "cq", "--efficiencies", write("eff.tsv", "gene\tefficiency\nACTB\t2\nHPRT1\t1.8\nPLA2G2D\t1.95\n"),
            "--references", write("ids", "ACTB\nHPRT1\n"), "--calibrators", write("controls", "ctrl\n"),
            "--control-mean", "geometric", "--out", norm, "--no-config", "--no-log"])
    assert sha(measured) in (norm / "manifest.yaml").read_text(encoding="utf8")
    factors, normalized = rows(norm / "factors.tsv"), rows(norm / "normalized.tsv")
    for n, sample in enumerate(("ctrl", "case")):
        assert factors[n]["sample_id"] == normalized[n]["sample_id"] == sample
        assert normalized[n]["target"] == "PLA2G2D"
        assert abs(float(factors[n]["factor"]) - (1, 0.9)[n]) < 1e-12
        assert abs(float(normalized[n]["fold"]) - (1, 4.225)[n]) < 1e-12
    return dict(example="synthetic", case_factor=float(factors[1]["factor"]), case_fold=float(normalized[1]["fold"]))


def verify(args, xlrd, folder, base):
    def run(name, *params, status="completed", code=0):
        out = base / name
        cmd = [args.java, "-jar", args.jar, "abi-sds", *params, "--out", out, "--no-config", "--no-log"]
        diag = invoke(cmd, code)
        assert json.loads((out / "analysis-status.json").read_bytes()) == {"status": status, "exit_code": code}
        warnings = (out / "WARNINGS.md").read_text(encoding="utf8")
        assert "1.5.1" in warnings and b"1.5.1" in diag and (out / "manifest.yaml").is_file()
        if code:
            flag = "SKIP3" if code == 3 else "FAIL2"
            assert flag in warnings and flag.encode() in diag and not list(out.glob("*.tsv"))
        if name == "ref":
            before = sha(out / "cycles.tsv")
            invoke(cmd, 2)
            assert sha(out / "cycles.tsv") == before
        return out

    result = dict(plate=check_plate(folder / "SDS_sample.txt", run, base),
                  curves=[check_curves(i, folder, base, run, xlrd) for i in range(1, 4)],
                  biopsy=check_biopsy(folder / "s003.xlsx", run, base),
                  handoff=check_handoff(args, base, run))
    run("missing", "curves", "--eds", folder / "wang1.eds", code=3, status="skipped")
    run("wrong", "curves", "--eds", folder / "wang1.eds", "--thresholds", base / "wang2.tsv",
        code=2, status="failed")
    run("malformed", "results", "--input", base / "cq.tsv", code=2, status="failed")
    empty = base / "empty.tsv"
    empty.write_bytes(b"sample_id\tACTB\tHPRT1\n")
    run("empty", "references", "--input", empty, status="no_result")
    invoke([sys.executable, "-B", exporter, "--xls", base / "absent", "--out", base / "missing.tsv"], 3)
    invoke([sys.executable, "-B", exporter, "--xls", empty, "--out", base / "bad.tsv"], 2)
    assert not (base / "missing.tsv").exists() and not (base / "bad.tsv").exists()
    result["controls"] = ["missing", "mismatched", "malformed", "no_result", "existing",
                          "xls_missing", "xls_malformed", "xls_existing"]
    return result


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--java", default="java")
    parser.add_argument("--jar", type=Path, required=True)
    parser.add_argument("--reference", type=Path, required=True)
    parser.add_argument("--out", type=Path, required=True)
    args = parser.parse_args()
    if not __debug__ or sys.version_info < (3, 11):
        parser.error("Use Python 3.11+ with assertions enabled.")
    if args.out.exists():
        parser.error("Use a new --out file.")
    try:
        import xlrd
        if xlrd.__version__ != "2.0.2":
            raise ImportError
    except ImportError:
        print("SKIP3. Install xlrd==2.0.2 if permitted. Otherwise skip this comparison.", file=sys.stderr)
        return 3
    try:
        for name, url, digest in raws:
            path = args.reference / name
            if not path.is_file():
                print(f"SKIP3. Supply {name} from {url}.", file=sys.stderr)
                return 3
            if sha(path) != digest:
                parser.error(f"Check the version of {name}. Expected SHA-256 {digest}.")
        inputs = dict(jar=sha(args.jar), verifier=sha(Path(__file__)), exporter=sha(exporter),
                      references={n: h for n, _, h in raws})
        with tempfile.TemporaryDirectory(prefix="abi-check-") as scratch:
            cases = verify(args, xlrd, args.reference, Path(scratch))
        with args.out.open("x", encoding="utf8") as file:
            json.dump(dict(status="verified", inputs=inputs, cases=cases), file, indent=2, allow_nan=False)
            file.write("\n")
        print("Verified archived measurements and comparisons. SDS 1.5.1 execution remains unavailable.")
    except FileNotFoundError as exc:
        print(f"SKIP3. Check Java, the JAR and required files. {exc}", file=sys.stderr)
        return 3
    except Exception as exc:
        import traceback
        print(f"FAIL2. Comparison failed. Inspect {traceback.extract_tb(exc.__traceback__)[-1]}. {exc}", file=sys.stderr)
        return 2
    return 0


if __name__ == "__main__":
    sys.exit(main())
