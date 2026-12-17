# SPDX-License-Identifier: GPL-3.0-or-later
"""Packaged Boruta comparisons. Use the published aggregate workbook and deterministic numeric fixtures."""
import argparse
import csv
from collections import Counter, defaultdict
from pathlib import Path
import hashlib
import json
import math
import random
import subprocess
import sys
import tempfile

HERE = Path(__file__).resolve().parent
BOOK = "41588_2026_2697_MOESM4_ESM.xlsx"
URL = "https://pmc-oa-opendata.s3.amazonaws.com/PMC13447103.1/" + BOOK
DIGEST = "8bd52a3c4bedc317f154247c3d19931ad8c1e1f2bbae8f3f13ff023860e299d2"
BORUTA_PY = "4cd214d02b366aea53cc0cc8e844db0d518bb050616395eabccec41381e47f0b"


def sha(path):
    return hashlib.sha256(path.read_bytes()).hexdigest()


def write(path, header, rows):
    with path.open("x", encoding="utf-8", newline="") as out:
        writer = csv.writer(out, delimiter="\t", lineterminator="\n")
        writer.writerow(header.split())
        writer.writerows(rows)


def read(path):
    with path.open(encoding="utf-8", newline="") as f:
        return list(csv.DictReader(f, delimiter="\t"))


def run(args, d, mode, source, flags=(), status=0):
    cmd = [args.java, "-jar", args.jar, "boruta", mode, "--input", source, "--out", d,
           *flags, "--no-config", "--no-log"]
    p = subprocess.run(cmd, timeout=1800, capture_output=True)
    detail = p.stderr.decode(errors="replace")
    if p.returncode == 3 and status == 0:
        print(detail[-700:], file=sys.stderr)
        raise SystemExit(3)
    assert p.returncode == status, detail[-700:]
    assert json.loads((d/"analysis-status.json").read_text())["exit_code"] == status
    if status:
        assert ("SKIP3" if status == 3 else "FAIL2") in detail
        assert {x.name for x in d.iterdir()} == {"analysis-status.json", "manifest.yaml", "WARNINGS.md"}
    assert not (d/"run").exists()


def public_tables(args, base):
    import openpyxl
    book = args.inputs/BOOK
    assert sha(book) == DIGEST
    wb = openpyxl.load_workbook(book, read_only=True, data_only=True)
    sheet = wb["ST2"]
    indices = [24, 5, 6, 11, 12, 13]
    header = next(sheet.iter_rows(min_row=4, max_row=4, values_only=True))
    assert [header[i] for i in indices] == ["spear.seer", "missing.per.olink",
        "below.lod.per.olink", "mean.l2.olink", "sd.l2.olink", "median.l2.olink"]
    data = []
    for i, values in enumerate(sheet.iter_rows(min_row=5, values_only=True), 5):
        if values[0] is None:
            assert all(v is None for v in values)
            continue
        data.append(["row"+str(i), *["NA" if values[j] is None else values[j] for j in indices]])
    assert len(data) == 5420
    write(base/"study.tsv", "id response missing below mean sd median", data)
    write(base/"columns.tsv", "feature", [[s] for s in ("missing", "below", "mean", "sd", "median")])
    decisions = list(wb["ST12"].iter_rows(min_row=4, values_only=True))
    wb.close()
    assert decisions.pop(0) == ("pQTL direction", "Label", "Platform", "Boruta score - median", "Boruta decision")
    file = base/"decisions.tsv"
    write(file, "group feature platform median decision", decisions)
    out = base/"published"
    run(args, out, "summarize", file)
    expected = defaultdict(list)
    for row in decisions:
        expected[row[0]].append(row)
    summary = read(out/"summary.tsv")
    ranks = read(out/"ranked.tsv")
    assert len(summary) == len(expected) == 8 and len(ranks) == len(decisions) == 932
    for s in summary:
        group = s["group"]
        rows = sorted(expected[group], key=lambda r: -r[3])
        counts = Counter(r[4] for r in rows)
        for key in ("Confirmed", "Rejected", "Tentative"):
            assert counts[key] == int(s[key.lower()])
        assert int(s["total"]) == len(rows)
        for actual, row in zip([r for r in ranks if r["group"] == group], rows, strict=True):
            assert (actual["feature"], actual["platform"], float(actual["median"]),
                    actual["decision"]) == row[1:]
            assert int(actual["rank"]) == 1 + sum(r[3] > row[3] for r in rows)
    counts = Counter(r["decision"] for r in ranks)
    assert counts == {"Confirmed": 313, "Rejected": 619}
    return dict(groups=len(summary), decisions=counts, total=len(ranks))


def r_check(args, base, name, task, rough, limit):
    src, columns = base/(name+".tsv"), base/("columns.tsv" if name == "study" else "predictors.tsv")
    out = base/(name+rough)
    run(args, out, "r", src, ["--task", task, "--features", columns, "--rscript", args.rscript,
                              "--rough", rough, "--max-runs", str(limit), "--missing", "omit"])
    versions, = read(out/"versions.tsv")
    assert versions["Boruta"] == "9.0.0" and versions["ranger"] == "0.18.0"
    subprocess.run([args.rscript, "--vanilla", HERE/"reference.R", src, columns, task,
                    str(limit), rough], cwd=base, check=True, timeout=1800)
    errors, inactive = [], 0
    actual = read(out/"features.tsv")
    for row, ref in zip(actual, read(base/"reference.tsv"), strict=True):
        assert all(row[k] == ref[k] for k in ("feature", "original", "final"))
        assert row["selected"] == str(ref["final"] == "Confirmed").lower()
        errors.append(abs(float(row["median"])-float(ref["median"])))
    runs = read(out/"history.tsv")
    values = (base/"history.txt").read_text().splitlines()
    for row, ref in zip(runs, values, strict=True):
        for value, expected in zip(list(row.values())[1:], ref.split("\t"), strict=True):
            if expected == "-Inf":
                assert value == expected
                inactive += 1
            else:
                errors.append(abs(float(value)-float(expected)))
    assert all(x <= 1e-10 for x in errors)
    skipped = read(out/"omitted.tsv")
    if name == "study":
        assert len(skipped) == 2960
        assert [r["id"] for r in skipped] == [r["id"] for r in read(src) if r["response"] == "NA"]
    return dict(runs=len(runs), omitted=len(skipped), comparisons=len(errors),
                inactive=inactive, max_error=max(errors), decisions=actual, versions=versions)


def simulated(base):
    rng = random.Random(449)
    data = []
    for i in range(240):
        y = i % 3 == 0
        data.append([f"sample{i}", "yes" if y else "no", rng.gauss(2.5*y, .85),
                     rng.gauss(1.4*y, 1), *[rng.gauss(0, 1) for _ in range(6)]])
    columns = "signal effect n1 n2 n3 n4 n5 keep"
    write(base/"numeric.tsv", "id response "+columns, data)
    write(base/"predictors.tsv", "feature", [[c] for c in columns.split()]+[["absent"]])
    write(base/"preserve.tsv", "feature", [["keep"]])


def python_check(args, base):
    source, out = base/"numeric.tsv", base/"python"
    flags = ["--python", args.python, "--positive", "yes", "--preserve", base/"preserve.tsv"]
    run(args, out, "python", source, flags)
    versions, = read(out/"versions.tsv")
    assert versions["boruta_py_sha256"] == BORUTA_PY
    ids = {r["id"]: r["response"] for r in read(source)}
    samples = defaultdict(list)
    for r in read(out/"memberships.tsv"):
        samples[r["iteration"]].append(r["id"])
    assert len(samples) == 9
    cases = {v for v in samples["1"] if ids[v] == "yes"}
    assert len(cases) == 40
    for members in samples.values():
        assert len(set(members)) == len(members) == 80
        assert {v for v in members if ids[v] == "yes"} == cases
    unused = set(ids).difference(*samples.values())
    assert unused == {r["id"] for r in read(out/"unused.tsv")}
    ref = base/"expected.json"
    subprocess.run([args.python, "-I", "-B", HERE/"reference.py", source, out, ref],
                   check=True, timeout=1800)
    expected = json.loads(ref.read_text())
    ranks = read(out/"ranks.tsv")
    assert len(ranks) == 72
    assert [list(r.values()) for r in ranks] == expected["ranks"]
    selected = set()
    for r in read(out/"features.tsv"):
        key = r["feature"]
        scores = [v for v in expected["ranks"] if v[1] == key]
        assert int(r["confirmed_runs"]) == sum(x[2] == "1" for x in scores)
        assert int(r["rank_two_runs"]) == sum(x[2] == "2" for x in scores)
        assert int(r["weak_runs"]) == sum(x[4] == "true" for x in scores)
        assert (r["preserved"] == "true") == (key == "keep")
        if r["selected"] == "true":
            selected.add(key)
    assert selected == set(expected["union"]) | {"keep"}
    # Repeat two supplied cohorts and check the explicit rank-two switch independently.
    supplied = base/"supplied.tsv"
    write(supplied, "iteration id", [[i, v] for i in ("2", "1") for v in reversed(samples[i])])
    second = base/"supplied"
    run(args, second, "python", source, flags+["--memberships", supplied, "--include-rank-two", "true"])
    assert read(second/"ranks.tsv") == ranks[:16]
    alternate = {r["feature"] for r in read(second/"features.tsv") if r["selected"] == "true"}
    assert alternate == {r["feature"] for r in ranks[:16] if int(r["rank"]) <= 2} | {"keep"}
    run(args, base/"skip", "python", source, ["--positive", "yes", "--python", base/"absent"], 3)
    run(args, base/"bad", "python", source, flags+["--memberships", supplied, "--repeats", "2"], 2)
    run(args, base/"missing-r", "r", source,
        ["--task", "classification", "--rscript", base/"nonexistent"], 3)
    return dict(nine_run_ranks=len(ranks), confirmed=expected["union"], selected=sorted(selected),
                supplied_ranks=16, rank_two_union=sorted(alternate), unused=len(unused),
                versions=versions, iteration_count=len(samples))


def main():
    if not __debug__:
        sys.exit("Run verification without -O")
    parser = argparse.ArgumentParser()
    parser.add_argument("--java", default="java")
    parser.add_argument("--rscript", default="Rscript")
    parser.add_argument("--python", required=True)
    for k in ("inputs", "jar", "out"):
        parser.add_argument("--"+k, type=Path, required=True)
    args = parser.parse_args()
    args.jar = args.jar.resolve()
    if Path(args.rscript).is_file():
        args.rscript = str(Path(args.rscript).resolve())
    with tempfile.TemporaryDirectory() as directory:
        base = Path(directory)
        simulated(base)
        publication = public_tables(args, base)
        cases = dict(study=r_check(args, base, "study", "regression", "true", 100))
        subprocess.run([args.rscript, "--vanilla", HERE/"reference.R", "fixture", base/"weak.tsv"],
                       check=True, cwd=base)
        for fix in ("true", "false"):
            cases["classification_"+fix] = r_check(args, base, "weak", "classification", fix, 19)
        fixed, original = cases["classification_true"], cases["classification_false"]
        assert fixed["inactive"] > 0
        assert [v["original"] for v in fixed["decisions"]] == [v["final"] for v in original["decisions"]]
        assert any(v["original"] == "Tentative" and v["final"] != "Tentative"
                   for v in fixed["decisions"])
        cases["python"] = python_check(args, base)
    report = dict(jar_sha256=sha(args.jar), inputs={BOOK: dict(url=URL, sha256=DIGEST)},
                  checks=cases, publication=publication, negative_tests=dict(python=3, r=3, conflict=2))
    with args.out.open("x", encoding="utf-8") as stream:
        json.dump(report, stream, indent=2)
        stream.write("\n")


if __name__ == "__main__":
    main()
