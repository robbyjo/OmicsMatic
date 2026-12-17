"""Check the R020 published decision grid and the specific CPU release with synthetic fits."""
import argparse
import csv
import hashlib
import json
import math
from pathlib import Path
import subprocess
import xml.etree.ElementTree as ET


def check(ok, reason):
    if not ok:
        raise ValueError(reason)


def digest(p):
    with p.open("rb") as f:
        return hashlib.file_digest(f, "sha256").hexdigest()


def read(p):
    with p.open(encoding="utf8", newline="") as f:
        return list(csv.DictReader(f, delimiter="\t"))


def matrix(cell):
    html = "".join(cell["outputs"][0]["data"]["text/html"])
    xml = ET.fromstring(html[html.index("<table"):html.index("</table>")+8])
    names = [x.text for x in xml.findall("thead/tr")[0].findall("th")][1:]
    check(len(set(names)) == len(names) == 15, "expected 15 covariates")
    result = {}
    for tr in xml.findall("tbody/tr"):
        region = tr.find("th").text
        values = [float(x.text) for x in tr.findall("td")]
        for name, val in zip(names, values, strict=True):
            check(math.isfinite(val), "expected a complete published grid")
            result[region, name] = val
    check(len(result) == 255, "expected 17 regions")
    return result


def published(book, base, run):
    checksum = digest(book)
    check(checksum == "29bfe762752c57b61b19fd6d89e71649ef78c4fc7ebb32fd6e412b4c562a5212", "notebook")
    cells = json.loads(book.read_bytes())["cells"]
    changes, votes = matrix(cells[31]), matrix(cells[32])
    check(changes.keys() == votes.keys(), "inconsistent notebook labels")
    check(cells[28]["outputs"][0]["data"]["text/plain"] == ["(45, 3)"], "notebook total")
    with (base / "votes.tsv").open("x", encoding="utf8", newline="") as f:
        writer = csv.writer(f, delimiter="\t")
        writer.writerow(["cell_type", "covariate", "votes"])
        for (cell, name), value in votes.items():
            check(value.is_integer() and 0 <= value < 17, "invalid published vote count")
            writer.writerow([cell, name, int(value)])
    out = run("paper", 0, "votes", "--votes", base / "votes.tsv")
    summary = read(out / "consensus.tsv")
    selected = set()
    check(len(summary) == len(votes), "published row count")
    for row in summary:
        key = row["cell_type"], row["covariate"]
        check(int(row["references"]) == 17 and int(row["votes"]) == votes[key], key)
        check(float(row["fraction"]) == votes[key] / 17, key)
        if row["credible"] == "true":
            selected.add(key)
    check(len(selected) == 45 and selected == {k for k, x in changes.items() if x != 0},
          "did not recover the 45 nonzero locations in the separate published fold-change grid")
    return dict(notebook_sha256=checksum, decisions=len(summary), majority_effects=len(selected),
                nonzero_locations_match=True, regions=17, covariates=15)


def sample(base):
    with (base/"counts.tsv").open("x") as x, (base/"covariates.tsv").open("x") as z:
        print("sample\tA\tB\tC",file=x)
        print("sample\tcase",file=z)
        for i in range(24):
            row = [120+i%7, 8+i, 4+i%5] if i<12 else [6+i%6, 120+i%8, 10+i%3]
            print("S"+str(i),*row,sep="\t",file=x)
            j = 23-i
            print("S"+str(j),int(j>=12),sep="\t",file=z)


def engine(base, python, run):
    sample(base)
    model = ["fit", "--counts", base/"counts.tsv", "--covariates", base/"covariates.tsv"]
    run("no-interpreter", 3, *model, "--python", base/"absent")
    (base/"broken.tsv").write_text("sample\tcase\nS0\t0\nS1\t1\n")
    run("bad-matching", 2, "fit", "--counts", base/"counts.tsv", "--covariates", base/"broken.tsv", "--python", python)
    results = run("sample", 0, *model, "--python", python)
    rows = read(results/"effects.tsv")
    diag = read(results/"diagnostics.tsv")
    check(len(rows) == 9 and len(diag) == 3, "incomplete rotation")
    check([r["reference"] for r in diag] == list("ABC"), "reference order")
    for i, r in enumerate(diag):
        check((int(r["seed"]), int(r["warmup"]), int(r["draws"])) == (67+i, 1000, 10000), "release settings")
    divergent = sum(int(r["divergences"]) for r in diag)
    if divergent:
        check("divergent transitions" in (results/"WARNINGS.md").read_text(), "missing warning")
    # Direct 0.4.0, NumPyro 0.11.0 CPU run, seed 67 plus reference index.
    # Compare the original execution including its divergences. No inferential claims.
    expected = [
        (0, -3.8665538956127428), (4.890928183503361, 3.1895639400716216), (3.3087635806349165, 0.9069829136432616),
        (-4.872697901647689, -3.8580283876112897), (0, 3.171788710845888), (-1.5487836522192897, 0.9373662163792224),
        (-3.298018992034259, -3.861561256196988), (1.5861281045479392, 3.1847735390143788), (0, 0.8964743883684552)
    ]
    for i, (r, (parameter, lfc)) in enumerate(zip(rows, expected)):
        check((r["reference"], r["cell_type"], r["covariate"]) == ("ABC"[i//3], "ABC"[i%3], "case"), "fit labels")
        check(abs(float(r["parameter"]) - parameter) < 1e-8 and abs(float(r["log2_fold_change"]) - lfc) < 1e-8,
              ("posterior differs from recorded CPU execution", i, r))
        check(float(r["inclusion"]) == float(parameter != 0), "inclusion")
    saved = run("saved", 0, "consensus", "--effects", results / "effects.tsv")
    check(digest(saved / "consensus.tsv") == digest(results / "consensus.tsv"), "saved consensus")
    selected = read(saved/"consensus.tsv")
    check(len(selected) == 3, "consensus cardinality")
    for i, r in enumerate(selected):
        changes = [x for p, x in expected[i::3] if p != 0]
        check(int(r["votes"]) == 2 and r["credible"] == "true", "incorrect majority")
        check(abs(float(r["log2_fold_change"]) - sum(changes)/2) < 1e-8, "incorrect fold-change denominator")
    return dict(parameters=len(rows), reference_fits=len(diag), posterior_draws=30000, divergences=divergent,
                effects_sha256=digest(results/"effects.tsv"), saved_consensus_equal=True)


def main():
    parser = argparse.ArgumentParser()
    for key in ("source", "work", "java", "jar", "python", "receipt"):
        parser.add_argument("--" + key, type=Path, required=True)
    opt = parser.parse_args()
    base = opt.work.resolve()
    base.mkdir()
    jar = opt.jar.resolve()
    checks = {}

    def run(name, expected, *args):
        out = base / name
        p = subprocess.run([opt.java.resolve(), "-jar", jar, "pertpy", *args,
                            "--out", out, "--no-log", "--no-config"], capture_output=True, cwd=base, timeout=1000)
        check(p.returncode == expected, (name, p.stderr[-420:]))
        check(json.loads((out / "analysis-status.json").read_bytes())["exit_code"] == expected, name)
        if expected:
            check(not list(out.glob("*.tsv")), "partial output")
            check(("SKIP3" if expected == 3 else "FAIL2") in (out / "WARNINGS.md").read_text(), name)
        checks[name] = expected
        return out

    report = dict(jar_sha256=digest(jar), published=published(opt.source/"sccoda.ipynb", base, run),
                  synthetic=engine(base, opt.python.resolve(), run), exits=checks)
    with opt.receipt.open("x", encoding="utf8") as f:
        json.dump(report, f, indent=2)
        f.write("\n")


if __name__ == "__main__":
    main()
