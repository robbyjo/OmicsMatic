#!/usr/bin/env python3
# SPDX-License-Identifier: GPL-3.0-or-later
"""Replay R010 numerical steps on synthetic data and check the complete public refit table."""
import argparse
import collections
import csv
import hashlib
import itertools
import json
import math
import runpy
import subprocess
from pathlib import Path

from study import make_example

HERE = Path(__file__).resolve().parent
sheet = runpy.run_path(str(HERE.parent / "revel" / "workbook.py"))["sheet"]
SHA = "9d98d479da85d937465cef5018081e7e3e20fe569dd450b9eb2686f589ee50cf"


def require(condition, detail):
    if not condition:
        raise ValueError(detail)


def read(path):
    with path.open(encoding="utf-8", newline="") as stream:
        yield from csv.DictReader(stream, delimiter="\t")


def verify_workbook(book, root):
    """Check source order and every value from A through R. Never reselect refitted leads."""
    methods, masks, underflow = collections.Counter(), collections.Counter(), collections.Counter()
    traits, regions, groups = set(), set(), set()
    missing = cells = 0
    original = itertools.islice(sheet(book, 8), 3, None)
    exported = read(root / "published.tsv")
    for row, (src, actual) in enumerate(itertools.zip_longest(original, exported), 4):
        require(src and actual and int(actual["source_row"]) == row, row)
        require([src.get(c, "") for c in "ABCDEFGHIJKLMNOPQR"] == list(actual.values())[1:19], row)
        cells += 18
        traits.add(src["G"])
        regions.add(src["A"])
        groups.add(src["B"])
        missing += "E" not in src
        method = src["R"]
        methods[method] += 1
        underflow[method] += src["P"] == "Inf"
        if method == "Wakefield":
            require(actual["stage"] == "WAKEFIELD_SEPARATE" and list(actual.values())[-5:] == ["NA"]*5, row)
            continue
        require(method == "SuSie" and actual["stage"] == "POST_REFIT", row)
        m, l, b, p = (float(src[k]) for k in "KMNP")
        same_sign = ((m > 0) - (m < 0)) == ((b > 0) - (b < 0))
        tests = (l > 7.3, p > -math.log10(5e-8), same_sign, .75*abs(m) < abs(b) < 1.25*abs(m))
        masks[tests] += 1
        require([str(t).lower() for t in (*tests, all(tests))] == list(actual.values())[-5:], row)
    require(methods == {"SuSie": 42498, "Wakefield": 824}, methods)
    require(underflow == {"SuSie": 805, "Wakefield": 26} and missing == 18, underflow)
    expected = [41429, 311, 613, 145]
    require([masks[True, j, True, b] for j, b in [(True, True), (False, True), (True, False), (False, False)]]
            == expected and sum(expected) == methods["SuSie"], str(masks))
    a, w = list(read(root / "summary.tsv"))
    require(list(a.values()) == "SuSie POST_REFIT 42498 41429 1069 311 613 145 0 0 805".split(), a)
    require(list(w.values()) == "Wakefield WAKEFIELD_SEPARATE 824 NA NA NA NA NA NA 0 26".split(), w)
    require((len(traits), len(regions), len(groups)) == (249, 763, 3007), (len(traits), len(regions), len(groups)))
    return dict(methods=methods, joint_infinite=underflow, missing_hg38=missing, cells=cells,
                traits=len(traits), regions=len(regions), groups=len(groups), refit_counts=a)


def verify(args):
    jar, book = args.jar.resolve(), args.workbook.resolve()
    require(hashlib.sha256(book.read_bytes()).hexdigest() == SHA, "Restore the original R010 workbook")
    dest = args.out.resolve()
    dest.mkdir(parents=True)
    make_example(dest / "example")

    def run(cmd, expected=0):
        proc = subprocess.run(cmd, cwd=dest, capture_output=True, timeout=360, text=True, errors="replace")
        require(proc.returncode == expected, (cmd, proc.returncode, proc.stdout[-250:], proc.stderr[-750:]))

    run([args.rscript, "--vanilla", HERE / "reference.R", *([args.library] if args.library else [])])
    original = ["--rscript", args.rscript] + (["--library", args.library] if args.library else [])
    java = [args.java, "-Xmx512m", "-jar", jar, "study-stats", "joint-leads", "--no-config", "--no-log"]

    def cli(name, source, data, *more, exit_code=0):
        run(java + ["--out", name, "--source", source, "--input", data, *more], exit_code)
        root = dest / name
        require(json.loads((root / "analysis-status.json").read_text())["exit_code"] == exit_code, name)
        if exit_code:
            require(not list(root.glob("*.tsv")), name)
            require(("FAIL2" if exit_code == 2 else "SKIP3") in (root / "WARNINGS.md").read_text(), name)
        return root

    published = verify_workbook(book, cli("published", "r010", book))
    base = "example/variants.tsv"
    ld = ["--ld", "example/ld.tsv"]
    scan = cli("scan", "scan", base, *ld, *original)
    samples = ["--samples", "example/samples.tsv"]
    saved = ["--fits", "scan/fits.tsv"]
    model = cli("refit", "models", base, *ld, *samples, *saved)
    combined = cli("combined", "models", base, *ld, *samples, *original)
    for table in ("fits", "leads", "scans", "selection", "summary", "variants"):
        require((model / (table+".tsv")).read_bytes() == (combined / (table+".tsv")).read_bytes(), table)
    decisions = cli("filter", "filter", "example/filter.tsv")
    require([(r["variant_id"], r["keep"]) for r in read(decisions / "decisions.tsv")] ==
            [(r["variant_id"], r["keep"].lower()) for r in read(dest / "ref-filter.tsv")], "strict cutoffs")
    errors = collections.defaultdict(float)

    def near(key, actual, expected, relative=False):
        x, y = float(actual), float(expected)
        diff = abs(x-y)/(abs(y) if relative and y else 1.)
        require(math.isfinite(diff) and diff < (1e-9 if relative else 1e-11), (key, x, y, diff))
        errors[key] = max(errors[key], diff)

    def paired(a, b, n):
        left, right = list(read(a)), list(read(b))
        require(len(left) == len(right) == n, (a.name, len(left), len(right), n))
        return zip(left, right)

    for a, b in paired(scan / "fits.tsv", dest / "ref-fits.tsv", 126):
        require(all(a[k] == b[k] for k in ("L", "state", "variant_id", "cs")), (a, b))
        near("pip", a["pip"], b["pip"])
    for a, b in paired(scan / "scans.tsv", dest / "ref-scans.tsv", 9):
        require(all(a[k] == b[k].lower() for k in ("L", "sets", "eligible")), (a, b))
        near("lead_r2", a["max_lead_r2"], b["max_lead_r2"])

    people = list(read(dest / "example/samples.tsv"))
    with (dest / "alias.tsv").open("w", encoding="utf-8", newline="") as stream:
        out = csv.DictWriter(stream, fieldnames=people[0].keys(), delimiter="\t", lineterminator="\n")
        out.writeheader()
        out.writerows(dict(r, pc10=r["pc9"]) for r in people)
    alias = cli("alias", "models", base, *ld, "--samples", "alias.tsv", *saved)
    require("Aliased covariate pc10" in (alias / "WARNINGS.md").read_text(), "alias")
    summaries = {}
    for key, root in [("regular", model), ("alias", alias)]:
        summary, = read(root / "summary.tsv")
        require(summary["status"] == "REFIT" and summary["L"] == "10" and
                summary["outside_after_refit"] == "1" and summary["retained"] == "2", summary)
        summaries[key] = summary
        for a, b in paired(root / "selection.tsv", dest / (key + "-initial.tsv"), 3):
            require(a["variant_id"] == b["variant_id"] and a["keep"] == b["keep"].lower(), (a,b))
            require(summary["initial_n"] == b["n"] and summary["initial_df"] == b["df"], summary)
            for k in ("beta", "se", "t", "p"):
                near("initial_" + k, a["joint_" + k], b[k], k == "p")
        final = {r["variant_id"]: r for r in read(dest / (key + "-refit.tsv"))}
        require(len(final) == 2, key)
        variants = list(read(root / "variants.tsv"))
        require(len(variants) == 14 and len({r["variant_id"] for r in variants}) == 14, key)
        for a in variants:
            if a["variant_id"] not in final:
                require(a["cs"] == "-1" and a["refit_beta"] == a["refit_p"] == a["r2_lead"] == "NA", a)
                continue
            b = final[a["variant_id"]]
            require(summary["refit_n"] == b["n"] and summary["refit_df"] == b["df"], summary)
            for k in ("beta", "se", "p"):
                near("refit_" + k, a["refit_" + k], b[k], k == "p")
            near("refit_log10p", a["refit_log10p"], -math.log10(float(b["p"])))

    cli("missing", "scan", base, *ld, "--rscript", "absent-Rscript", exit_code=3)
    cli("wrong", "r010", base, exit_code=2)
    cli("no-data", "models", base, *ld, *saved, "--samples", "absent.tsv", exit_code=3)
    return dict(workbook_sha256=SHA, workbook=published, models=summaries, reference_errors=errors,
                versions=(dest / "versions.txt").read_text().splitlines(), rss_runs=9, rss_variant_rows=126,
                matched_single_command=True, exit_checks=[3, 2, 3])


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    for name in ("jar", "out", "workbook"):
        parser.add_argument("--"+name, type=Path, required=True)
    parser.add_argument("--java", default="java")
    parser.add_argument("--rscript", required=True, help="Absolute Rscript path")
    parser.add_argument("--library", help="Optional absolute path to isolated R library")
    print(json.dumps(verify(parser.parse_args()), indent=2))
