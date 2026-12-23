#!/usr/bin/env python3
# SPDX-License-Identifier: GPL-3.0-or-later
"""Compare packaged gseaplot and str-extract with pinned Bioconductor and stringr controls."""
import argparse
import csv
import hashlib
import json
import math
from pathlib import Path
import subprocess
import sys
from urllib.request import urlopen
from urllib.error import URLError
import xml.etree.ElementTree as ET

DOSE = "https://raw.githubusercontent.com/bioc/DOSE/f2882c1bf60496619a3ff40b434ade673ee0c460/"
ENRICHPLOT = "https://raw.githubusercontent.com/bioc/enrichplot/ae4470158b2c3e423ef997cb2b7e2ae423ac5b01/"
SOURCES = {
    "gsea.R": (DOSE + "R/gsea.R", "272c4e6db86f4231c37b97196c44c6cc1173fb8597543ab3351ad56191b34412"),
    "theme.R": (DOSE + "R/simplot.R", "230200c5ea572734ca34e9160b24286063020c58a3513866017995dda45805dc"),
    "gseaplot.R": (ENRICHPLOT + "R/gseaplot.R", "1a0b9baf6a2e193f3c81c82fbffd3dc167dafc7505793f7cff790c780e979b38"),
    "geneList.rda": (DOSE + "data/geneList.rda", "701376a57945475bd7e364dd2cda97c3780833dd23c9b8f7c5bb48bf62afac05"),
    "DGN_PATHID2EXTID.rda": (DOSE + "data/DGN_PATHID2EXTID.rda", "3ac866f95e64c5167de5efa6acc8a63b852a7c20d5e71eff4e08d70df5936115")
}
CASES = ("dose-15", "dose-50", "dose-150", "dose-400", "positive", "negative", "unweighted", "closest", "tie")
MODES = ("all", "preranked", "runningScore")
LABELS_SHA = "f63c77b4a4735901a5584bd51d0c02382f3a541f3acadb8e3ec957415338338d"


def require(ok, message):
    if not ok:
        raise ValueError(message)


def sha(path):
    with path.open("rb") as f:
        return hashlib.file_digest(f, "sha256").hexdigest()


def read(path):
    with path.open(encoding="utf-8-sig", newline="") as f:
        return list(csv.DictReader(f, delimiter="\t"))


def execute(cmd, code=0):
    p = subprocess.run([str(x) for x in cmd], capture_output=True, text=True, encoding="utf-8",
                       errors="replace", timeout=300)
    if p.returncode != code:
        if p.returncode == 3 or "there is no package called" in p.stderr:
            raise FileNotFoundError(p.stderr.strip())
        raise ValueError(f"Exit {p.returncode} expected {code}. {p.stderr[-1000:]}")
    return p


def run_cli(args, dest, method, *options, code=0):
    execute([args.java, "-jar", args.jar, "enrichment-tools", method, *options, "--out", dest,
             "--no-log", "--no-config"], code)
    require(json.loads((dest / "analysis-status.json").read_text())["exit_code"] == code, "Exit status mismatch")
    if code:
        require((dest / "WARNINGS.md").is_file() and not list(dest.glob("*.tsv"))
                and not (dest / "plot.svg").exists(), "Unmarked or partially published failure")


def sources(args):
    path = args.sources or args.out / "references"
    if args.download:
        path.mkdir()
    for name, (url, digest) in SOURCES.items():
        if args.download:
            with urlopen(url, timeout=60) as src:
                raw = src.read()
            require(hashlib.sha256(raw).hexdigest() == digest, f"Unexpected upstream bytes for {name}")
            (path / name).write_bytes(raw)
        require(sha(path / name) == digest, f"Check exact release bytes for {name}")
    return path


def check_svg(path, mode, title, summary):
    root = ET.parse(path).getroot()
    require(root.findtext("{*}title") == title, "Incorrect SVG title")
    for panel, line_class in (("preranked", "metric-hit"), ("runningScore", "score-hit")):
        on = mode in ("all", panel)
        group = root.find(f".//{{*}}g[@id='{panel}']")
        require((group is not None) == on, f"Missing or extra panel {panel}")
        if on:
            lines = group.findall(f".//{{*}}line[@class='{line_class}']")
            require(len(lines) == int(summary["hits"]), f"Wrong number of plotted hits in {panel}")
    if mode != "preranked":
        x = root.find(".//{*}line[@id='es-marker']")
        poly = root.find(".//{*}polyline[@id='score-curve']")
        points = poly.attrib["points"].split()
        require(len(points) == int(summary["ranked"]), "Incomplete curve")
        rank = int(summary["marker_rank"])
        require(int(x.attrib["data-rank"]) == rank and x.attrib["x1"] == x.attrib["x2"]
                == points[rank - 1].split(",")[0], "Wrong marker location")


def verify_plot(args, case):
    d = args.out / case
    ref, = read(d / "summary.tsv")
    title = case + " <ES> & labels"
    options = ["--ranking", d / "ranking.tsv", "--memberships", d / "memberships.tsv",
               "--term", ref["term"], "--title", title, "--exponent", ref["exponent"]]
    fingerprints = {}
    for by in MODES:
        dest = d / ("java-" + by)
        score = ["--results", d / "result.tsv"] if by == "all" else ["--reported-es", ref["reported_es"]]
        run_cli(args, dest, "gseaplot", *options, *score, "--by", by)
        check_svg(dest / "plot.svg", by, title, ref)
        for name in ("summary.tsv", "curve.tsv"):
            value = sha(dest / name)
            require(fingerprints.setdefault(name, value) == value, "Mode changed inferred values")
    result = d / "java-all"
    summary, = read(result / "summary.tsv")
    for name in ("term", "ranked", "hits", "marker_rank", "reported_es", "computed_es"):
        if name.endswith("_es"):
            require(math.isclose(float(ref[name]), float(summary[name]), abs_tol=1e-13), f"{case} {name}")
        else:
            require(ref[name] == summary[name], f"{case} {name}")
    errors = {}
    for x, y in zip(read(d / "reference.tsv"), read(result / "curve.tsv"), strict=True):
        require((x["x"], x["gene"], x["position"] == "1") == (y["rank"], y["gene"], y["hit"] == "true"),
                f"{case} rank, gene or membership at {x['x']}")
        for k in ("geneList", "runningScore", "ymin", "ymax"):
            err = abs(float(x[k]) - float(y["statistic" if k == "geneList" else k]))
            require(err <= 1e-13, f"{case} {k} at {x['x']}")
            errors[k] = max(errors.get(k, 0), err)
    return dict(reference=ref, max_absolute_error=errors, same_tables_in_all_modes=fingerprints)


def labels(args, values):
    with (args.out / "labels.tsv").open("w", encoding="utf-8", newline="") as f:
        writer = csv.writer(f, delimiter="\t", lineterminator="\n")
        writer.writerow(["label"])
        writer.writerows([v] for v in values)
    report = {}
    for kind, switch, pattern in (("class", "--pattern", "[^-]+"), ("word", "--pattern", "[A-Za-z0-9_]+"),
                                  ("literal", "--fixed", ".*")):
        dest = args.out / ("java-" + kind)
        run_cli(args, dest, "str-extract", "--input", args.out / "labels.tsv", "--column", "label",
                switch, pattern, "--na-value", "<missing>")
        reference = (args.out / (kind + ".txt")).read_text(encoding="utf-8").splitlines()
        for i, (x, y, z) in enumerate(zip(values, read(dest / "labels.tsv"), reference, strict=True), 1):
            flag = {"<missing>": "NA", "<none>": "false"}.get(z, "true")
            require(y == {"row": str(i), "value": x, "match": z if flag == "true" else "", "matched": flag},
                    f"{kind} label at row {i}")
        report[kind] = dict(rows=len(reference), matches=sum(v not in ("<none>", "<missing>") for v in reference),
                            sha256=sha(dest / "labels.tsv"))
    return report


def main():
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("--jar", type=Path, required=True)
    p.add_argument("--out", type=Path, required=True)
    p.add_argument("--java", default="java")
    p.add_argument("--rscript", default="Rscript")
    p.add_argument("--labels", type=Path, help="Optional six-label study.py output")
    g = p.add_mutually_exclusive_group(required=True)
    g.add_argument("--download", action="store_true", help="Download the five pinned public release files")
    g.add_argument("--sources", type=Path, help="Directory containing the five exact files")
    args = p.parse_args()
    args.out.mkdir()
    base = sources(args)
    data = []
    if args.labels:
        require(sha(args.labels) == LABELS_SHA, "Verify the original study archives with study.py")
        data = [r["label"] for r in read(args.labels)]
    n = len(data)
    data.extend(["--first-second", "-", "---", "a", "x-Z", "", " a b ", "x–y", "αβ-9", "样本-A", "a.*z",
                 ".*", "<missing>", 'quoted "label"', "1_2", "77--", "Å-å", "🧬-A", "-_0-3"])
    (args.out / "input.txt").write_bytes(("\n".join(data) + "\n").encode())
    script = Path(__file__).with_name("reference.R")
    result = execute([args.rscript, "--vanilla", script, base, args.out])
    if result.stderr:
        print(result.stderr.rstrip(), file=sys.stderr)
    report = dict(jar_sha256=sha(args.jar), reference_sha256=sha(script), verifier_sha256=sha(Path(__file__)),
                  sources=SOURCES, modes=MODES, study_label_rows=n, labels=labels(args, data),
                  plots={name: verify_plot(args, name) for name in CASES})
    src = args.out / "positive"
    common = ["--ranking", src / "ranking.tsv", "--term", "P", "--reported-es", "0.2"]
    run_cli(args, args.out / "missing", "gseaplot", *common, "--memberships", args.out / "absent", code=3)
    run_cli(args, args.out / "invalid", "gseaplot", *common, "--memberships", src / "memberships.tsv",
            "--exponent", "-1", code=2)
    report["exit_codes"] = {"missing": 3, "invalid": 2}
    (args.out / "checked.json").write_text(json.dumps(report, indent=2, allow_nan=False) + "\n", encoding="utf-8")
    print("Checked", len(CASES), "cases in three plot modes and three stringr extraction patterns.")


if __name__ == "__main__":
    try:
        main()
    except (FileNotFoundError, URLError) as exc:
        print("SKIP3. Restore the missing runtime, labeled inputs or reference files.", exc, file=sys.stderr)
        sys.exit(3)
    except (ValueError, OSError, KeyError, ET.ParseError, subprocess.SubprocessError) as exc:
        print("FAIL2. Inspect releases, input identity and diagnostics. Use a new output directory.", exc, file=sys.stderr)
        sys.exit(2)
