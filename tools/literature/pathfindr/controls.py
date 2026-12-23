#!/usr/bin/env python3
# SPDX-License-Identifier: GPL-3.0-or-later
"""Exercise adjustment families, mapping, ties, null results and failure exits."""
import argparse
import json
from pathlib import Path
import subprocess
import verify


def run(java, jar, rscript, source, root):
    root = root.resolve()
    root.mkdir()

    def write(filename, contents):
        path = root / filename
        path.write_bytes(contents.encode("utf-8"))
        return path

    stats = write("input.tsv", "Gene.symbol\tlogFC\tadj.P.Val\nA\t1\t0.04\nB\t-2\t0.01\n"
                  "C\t0\t0.05\nD_old\t1\t0.003\nF\t2\t0\nF\t-2\t0.0001\nU\t-1\t0.004\nG\t1\t0.06\n")
    aliases = write("aliases.tsv", "alias\tsymbol\nD_old\tD\nE\tD\nD\tD\n")
    nodes = "ABCDEFGHIJKLMNOPQRSTUVWXYZ"
    pin = write("graph.sif", "".join(f"{a}\tpp\t{b}\n" for a, b in zip(nodes, nodes[1:])))
    gmt = write("terms.gmt", "a\tnear\tB\tA\tC\nb\tdistant\tH\tI\tJ\nc\tpartial\tA\tB\tE\tF\n"
                "d\trepeated\tD\tD\tC\tA\tOFF\ne\tempty\tX1\tY1\nf\tsmall\tG\n")
    networks = write("networks.tsv", "iteration\tscore\tgenes\n1\t7\tA,B,C\n1\t7\tA,B,C,E,F\n"
                     "1\t5\tD,E,F\n1\t2\tG,H\n2\t5\tA,B,C,F\n2\t4\tA,B,D,E,G,H\n"
                     "2\t3\tD,E,F\n3\tNA\tNA\n4\t1\tA,B,C,E,F\n4\t2\tC,B,A,D,F\n")
    opts = [java, "-jar", jar, "enrichment-tools", "pathfindr", "--input", stats, "--pin", pin, "--gmt", gmt,
            "--min-size", "2", "--aliases", aliases, "--no-config", "--no-log"]
    report = {}
    for adj in ["bonferroni", "holm", "hochberg", "BY", "BH", "fdr", "none", "empty", "ties"]:
        threshold = "0" if adj == "empty" else "0.25"
        method = "bonferroni" if adj in ("empty", "ties") else adj
        quantile = "0.5" if adj == "ties" else "-1"
        candidate, expected = root / adj, root / ("R-" + adj)
        subprocess.run([*opts, "--networks", networks, "--adjust", method, "--quantile", quantile,
                        "--enrichment-threshold", threshold, "--out", candidate], check=True)
        subprocess.run([rscript, "--vanilla", Path(__file__).with_name("reference.R"), source, stats, pin, gmt,
                        networks, expected, "2", "300", quantile, "0.02", "0.05", method, threshold, aliases], check=True)
        report[adj] = verify.compare(expected, candidate)
        verify.require(bool(report[adj]["rows"]["summary"]) == (adj != "empty"), adj)
        if adj == "empty":
            verify.require("No enriched terms" in (candidate / "WARNINGS.md").read_text(), "Missing warning")

    bad = write("gap.tsv", "iteration\tscore\tgenes\n1\t10\tA,B,C\n3\t9\tC,B,A\n")
    failures = {"missing": (3, ["--search-jar", root / "absent.jar"]),
                "invalid": (2, ["--search-jar", aliases]), "gap": (2, ["--networks", bad]),
                "both": (2, ["--networks", networks, "--search-jar", aliases]),
                "bounds": (2, ["--networks", networks, "--max-size", "1"])}
    for name, (code, extra) in failures.items():
        dest = root / name
        got = subprocess.run([*opts, *extra, "--out", dest], capture_output=True)
        marker = "SKIP3" if code == 3 else "FAIL2"
        verify.require(got.returncode == code and marker.encode() in got.stderr, name)
        verify.require(json.loads((dest / "analysis-status.json").read_text())["exit_code"] == code, name)
        verify.require(marker in (dest / "WARNINGS.md").read_text(), name)
        verify.require(not list(dest.glob("*.tsv")) and not (dest / "work").exists(), name)
    report["exits"] = {name: code for name, (code, _) in failures.items()}
    write("checks.json", json.dumps(report, indent=2, allow_nan=False) + "\n")


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--java", default="java")
    parser.add_argument("--jar", type=Path, required=True)
    parser.add_argument("--rscript", default="Rscript")
    parser.add_argument("--source", type=Path, required=True, help="Pinned pathfindR/R directory")
    parser.add_argument("--out", type=Path, required=True)
    args = parser.parse_args()
    run(args.java, args.jar, args.rscript, args.source, args.out)
