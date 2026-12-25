#!/usr/bin/env python3
# SPDX-License-Identifier: GPL-3.0-or-later
"""Check native ABF to detection-weighted scores, P097 decisions and the released workbook."""
import argparse
import csv
from collections import Counter
from decimal import Decimal
from hashlib import sha256
import json
from pathlib import Path
import random
import subprocess

import openpyxl
from p097 import check, require

SOURCE_SHA = "428f68c70d9351668c2eb61b0c870a31877dae731ff34b83d7c3096edd57b2cc"
H = ["h0", "h1", "h2", "h3", "h4"]

# Load the original unmodified 6.0.3 file. These two functions need only base R.
REFERENCE = """
source(commandArgs(trailingOnly=TRUE)[1])
options(digits=17)
traits <- read.delim("traits.tsv",stringsAsFactors=FALSE)
abf <- lapply(traits$stats, function(file) {
  d <- read.delim(file)
  approx.bf.estimates(d$beta/sqrt(d$varbeta),d$varbeta,"quant",sdY=1)$lABF
})
names(abf) <- traits$trait
pairs <- read.delim("pairs.tsv", stringsAsFactors=FALSE)
p <- t(vapply(seq_len(nrow(pairs)),function(i) {
  combine.abf(abf[[pairs$trait1[i]]],abf[[pairs$trait2[i]]],1e-4,1e-4,1e-5,quiet=TRUE)
},numeric(5)))
colnames(p) <- paste0("h",0:4)
write.table(cbind(pairs[c("group","comparison")],p),"reference.tsv",quote=FALSE,sep="\\t",row.names=FALSE)
writeLines(as.character(getRversion()),"r-version.txt")
"""


def read(path):
    with path.open(encoding="utf-8", newline="") as f:
        return list(csv.DictReader(f, delimiter="\t"))


def write(path, header, rows):
    with path.open("x", encoding="utf-8", newline="") as f:
        w = csv.writer(f, delimiter="\t", lineterminator="\n")
        w.writerow(header.split())
        w.writerows(rows)


def execute(d, name, args, expected=0):
    log = d / (name + ".txt")
    with log.open("xb") as stream:
        proc = subprocess.run(args, cwd=d, stdin=subprocess.DEVNULL, stdout=stream,
                              stderr=subprocess.STDOUT, timeout=240)
    if proc.returncode != expected:
        raise ValueError(f"{name} exited {proc.returncode}\n" + log.read_text(errors="replace")[-1800:])


def generate(d):
    rng = random.Random(20261225)
    traits, pairs, weights, joint = [], [], [], []
    for i in range(100):
        group, comparison = "group" + str(i // 10), "comp" + str(i)
        a, b = "traitA" + str(i), "traitB" + str(i)
        # Independent noise and five alternating regional association patterns.
        for name, peak in [(a, [None, 2, None, 2, 2][i % 5]),
                           (b, [None, None, 2, 7, 2][i % 5])]:
            stats = name + ".tsv"
            values = []
            for k in range(12):
                z = rng.uniform(7.8, 9.2) if k == peak else rng.uniform(-1.1, 1.1)
                values.append(("rs" + str(k), z * .1, .01))
            write(d / stats, "SNP beta varbeta", values)
            traits.append((name, "quant", 800, 1, "NA", stats, "NA"))
        pairs.append((comparison, group, a, b))
        weights.append((group, comparison, rng.randint(1, 1250)))
        joint.append((group, comparison, "1e-9" if i % 3 == 0 else "1e-12", 1, -1 if i % 4 == 0 else 1))
    rng.shuffle(weights)
    write(d / "traits.tsv", "trait type n sdY s stats ld", traits)
    write(d / "pairs.tsv", "comparison group trait1 trait2", pairs)
    write(d / "weights.tsv", "group comparison detections", weights)
    write(d / "joint.tsv", "group comparison joint_p beta1 beta2", joint)
    return weights, joint


def synthetic(args, cmd):
    d = args.out
    weights, joint = generate(d)
    require(sha256(args.source.read_bytes()).hexdigest() == SOURCE_SHA, "Restore original claudia.R with LF bytes")
    (d / "control.R").write_text(REFERENCE, encoding="utf-8")
    execute(d, "r", [args.rscript, "--vanilla", "control.R", args.source])
    execute(d, "native", [*cmd, "--engine", "native", "--method", "abf", "--traits", "traits.tsv",
                          "--pairs", "pairs.tsv", "--out", "abf"])
    signals = read(d / "abf/signals.tsv")
    expected = read(d / "reference.tsv")
    require(len(signals) == len(expected) == len(weights), "Incomplete ABF output")
    maximum = 0
    winners = {}
    for a, b in zip(signals, expected, strict=True):
        require((a["group"], a["comparison"]) == (b["group"], b["comparison"]), "Comparison order")
        maximum = max(maximum, *(abs(float(a[h])-float(b[h])) for h in H))
        winners[b["comparison"]] = max(H, key=lambda h: float(b[h])).upper()
    require(maximum < 2e-12 and len(set(winners.values())) == 5, "ABF posterior or pattern mismatch")
    write(d / "calls.tsv", "group comparison winner", [(g, c, winners[c]) for g, c, _ in weights])
    totals = {}
    for g, c, n in weights:
        totals.setdefault(g, Counter())[winners[c]] += n
    configs = [("signals", "abf/signals.tsv"), ("posterior", "reference.tsv"), ("winners", "calls.tsv")]
    for mode, source in configs:
        execute(d, "test-" + mode, [*cmd, "mspa", "--format", mode, "--summary", source,
                                     "--weights", "weights.tsv", "--out", mode])
        peptides = read(d / mode / "peptides.tsv")
        require([(r["group"], r["comparison"], int(r["detections"]), r["winner"]) for r in peptides] ==
                [(g, c, n, winners[c]) for g, c, n in weights], "Changed weight roster or winning hypothesis")
        rows = read(d / mode / "scores.tsv")
        require([r["group"] for r in rows] == list(totals), "Changed group roster")
        for r in rows:
            t = totals[r["group"]]
            require(int(r["peptides"]) == 10 and int(r["detections"]) == sum(t.values()), "Denominator")
            for h in H:
                require(int(r[h + "_n"]) == t[h.upper()], "Incorrect detection count")
            for key, n in [("h3", t["H3"]), ("h4", t["H4"]), ("either", t["H3"]+t["H4"])]:
                require(abs(Decimal(r[key + "_fraction"]) - Decimal(n)/sum(t.values())) < Decimal("1e-26"),
                        f"Incorrect {mode} fraction for {key}")
    require(len({(d / mode / "scores.tsv").read_bytes() for mode, _ in configs}) == 1,
            "Scores differ between input modes")
    execute(d, "replication", [*cmd, "mspa", "--format", "signals", "--summary", "abf/signals.tsv",
                               "--joint", "joint.tsv", "--out", "joint"])
    statuses = Counter()
    for row, (g, c, p, b1, b2) in zip(read(d / "joint/replication.tsv"), joint, strict=True):
        passed = winners[c] == "H4" and Decimal(p)*1980 < Decimal("5e-8")
        status = ("REPLICATED" if b1*b2 > 0 else "CHECK_DIRECTION") if passed else "NOT_REPLICATED"
        require((row["group"], row["comparison"], row["status"]) == (g, c, status), "Replication decision")
        statuses[status] += 1
    exit_codes = {}
    for label, roster, code in [("partial", "short.tsv", 2), ("missing", "absent.tsv", 3)]:
        if code == 2:
            write(d / roster, "group comparison detections", weights[:-1])
        execute(d, "reject-" + label, [*cmd, "mspa", "--format", "signals", "--summary", "abf/signals.tsv",
                                       "--weights", roster, "--out", label], code)
        report = json.loads((d / label / "analysis-status.json").read_text())
        require(report["exit_code"] == code and not (d / label / "scores.tsv").exists()
                and not (d / label / "peptides.tsv").exists(), "Invalid score admission")
        exit_codes[label] = code
    return dict(checked_probabilities=len(winners)*5, max_absolute_error=maximum, winners=Counter(winners.values()),
                replication=statuses, groups=len(totals), modes=[name for name, _ in configs], failures=exit_codes,
                r_version=(d / "r-version.txt").read_text().strip(), source_sha256=SOURCE_SHA)


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--java", default="java")
    parser.add_argument("--rscript", default="Rscript")
    for name in ("jar", "source", "book", "out"):
        parser.add_argument("--" + name, required=True, type=Path)
    args = parser.parse_args()
    args.book = args.book.resolve(strict=True)
    args.source = args.source.resolve(strict=True)
    args.out.mkdir()
    cmd = [args.java, "-jar", args.jar.resolve(strict=True), "coloc-signals"]
    execute(args.out, "workbook", [*cmd, "mspa", "--format", "p097", "--summary", args.book, "--out", "p097"])
    study = check(args.book, args.out / "p097")
    counts = {r["metric"]: int(r["count"]) for r in read(args.out / "p097/counts.tsv")}
    require(all(counts[k] == v for k, v in study["published"].items() if k != "rows"), "P097 count mismatch")
    require(counts["detections"] == 5637800 and counts["support_detections"] == 1784169
            and counts["coverage_count_differs"] == 219, "P097 detection totals")
    study["counts"] = counts
    result = dict(openpyxl=openpyxl.__version__, workbook=study, synthetic=synthetic(args, cmd))
    (args.out / "checks.json").write_text(json.dumps(result, indent=2, allow_nan=False) + "\n")


if __name__ == "__main__":
    main()
