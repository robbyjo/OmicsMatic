# SPDX-License-Identifier: GPL-3.0-or-later
"""Compare the packaged route and a standalone R call on generated controls only."""
import argparse
import csv
import hashlib
import json
import os
from pathlib import Path
import subprocess
import sys

REFERENCE = r"""args <- commandArgs(trailingOnly=TRUE)
.libPaths(c(args[1], .Library), include.site=FALSE)
suppressPackageStartupMessages(library(clusterProfiler))
stopifnot(getRversion()=="4.3.3", as.character(packageVersion("clusterProfiler"))=="4.10.1")
BiocParallel::register(BiocParallel::SerialParam(), default=TRUE)
options(mc.cores=1L)
d <- read.csv("input/conditions.csv", stringsAsFactors=FALSE)
d <- subset(d, KO=="MED12" & cell_type=="Teff")
m <- read.delim("input/sets.tsv")
RNGkind("Mersenne-Twister", "Inversion", "Rejection")
set.seed(4819)
for (group in c("Resting", "Stimulated")) {
    x <- subset(d, stimulation==group)
    v <- sort(na.omit(setNames(x$log2FoldChange, x$gene_name)), decreasing=TRUE)
    fit <- GSEA(v, TERM2GENE=m)
    adapter <- readRDS(file.path("paired", "engine", paste0(group, ".rds")))
    stopifnot(identical(v, adapter@geneList), identical(fit@result, adapter@result),
              identical(fit@geneSets, adapter@geneSets), nrow(fit@result)==2)
}
v <- read.delim("input/ranked.tsv")
m <- read.delim("input/empty.tsv")
set.seed(4819)
fit <- GSEA(setNames(v$statistic, v$gene), TERM2GENE=m)
empty <- readRDS("empty/engine/ranked.rds")
stopifnot(identical(fit@result, empty@result), nrow(fit@result)==0)
cat("Matched both conditions and the filtered empty result.\n")
"""


def controls(root):
    root.mkdir()
    # Nonbiological identifiers. Include one repeated ranked name, tied
    # statistics, an omitted observation and a duplicate term/gene pair.
    symbols = [f"u{i:03d}" for i in range(120)]
    symbols[4] = symbols[3]
    stats = [(59.5-i)*0.417 + (i % 3)*0.03 for i in range(120)]
    stats[22] = stats[21]
    with (root/"conditions.csv").open("w", encoding="utf-8", newline="") as out:
        w = csv.writer(out)
        w.writerow(["KO", "cell_type", "stimulation", "gene_name", "log2FoldChange"])
        for group, sign in [("Resting", 1), ("Stimulated", -1)]:
            for i in range(119, -1, -1):
                w.writerow(["MED12", "Teff", group, symbols[i], format(sign*stats[i], ".11f")])
            w.writerow(["MED12", "Teff", group, "ignore", "NA"])
            w.writerow(["MED12", "Treg", group, "other", 1000])
            w.writerow(["other", "Teff", group, "control", 1000])
    sets = {"Positive": list(range(2, 18)) + [19, 30, 35, 2],
            "Negative": [84, 91] + list(range(100, 119)),
            "Tiny": list(range(9)), "Mixed": list(range(2, 120, 7))}
    for i in range(10):
        sets[f"null_{i}"] = [(i+j*7) % 120 for j in range(17)]
    with (root/"sets.tsv").open("w", encoding="utf-8") as f:
        f.write("gs_name\tgene_symbol\n")
        for term, indexes in sets.items():
            for i in indexes:
                f.write(f"{term}\t{symbols[i]}\n")
    with (root/"ranked.tsv").open("w", encoding="utf-8") as f:
        f.write("gene\tstatistic\n")
        for i, score in enumerate(stats):
            f.write(f"u{i:03d}\t{score:.11f}\n")
    with (root/"empty.tsv").open("w", encoding="utf-8") as f:
        f.write("term\tgene\n")
        for i in range(3, 120, 7):
            f.write(f"Even\tu{i:03d}\n")


def check(ok, message):
    if not ok:
        raise ValueError(message)


def sha(path):
    return hashlib.sha256(path.read_bytes()).hexdigest()


def run(opts):
    dest = opts.work.resolve()
    dest.mkdir(parents=True)
    src = dest/"input"
    controls(src)
    jar = opts.jar.resolve(strict=True)
    rs = opts.rscript.resolve(strict=True)
    lib = opts.library.resolve(strict=True)
    env = dict(os.environ, OMP_NUM_THREADS="1", OPENBLAS_NUM_THREADS="1", MKL_NUM_THREADS="1",
               R_LIBS_USER=str(lib), R_LIBS_SITE=str(lib), LC_ALL="C", TZ="UTC")
    for key in ("R_LIBS", "R_HOME"):
        env.pop(key, None)

    def execute(cmd, log, expected=0):
        p = subprocess.run(cmd, cwd=dest, env=env, stdout=subprocess.PIPE, stderr=subprocess.STDOUT)
        (dest/log).write_bytes(p.stdout)
        if p.returncode == 3 and expected != 3:
            print("SKIP3. Restore the sealed R library before checking this analysis. See", dest/log,
                  file=sys.stderr)
            sys.exit(3)
        check(p.returncode == expected, f"Unexpected exit {p.returncode}. Inspect {dest/log}")

    def analyze(name, ranking, mapping, expected=0, library=lib):
        output = dest/name
        execute([opts.java, "-jar", jar, "enrichment-tools", "gsea-410", *ranking,
                 "--memberships", mapping, "--seed", "4819", "--rscript", rs, "--r-library", library,
                 "--out", output, "--no-config"], name+".log", expected)
        check(json.loads((output/"analysis-status.json").read_text())["exit_code"] == expected, name)
        check((output/"results.tsv").exists() == (expected == 0), name+" results admission")
        warnings = (output/"WARNINGS.md").read_text(encoding="utf8")
        if expected:
            check(("SKIP3" if expected == 3 else "FAIL2") in warnings, "Missing failure instructions")
            return
        with (output/"results.tsv").open(encoding="utf8", newline="") as f:
            return list(csv.DictReader(f, delimiter="\t")), warnings

    paired = ["--p032", src/"conditions.csv"]
    one = ["--ranking", src/"ranked.tsv"]
    rows, warnings = analyze("paired", paired, src/"sets.tsv")
    check(len(rows) == 4 and all(w in warnings for w in
          ("duplicate gene names", "ties in the preranked", "missing log2FoldChange", "repeated term/gene")),
          "Check preserved upstream and Java warnings")
    check([x["condition"] for x in rows] == ["Resting"]*2 + ["Stimulated"]*2, "Wrong conditions")
    check(sum("u003/u003" in x["core_enrichment"] for x in rows) == 2, "Missing duplicate cores")
    empty, warning = analyze("empty", one, src/"empty.tsv")
    check(not empty and "returned no rows" in warning, "Filtered empty result")
    analyze("missing", one, src/"sets.tsv", 3, dest/"absent-library")
    (src/"invalid.tsv").write_text("gene\tstatistic\nA\t2\nB\t3\n")
    analyze("invalid", ["--ranking", src/"invalid.tsv"], src/"sets.tsv", 2)
    (src/"unmapped.tsv").write_text("term\tgene\nunmatched\tx\n")
    analyze("unmapped", one, src/"unmapped.tsv", 2)
    (dest/"reference.R").write_text(REFERENCE, encoding="ascii")
    execute([rs, "--vanilla", "reference.R", lib], "reference.log")
    check("Matched both conditions" in (dest/"reference.log").read_text(encoding="utf8", errors="replace"),
          "Missing direct R confirmation")
    report = dict(jar=sha(jar), verifier=sha(Path(__file__)), seed=4819, paired_rows=len(rows),
                  direct_r_results_identical=True, empty_rows=0, repeated_core_rows=2,
                  missing_library_exit=3, invalid_ranking_exit=2, unmatched_identifiers_exit=2,
                  results_sha256=sha(dest/"paired/results.tsv"), empty_sha256=sha(dest/"empty/results.tsv"),
                  synthetic=True, status="PASS")
    (dest/"report.json").write_text(json.dumps(report, indent=2)+"\n", encoding="ascii")
    print(json.dumps(report))


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--java", default="java")
    for option in ("jar", "work", "library", "rscript"):
        parser.add_argument("--"+option, required=True, type=Path)
    try:
        run(parser.parse_args())
    except (OSError, ValueError, KeyError) as error:
        print("FAIL2.", error, "Check the inputs and logs and retry with a new --work.", file=sys.stderr)
        sys.exit(2)
