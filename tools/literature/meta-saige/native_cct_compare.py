"""Compare the native gene-mask CCT with the unmodified publication-release R function."""
import argparse
import csv
import hashlib
import json
import math
from pathlib import Path
import platform
import random
import subprocess


SOURCE_SHA = "44040683b19dc1e7f6f0275e76618c7a3c0efbb6334ef2046fcd84bab24f4a44"
R_COMPARE = """
args <- commandArgs(TRUE)
expressions <- parse(file=args[1])
selected <- Filter(function(x) is.call(x) && identical(x[[1]], as.name("<-")) &&
                   identical(x[[2]], as.name("CCT")), as.list(expressions))
stopifnot(length(selected) == 1L)
eval(selected[[1]])
rows <- read.delim(args[2], stringsAsFactors=FALSE)
sink(args[3])
cat("gene\\tp\\twarnings\\n")
for (g in unique(rows$GENE)) {
    w <- character()
    p <- withCallingHandlers(CCT(rows$pval[rows$GENE == g]), warning=function(x) {
         w <<- c(w, conditionMessage(x)); invokeRestart("muffleWarning") })
    cat(g, sprintf("%.17g", p), length(w), sep="\\t"); cat("\\n")
}
sink()
cat(R.version.string)
"""


def digest(path):
    with path.open("rb") as inp:
        return hashlib.file_digest(inp, "sha256").hexdigest()


def panels():
    groups = {
        "mid": [.1, .2, .5], "near_half": [.25, .75], "one": [1, .001, .99],
        "zero_and_one": [1, 0, .75], "all_ones": [1, 1, 1], "zero": [0],
        "tail": [1e-11, .1, .2], "small": [1e-20, 1e-19],
        "tail_cut": [1e-16, 1e-16], "tail_below": [math.nextafter(1e-16, 0), 1e-16],
        "overflow": [math.ulp(0.0), .5], "upper": [math.nextafter(1, 0), .5],
    }
    gen = random.Random(1639503)
    for i in range(600):
        size = 1 + i % 9
        values = [gen.random() for _ in range(size)]
        if i % 3 == 1:
            values[0] = 10.0 ** -gen.uniform(2, 310)
        elif i % 3 == 2:
            values[0] = math.nextafter(1.0, 0.0) if i % 2 else 1.0
        groups[f"panel{i:03d}"] = values
    return groups


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    for key in ("jar", "source", "work", "report"):
        parser.add_argument("--" + key, type=Path, required=True)
    parser.add_argument("--java", default="java")
    parser.add_argument("--rscript", default="Rscript")
    args = parser.parse_args()
    if digest(args.source) != SOURCE_SHA:
        raise ValueError("MetaSAIGE.R must match the immutable v1.0 release")
    work = args.work.resolve()
    work.mkdir(parents=True, exist_ok=False)
    groups = panels()
    inputs = work / "masks.tsv"
    with inputs.open("w", newline="", encoding="utf8") as f:
        out = csv.writer(f, delimiter="\t", lineterminator="\n")
        out.writerow(["CHR", "GENE", "pval", "mask"])
        for gene, values in groups.items():
            for i, p in enumerate(values):
                out.writerow([7, gene, format(p, ".17g"), f"m{i+1}"])
    script = work / "compare.R"
    script.write_text(R_COMPARE, encoding="utf8")
    oracle = work / "original.tsv"
    r = subprocess.run([args.rscript, "--vanilla", str(script), str(args.source.resolve()), str(inputs),
                        str(oracle)], capture_output=True, text=True, check=True)
    dest = work / "native"
    subprocess.run([args.java, "-jar", str(args.jar.resolve()), "meta-saige", "combine-masks", "--input",
                    str(inputs), "--out", str(dest)], check=True)
    with oracle.open(encoding="utf8") as f:
        expected = {row["gene"]: row for row in csv.DictReader(f, delimiter="\t")}
    with (dest / "combined.tsv").open(encoding="utf8") as f:
        got = {row["GENE"]: row for row in csv.DictReader(f, delimiter="\t")}
    assert groups.keys() == expected.keys() == got.keys()
    max_abs = 0.0
    max_relative = 0.0
    exact = 0
    warnings = 0
    overflows = 0
    for gene, row in got.items():
        a, b = float(expected[gene]["p"]), float(row["computed_cauchy"])
        abs_error = abs(a-b)
        relative = abs_error / max(abs(a),abs(b)) if a != b else 0.0
        assert math.isclose(a, b, rel_tol=2e-14, abs_tol=0.0), (gene, a, b)
        assert len(groups[gene]) == int(row["mask_count"]) and row["reported_cauchy"] == "NA"
        assert (expected[gene]["warnings"] == "1") == (row["status"] == "exact-one-fallback"), gene
        exact += int(a == b)
        warnings += int(expected[gene]["warnings"])
        overflows += row["status"] == "source-arithmetic-overflow"
        max_abs, max_relative = max(max_abs, abs_error), max(max_relative, relative)
    result = dict(status="PASS", platform=platform.system(), source_sha256=SOURCE_SHA,
                  jar_sha256=digest(args.jar), r_version=r.stdout.strip(), panels=len(groups),
                  component_p_values=sum(map(len, groups.values())), identical_binary64=exact,
                  maximum_absolute_difference=max_abs, maximum_relative_difference=max_relative,
                  relative_tolerance=2e-14, exact_one_warnings=warnings, flagged_overflows=overflows,
                  input_sha256=digest(inputs), oracle_sha256=digest(oracle),
                  cli_output_sha256=digest(dest / "combined.tsv"))
    with args.report.open("x", encoding="utf8") as f:
        json.dump(result, f, indent=2)
        f.write("\n")
    print(json.dumps(result))


if __name__ == "__main__":
    main()
