"""Control the P163 gene-body statistics against a direct, separate R analysis."""
import argparse
import csv
import hashlib
import json
import math
import os
from pathlib import Path
import random
import subprocess
import tempfile


REFERENCE = r"""
options(digits=17)
.libPaths(c(commandArgs(TRUE), .Library), include.site=FALSE)
stopifnot(getRversion()=="4.6.1", as.character(packageVersion("DESeq2"))=="1.52.0")
suppressPackageStartupMessages(library(DESeq2))
x <- as.matrix(read.delim("counts.tsv", row.names=1))
g <- read.delim("groups.tsv", row.names=1)
g$condition <- factor(g$condition, levels=c("control","test"))
for (kind in c("ratio","external")) {
    d <- DESeqDataSetFromMatrix(x,g,~condition)
    if (kind=="external") sizeFactors(d) <- read.delim("sf.tsv")$size_factor
    d <- DESeq(d)
    ref <- results(d, contrast=c("condition","test","control"), alpha=0.10)
    save_table <- function(tbl, name) {
        write.table(tbl, paste0(kind,name), sep="\t", quote=FALSE, row.names=FALSE)
    }
    save_table(data.frame(gene=rownames(ref),as.data.frame(ref)), "-ref.tsv")
    save_table(data.frame(sample=colnames(d),size_factor=sizeFactors(d)), "-size.tsv")
}
"""


def table(path):
    with path.open(encoding="utf-8", newline="") as f:
        return list(csv.DictReader(f, delimiter="\t"))


def check(flag, message):
    if not flag:
        raise ValueError(message)


def fixtures(root):
    rng = random.Random(832)
    with (root / "counts.tsv").open("w", encoding="utf-8", newline="") as f:
        print("gene", "s1", "s2", "s3", "s4", sep="\t", file=f)
        for i in range(480):
            mean = rng.randint(30, 450)
            ratio = [3, .25, 1.8, .6, 1, 1, 1, 1, 1, 1, 1, 1][i % 12]
            counts = [max(1, round(mean * rng.lognormvariate(0, .23) * k))
                      for k in (1, .83, 1.08 * ratio, .93 * ratio)]
            print(f"g{i}", *counts, sep="\t", file=f)
        print("empty", 0, 0, 0, 0, sep="\t", file=f)
        print("tiny", 0, 1, 0, 0, sep="\t", file=f)
    (root / "groups.tsv").write_text("sample\tcondition\ns1\tcontrol\ns2\tcontrol\ns3\ttest\ns4\ttest\n")
    (root / "sf.tsv").write_text("sample\tsize_factor\ns1\t1.1\ns2\t0.9\ns3\t1.15\ns4\t0.8\n")


def compare(root, name):
    metrics = {}
    main = extended = missing = 0

    def verify(column, value, ref):
        if "NA" in (value, ref):
            check(value == ref, f"{name} {column} missingness differs")
            return
        a, b = float(value), float(ref)
        check(math.isfinite(a) and math.isfinite(b) and math.isclose(a, b, rel_tol=1e-7, abs_tol=1e-12),
              f"{name} {column} differs, {value} vs {ref}")
        metrics[column] = max(metrics.get(column, 0.0), abs(a - b))

    observed = table(root / name / "gb_change.tsv")
    expected = table(root / f"{name}-ref.tsv")
    check(len(observed) == len(expected) == 482, "Count dimensions differ")
    for row, ref in zip(observed, expected):
        check(row["gene"] == ref["gene"], "Gene identity/order differs")
        for column in ("baseMean", "log2FoldChange", "lfcSE", "stat", "pvalue", "padj"):
            verify(column, row[column], ref[column])
        for label, threshold in (("figure5", .05), ("extended7", .10)):
            decision = "NA" if ref["padj"] == "NA" else "no"
            if decision == "no" and float(ref["padj"]) < threshold:
                decision = "increase" if float(ref["log2FoldChange"]) > 0 else "decrease"
            check(row[label] == decision, f"Wrong {label} decision")
        main += row["figure5"] in ("increase", "decrease")
        extended += row["extended7"] in ("increase", "decrease")
        missing += row["extended7"] == "NA"
    check(0 < main < extended and missing >= 1, "Fixture lost a cutoff or NA control")
    obs_sf = table(root / name / "nf.tsv")
    ref_sf = table(root / f"{name}-size.tsv")
    check(len(obs_sf) == len(ref_sf) == 4, "Missing factors")
    for row, ref in zip(obs_sf, ref_sf):
        check(row["sample"] == ref["sample"], "Factor identities differ")
        verify("size_factor", row["size_factor"], ref["size_factor"])
        verify("multiplier", row["normalization_multiplier"], 1 / float(ref["size_factor"]))
    return dict(genes=len(observed), main=main, extended=extended, unavailable=missing,
                maximum_absolute_error=metrics)


def validate(root, args):
    lib = (args.library or args.source / "R-lib").resolve()
    env = dict(os.environ, TEMP=str(root), TMP=str(root), TMPDIR=str(root))
    for key in list(env):
        if key.startswith("LC_") or key in {"LANGUAGE", "LANG", "R_LIBS", "R_LIBS_USER", "R_LIBS_SITE"}:
            env.pop(key)

    def execute(cmd, code=0):
        result = subprocess.run(cmd, cwd=root, env=env, capture_output=True, timeout=360)
        log = (result.stdout + result.stderr).decode("utf-8", errors="replace")
        check(result.returncode == code, f"Expected {code}, got {result.returncode}\n{log[-2500:]}")
        return log

    def nrsa(name, options, code=0):
        log = execute([args.java, "-jar", args.jar.resolve(), "nrsa", *options, "--out", name,
                       "--no-config", "--no-log"], code)
        state = json.loads((root / name / "analysis-status.json").read_bytes())
        check(state["exit_code"] == code, "Wrong status")
        if code:
            marker = "SKIP3" if code == 3 else "FAIL2"
            check(marker in log and marker in (root / name / "WARNINGS.md").read_text(encoding="utf-8"),
                  "Missing diagnostic")
            check(not (root / name / "gb_change.tsv").exists()
                  and not (root / name / "first_change.tsv").exists(), "Unexpected admission")

    fixtures(root)
    (root / "reference.R").write_text(REFERENCE, encoding="utf-8")
    execute([args.rscript, "--vanilla", "reference.R", lib])
    report = dict(profile="DESeq2-1.52.0-R4.6.1", scope="synthetic anonymous gene-body counts")
    command = ["compare", "--input", "counts.tsv", "--samples", "groups.tsv",
               "--r-libraries", lib, "--rscript"]
    for name in ("ratio", "external"):
        controls = [] if name == "ratio" else ["--size-factors", "sf.tsv"]
        nrsa(name, [*command, args.rscript, *controls])
        report[name] = compare(root, name)

    # Times with reordering, a reversal, exact boundaries and unavailable results.
    first = "a\t1\t0.10\nb\t-1\t0.05\nc\tNA\tNA\nd\t1\t1\ne\t-1\t.99\n"
    middle = "e\t-1\t0.10\nd\tNA\tNA\nc\t-1\t0.02\nb\t1\t0.04\na\t1\t0.01\n"
    last = "e\t2\t.001\nd\t-1\t.90\nc\t1\t.04\nb\t2\t.1\na\t1\t.2\n"
    head = "gene\tlog2FoldChange\tpadj\n"
    timing = ["first-change"]
    for hour, data in ((1, first), (4, middle), (12, last)):
        (root / str(hour)).write_text(head + data)
        timing.extend([f"--hour{hour}", str(hour)])
    nrsa("timed", timing)
    rows = table(root / "timed/first_change.tsv")
    calls = [(r["gene"], r["first_detected_hour"], r["direction"]) for r in rows]
    check(calls == [("a", "4", "increase"), ("b", "1", "decrease"), ("c", "4", "decrease"),
                    ("d", "NA", "unresolved"), ("e", "12", "increase")], "First detection differs")
    summary = table(root / "timed/timing.tsv")
    check([float(r["fraction_of_detections"]) for r in summary] == [.25, .5, .25]
          and [float(r["fraction_increase"]) for r in summary] == [0., .5, 1.]
          and [int(r["earlier_unavailable"]) for r in summary] == [0, 1, 0], "Time summary differs")
    report["first_detected"] = [int(r["first_detected"]) for r in summary]
    nrsa("skip", [*command, "absent-Rscript"], 3)
    (root / "4").write_text(head + middle + "a\t1\t.05\n")
    nrsa("fail", timing, 2)
    report["negative_controls"] = dict(missing_runtime=3, duplicate_gene=2)
    return report


def main():
    parser = argparse.ArgumentParser()
    for key in ("source", "java", "jar", "out"):
        parser.add_argument("--" + key, type=Path, required=True)
    parser.add_argument("--rscript", type=Path, default=Path("C:/Program Files/R/R-4.6.1/bin/Rscript.exe"))
    parser.add_argument("--library", type=Path, help="Isolated installation, default SOURCE/R-lib")
    args = parser.parse_args()
    check(not args.out.exists(), "Choose a new JSON path")
    with tempfile.TemporaryDirectory(dir=args.source.resolve()) as folder:
        report = validate(Path(folder), args)
    report["jar_sha256"] = hashlib.sha256(args.jar.read_bytes()).hexdigest()
    with args.out.open("x", encoding="utf-8") as f:
        json.dump(report, f, sort_keys=True, indent=2)
        f.write("\n")


if __name__ == "__main__":
    main()
