"""Check P230 against the public workbook and pinned imputeLCMD R code, plus a P144 filter fixture."""
import argparse
import csv
import hashlib
import json
import math
import subprocess
from pathlib import Path

import openpyxl

WORKBOOK = "cde68e462fdc9e2ee81917f55320f1c15d2c6411df3501d28ead1bfae1f38d65"
MINDET = "0def5605c82e8d432267d4a844b22f32a5ee9c955c524856ce644b61ea07681f"
TOLERANCE = 1e-11
REFERENCE = r"""
source(commandArgs(trailingOnly=TRUE)[[1]])
x <- read.delim("p230.tsv", check.names=FALSE, stringsAsFactors=FALSE, quote="")
samples <- as.matrix(x[, -1])
samples[samples == 0] <- NA_real_
y <- log2(samples)
groups <- split(seq_len(ncol(y)), sub("_[123]$", "", colnames(y)))
stopifnot(length(groups) == 5, all(lengths(groups) == 3))
keep <- Reduce("&", lapply(groups, function(i) rowSums(!is.na(y[,i])) >= 2))
filtered <- y[keep,,drop=FALSE]
stopifnot(nrow(filtered) == 168, sum(is.na(filtered)) == 95)
filled <- impute.MinDet(filtered)
stopifnot(all(is.finite(filled)))
options(digits=17)
save_table <- function(rows, filename)
    write.table(rows, filename, sep="\t", quote=FALSE, row.names=FALSE)
save_table(data.frame(protein_id=x[[1]][keep], filled, check.names=FALSE), "r.tsv")
save_table(data.frame(protein_id=x[[1]][!keep]), "removed.tsv")
save_table(data.frame(sample=colnames(filtered), observed=colSums(!is.na(filtered)),
    q01=apply(filtered, 2, quantile, probs=0.01, type=7, na.rm=TRUE)), "q.tsv")
"""


def require(ok, detail):
    if not ok:
        raise ValueError(detail)


def digest(path):
    h = hashlib.sha256()
    with path.open("rb") as f:
        for block in iter(lambda: f.read(1 << 20), b""):
            h.update(block)
    return h.hexdigest()


def write(path, rows):
    with path.open("x", encoding="utf-8", newline="") as f:
        csv.writer(f, delimiter="\t", lineterminator="\n").writerows(rows)


def read(path):
    with path.open(encoding="utf-8", newline="") as f:
        return list(csv.reader(f, delimiter="\t"))


def run(args, cwd, code=0):
    p = subprocess.run(args, cwd=cwd, capture_output=True, text=True, errors="replace", timeout=120)
    require(p.returncode == code, (args, p.returncode, p.stdout, p.stderr))


def analyze(opts, name, mode, data, design, code=0):
    run([opts.java, "-jar", opts.jar, "protein-groups", mode, "--input", data, "--design", design,
         "--out", name, "--no-config", "--no-log"], opts.work, code)
    out = opts.work / name
    status = json.loads((out / "analysis-status.json").read_text(encoding="utf-8"))
    require(status["exit_code"] == code, status)
    if code:
        require(("FAIL2" if code == 2 else "SKIP3") in (out / "WARNINGS.md").read_text(encoding="utf-8"), status)
        for product in ("matrix", "excluded", "imputed", "quantiles"):
            require(not (out / (product + ".tsv")).exists(), "Unexpected product after skip or failure")
    return out


def compare(actual, reference, labels):
    require(len(actual) == len(reference) and actual[0] == reference[0], "Row count or header differs")
    maximum = 0.0
    for left, right in zip(actual[1:], reference[1:]):
        require(len(left) == len(right) and left[:labels] == right[:labels], (left, right))
        for a, b in zip(left[labels:], right[labels:]):
            diff = abs(float(a) - float(b))
            require(diff <= TOLERANCE, (left[0], a, b))
            maximum = max(maximum, diff)
    return maximum


def ibaq(opts):
    work = opts.work
    book = openpyxl.load_workbook(opts.source / "p230.xlsx", read_only=True, data_only=True)
    try:
        rows = list(book["Table S3"].values)
    finally:
        book.close()
    require(rows[0][0].startswith("Table S4.") and rows[1][0] == "Protein IDs", "Wrong sheet or caption")
    samples = rows[1][4:]
    groups = ("WT", "A110T", "L266S", "G267S", "R359C")
    require(samples == tuple(f"{g}_{j}" for g in groups for j in range(1, 4)), samples)
    values = {r[0]: r[4:] for r in rows[2:]}
    require(len(values) == len(rows)-2 == 472, "Unexpected protein groups")
    write(work / "p230.tsv", [["Protein IDs", *samples]] + [[k, *row] for k, row in values.items()])
    write(work / "groups.tsv", [["sample", "group"]] + [[s, s.rsplit("_", 1)[0]] for s in samples])
    (work / "reference.R").write_text(REFERENCE, encoding="utf-8")
    run([opts.rscript, "--vanilla", "reference.R", opts.source / "impMinDet.R"], work)
    out = analyze(opts, "ibaq", "ibaq", "p230.tsv", "groups.tsv")
    reference = read(work / "r.tsv")
    delta = compare(read(out / "matrix.tsv"), reference, 1)
    qdelta = compare(read(out / "quantiles.tsv"), read(work / "q.tsv"), 2)
    expected = [["protein_id", "reason"]] + [[row[0], "below_two_thirds"] for row in read(work / "removed.tsv")[1:]]
    require(read(out / "excluded.tsv") == expected, "Excluded IDs or order differ")
    imputed = [["protein_id", "sample", "log2_value"]]
    for j, sample in enumerate(samples):
        for row in reference[1:]:
            if values[row[0]][j] in (None, 0):
                imputed.append([row[0], sample, row[j+1]])
    require(len(imputed) == 96, "Unexpected number of imputed observations")
    idelta = compare(read(out / "imputed.tsv"), imputed, 2)
    analyze(opts, "skipped", "ibaq", "p230.tsv", "absent.tsv", 3)
    write(work / "repeated.tsv", [["sample", "group"], ["WT_1", "WT"], ["WT_1", "WT"]])
    analyze(opts, "failed", "ibaq", "p230.tsv", "repeated.tsv", 2)
    return dict(input=len(values), retained=len(reference)-1, excluded=len(expected)-1,
                matrix_cells=(len(reference)-1)*len(samples), samples=len(samples), imputed=len(imputed)-1,
                max_matrix_error=delta, max_quantile_error=qdelta, max_imputation_error=idelta)


def tmt(opts):
    samples = [f"Reporter intensity corrected {i}" for i in range(4)]
    write(opts.work / "reporters.tsv", [["sample", "group"]] +
          [[s, g] for s, g in zip(samples, ["A", "A", "B", "B"])])
    flags = ["Reverse", "Potential contaminant", "Only identified by site"]
    write(opts.work / "tmt.tsv", [
        ["Protein IDs", *flags, "Unique peptides", *samples],
        ["G1", "", "", "", 1, 0, 5, 6, 7],
        ["G2", "", "", "", 2, 1, 2, "NA", 0],
        ["G3", "+", "", "", 1, 2, 3, 4, 5],
        ["G4", "", "+", "", 1, 2, 3, 4, 5],
        ["G5", "", "", "+", 1, 2, 3, 4, 5],
        ["G6", "", "", "", 0, 2, 3, 4, 5],
        ["G7", "", "", "", 1, 0, 2, "", 8],
    ])
    out = analyze(opts, "tmt", "tmt", "tmt.tsv", "reporters.tsv")
    require(read(out / "matrix.tsv") == [["protein_id", *samples], ["G1", "NA", "5.0", "6.0", "7.0"],
                                         ["G2", "1.0", "2.0", "NA", "NA"]], "TMT intensities changed")
    reasons = [*flags, "Unique peptides", "no_complete_group"]
    require(read(out / "excluded.tsv") == [["protein_id", "reason"]] +
            [[f"G{i}", reason] for i, reason in enumerate(reasons, 3)], "TMT exclusion mismatch")
    require(not (out / "imputed.tsv").exists(), "Unexpected TMT imputation")
    return dict(synthetic=True, input=7, retained=2, excluded=5)


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    for name in ("java", "jar", "rscript", "work", "receipt", "source"):
        parser.add_argument("--" + name, type=Path, required=True)
    opts = parser.parse_args()
    for name in ("java", "jar", "rscript", "source"):
        setattr(opts, name, getattr(opts, name).resolve(strict=True))
    require(digest(opts.source / "p230.xlsx") == WORKBOOK, "Expected pinned P230 mmc2.xlsx as p230.xlsx")
    require(digest(opts.source / "impMinDet.R") == MINDET, "Expected pinned CRAN imputeLCMD function")
    require(not opts.receipt.exists(), "Select a new receipt")
    opts.work.mkdir(parents=True)
    sha = digest(opts.jar)
    result = dict(jar_sha256=sha, workbook_sha256=WORKBOOK, mindet_sha256=MINDET,
                  p230=ibaq(opts), p144=tmt(opts), atol=TOLERANCE, missing_design="SKIP3", duplicate_sample="FAIL2")
    require(digest(opts.jar) == sha, "Project JAR changed")
    with opts.receipt.open("x", encoding="utf-8") as stream:
        json.dump(result, stream, sort_keys=True, indent=2, allow_nan=False)
        stream.write("\n")
    print(json.dumps(result, sort_keys=True))


if __name__ == "__main__":
    main()
