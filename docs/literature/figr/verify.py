"""Compare prepared-matrix Java scoring with source-pinned FigR and P153 on synthetic data."""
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

FILES = {
    "DORCs.R": "4f6314a60ff6fc7eb3bc383408b9af45fef19cac74992e84270d7dfe1f9090db",
    "DESCRIPTION": "7c155b2c96c574abdc0b1683575eabec32d397c44cbaeca082f4e056ce686546",
    "PBMC.ipynb": "db5a10bd6e93683762589b58712a149ac649df10dcc2508f8e03229b8e2b5169",
}
FIGR = "094f5aa036aa9dc09b85d60c13dd9ead7da416fd"
P153 = "8096f6548b112f97f0f2eb739f25c6c9dbdba8b4"

# Only evaluate the upstream correlation function and the notebook's statistical statements.
# The harness supplies feature IDs, numerical matrices, and a sequential replacement for scheduling.
R = r"""
options(digits=17)
ast <- parse(file=commandArgs(TRUE)[1])
stopifnot(identical(ast[[1]][[2]], as.name("chunkCore")))
eval(ast[[1]])
mat <- function(f) as.matrix(read.delim(f, row.names=1, check.names=FALSE))
A <- mat("atac.tsv")
X <- mat("rna.tsv")
pairs.E2G.chr.res <- read.delim("pairs.tsv")
OVd <- data.frame(Gene=match(pairs.E2G.chr.res$gene_id, rownames(X)),
                  Peak=match(pairs.E2G.chr.res$peak_id, rownames(A)))
M <- mat("background.tsv")[rownames(A),,drop=FALSE]
bg <- matrix(match(M, rownames(A)), nrow=nrow(A))
measure <- function(pairs) chunkCore(c(1L,nrow(pairs)), A, X, pairs, "spearman")
OVd$rObs <- measure(OVd)
bgCor <- sapply(seq_len(ncol(bg)), function(i) {
    @SWAP@
    measure(OVdBg)
})
stopifnot(!anyNA(bgCor))
ObsCor.chr <- cbind(OVd, bgCor)
@STATS@
write.table(pairs.E2G.chr.res, "original.tsv", quote=FALSE, sep="\t", row.names=FALSE)
writeLines(c(as.character(getRversion()), as.character(packageVersion("Matrix")),
             as.character(packageVersion("matrixStats"))), "versions.txt")
"""


def sha(path):
    with path.open("rb") as stream:
        digest = hashlib.sha256()
        for data in iter(lambda: stream.read(1024 * 1024), b""):
            digest.update(data)
    return digest.hexdigest()


def write(path, rows):
    with path.open("w", encoding="utf-8", newline="") as stream:
        csv.writer(stream, delimiter="\t", lineterminator="\n").writerows(rows)


def read(path):
    with path.open(encoding="utf-8", newline="") as stream:
        return list(csv.reader(stream, delimiter="\t"))


def fixture(d):
    rng = random.Random(153)
    cells = ["C%d" % i for i in range(31)]
    rng.shuffle(cells)
    genes = ["g%d" % i for i in range(9)]
    peaks = ["p%d" % i for i in range(27)]
    x = [[rng.randrange(5) for _ in cells] for _ in genes]
    a = [[rng.randrange(-2, 4) for _ in cells] for _ in peaks]
    a[0] = x[0]
    a[1] = [-v for v in x[0]]
    a[2] = [0] * len(cells)
    write(d/"rna.tsv", [["gene_id", *cells]] + [[g, *v] for g, v in zip(genes, x)])
    write(d/"atac.tsv", [["peak_id", *cells]] + [[p, *v] for p, v in zip(peaks, a)])
    pairs = [(g, p) for g in genes for p in peaks[:11]]
    rng.shuffle(pairs)
    pairs.append(pairs[0])
    write(d/"pairs.tsv", [["gene_id", "peak_id"], *pairs])
    draws = [[p, *[rng.choice(peaks[3:]) for _ in range(100)]] for p in reversed(peaks)]
    draws[-5] = ["p4"] * 101  # Equality at a degenerate null for every p4 pair.
    write(d/"background.tsv", [["peak_id"] + ["bg%d" % i for i in range(1, 101)], *draws])


def oracle(d, args):
    for file, expected in FILES.items():
        if sha(args.source/file) != expected:
            raise ValueError(f"Restore the pinned {file} from docs/literature/figr.md")
    notebook = json.loads((args.source/"PBMC.ipynb").read_text(encoding="utf-8"))
    code = "\n".join("".join(c["source"]) for c in notebook["cells"] if c["cell_type"] == "code")
    swap = "\n".join(line for line in code.splitlines() if line.strip().startswith(("OVdBg <-", "OVdBg$Peak <-")))
    stats = code[code.index("pairs.E2G.chr.res$rObs ="):].split("saveRDS(", 1)[0]
    if len(swap.splitlines()) != 2 or "matrixStats::rowSds" not in stats or "stats::pnorm" not in stats:
        raise ValueError("Missing P153 scoring statements")
    (d/"reference.R").write_text(R.replace("@SWAP@", swap).replace("@STATS@", stats), encoding="utf-8")
    env = dict(os.environ, LC_ALL="C")
    if (args.source/"Rlib").is_dir():
        env["R_LIBS_USER"] = str(args.source/"Rlib")
    subprocess.run([args.rscript, "--vanilla", "reference.R", str(args.source/"DORCs.R")],
                   cwd=d, env=env, check=True, timeout=120)


def verify(d, args):
    fixture(d)
    oracle(d, args)

    def run(name, background, expected):
        cmd = [args.java, "-jar", str(args.jar), "figr", "score", "--rna", "rna.tsv",
               "--atac", "atac.tsv", "--pairs", "pairs.tsv", "--background", background,
               "--out", name, "--no-config", "--no-log"]
        proc = subprocess.run(cmd, cwd=d, capture_output=True, text=True, timeout=120)
        if proc.returncode != expected:
            raise RuntimeError(proc.stdout + proc.stderr)
        root = d/name
        if json.loads((root/"analysis-status.json").read_text())["exit_code"] != expected:
            raise ValueError("Unexpected status")
        if expected:
            tag = {2: "FAIL2", 3: "SKIP3"}[expected]
            if tag not in proc.stderr or tag not in (root/"WARNINGS.md").read_text() or (root/"scores.tsv").exists():
                raise ValueError("Missing diagnostic or partial result")

    run("result", "background.tsv", 0)
    run("missing", "absent.tsv", 3)
    invalid = read(d/"background.tsv")
    invalid[-1][1] = "p2"  # constant matched row
    write(d/"invalid.tsv", invalid)
    run("bad", "invalid.tsv", 2)
    expected, actual = read(d/"original.tsv"), read(d/"result"/"scores.tsv")
    if len(actual) != len(expected) or len(expected) != 101 or expected[0] != actual[0]:
        raise ValueError("Check result dimensions and column order")
    maxima = dict.fromkeys(expected[0][2:], 0.0)
    missing = compared = 0
    for left, right in zip(expected[1:], actual[1:]):
        if left[:2] != right[:2] or len(right) != 6:
            raise ValueError("Pair order or dimensions changed")
        for key, a, b in zip(maxima, left[2:], right[2:]):
            if a == b == "NA":
                missing += 1
            else:
                diff = abs(float(a) - float(b))
                if not diff <= 1e-12:
                    raise ValueError(f"{left[:2]} {key}: R {a}, Java {b}")
                maxima[key] = max(maxima[key], diff)
                compared += 1
    if missing != 18 or compared + missing != 400:
        raise ValueError("Missing constant-target controls")
    zero_sd = sum(float(row[3]) == 0 for row in expected[1:])
    if zero_sd < 9:
        raise ValueError("Missing degenerate background controls")
    versions = dict(zip(["R", "Matrix", "matrixStats"], (d/"versions.txt").read_text().splitlines()))
    return dict(jar_sha256=sha(args.jar), package="FigR 0.1.0", versions=versions,
                figr_commit=FIGR, notebook_commit=P153, source_sha256=FILES,
                comparison=dict(synthetic_pairs=100, ordered_ids=True, cells=31, background_draws=100,
                                numeric_fields=compared, matched_na=missing, zero_sd=zero_sd,
                                max_abs_error=maxima,
                                tolerance=1e-12, missing_background="SKIP3", constant_background="FAIL2"))


if __name__ == "__main__":
    parser = argparse.ArgumentParser()
    parser.add_argument("--java", default="java")
    parser.add_argument("--jar", type=lambda p: Path(p).resolve(), required=True)
    parser.add_argument("--rscript", default="Rscript")
    parser.add_argument("--source", type=lambda p: Path(p).resolve(), required=True)
    parser.add_argument("--out", type=Path, required=True)
    args = parser.parse_args()
    args.out.parent.mkdir(parents=True, exist_ok=True)
    with tempfile.TemporaryDirectory(dir=args.out.parent) as scratch:
        result = verify(Path(scratch).resolve(), args)
    args.out.write_text(json.dumps(result, sort_keys=True, indent=2, allow_nan=False) + "\n", encoding="utf-8")
