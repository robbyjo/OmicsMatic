"""Compare an actual packaged Rphenograph run and a fresh direct invocation on the same R installation."""
import argparse
import csv
import hashlib
import json
import os
from pathlib import Path
import subprocess

FIXTURES = r'''
iris <- unique(datasets::iris[, 1:4])
cells <- data.frame(cell = paste0("iris", seq_len(nrow(iris))), iris, check.names = FALSE)
write.table(cells, "iris.tsv", sep = "\t", quote = FALSE, row.names = FALSE)
set.seed(117)
x <- matrix(rnorm(100 * 5), ncol = 5)
x[9:12, ] <- x[rep(2, 4), ]
id <- paste0("c", seq_len(nrow(x)))
id[1:3] <- c("NA", "001", "sample A")
write.table(data.frame(cell = id, x), "ties.tsv", sep = "\t", quote = FALSE, row.names = FALSE)
'''

COMPARE = r'''
a <- commandArgs(trailingOnly = TRUE)
invisible(loadNamespace("Rcpp"))
source_data <- read.delim(a[1], quote = "", colClasses = "character", check.names = FALSE, na.strings = NULL)
m <- do.call(cbind, lapply(source_data[-1], as.numeric))
cell <- source_data[[1]]
rownames(m) <- cell
k <- as.integer(a[3])
set.seed(as.integer(a[4]))
expected <- Rphenograph::Rphenograph(m, k)
reference <- expected[[1]]
labels <- expected[[2]]
saved <- readRDS(file.path(a[2], "model.rds"))
stopifnot(identical(as.character(igraph::V(saved[[1]])$name), as.character(igraph::V(reference)$name)),
          identical(igraph::as_edgelist(saved[[1]]), igraph::as_edgelist(reference)),
          identical(igraph::E(saved[[1]])$weight, igraph::E(reference)$weight),
          identical(igraph::membership(saved[[2]]), igraph::membership(labels)),
          identical(igraph::modularity(saved[[2]]), igraph::modularity(labels)))
read_table <- function(name) read.delim(file.path(a[2], name), quote = "", colClasses = "character",
                                       check.names = FALSE, na.strings = NULL)
membership <- read_table("membership.tsv")
want <- rep("NA", nrow(m))
want[as.integer(igraph::V(reference)$name)] <- as.character(igraph::membership(labels))
stopifnot(identical(names(membership), c("cell", "cluster")), identical(membership$cell, cell),
          identical(membership$cluster, want))
nnei <- 0
if (a[5] == "full") {
    edges <- read_table("edges.tsv")
    el <- igraph::as_edgelist(reference)
    stopifnot(identical(names(edges), c("from", "to", "weight")),
              identical(edges$from, cell[as.integer(el[,1])]), identical(edges$to, cell[as.integer(el[,2])]),
              identical(as.numeric(edges$weight), igraph::E(reference)$weight))
    rn <- RANN::nn2(data=m, query=m, k=k+1L, searchtype="standard")$nn.idx[, -1L, drop=FALSE]
    ranks <- read_table("neighbors.tsv")
    stopifnot(identical(names(ranks), c("cell","rank","neighbor")),
              identical(ranks$cell, rep(cell, each=k)), identical(as.integer(ranks$rank), rep(seq_len(k), nrow(m))),
              identical(ranks$neighbor, cell[c(t(rn))]))
    nnei <- nrow(ranks)
} else stopifnot(!file.exists(file.path(a[2], "edges.tsv")), !file.exists(file.path(a[2], "neighbors.tsv")))
stats <- c(cells = nrow(m), features = ncol(m), graph_vertices = igraph::vcount(reference), omitted_cells = sum(want=="NA"),
           graph_edges = igraph::ecount(reference), repeated_edges = sum(igraph::which_multiple(reference)),
           self_loops = sum(igraph::which_loop(reference)), neighbor_ranks_compared = nnei,
           communities = length(unique(igraph::membership(labels))), modularity = sprintf("%.17g", igraph::modularity(labels)))
write.table(data.frame(metric=names(stats),value=unname(stats)), a[6], sep="\t", quote=FALSE, row.names=FALSE)
'''


def main():
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("--jar", required=True, type=Path)
    p.add_argument("--rscript", default="Rscript")
    p.add_argument("--r-library", required=True, type=Path)
    p.add_argument("--out", required=True, type=Path)
    p.add_argument("--java", default="java")
    args = p.parse_args()
    jar, output, library = args.jar.resolve(), args.out.absolute(), args.r_library.resolve()
    output.mkdir(parents=True, exist_ok=False)
    env = dict(os.environ, R_LIBS_USER=str(library))
    (output / "fixtures.R").write_text(FIXTURES, encoding="utf-8")
    (output / "compare.R").write_text(COMPARE, encoding="utf-8")
    subprocess.run([args.rscript, "--vanilla", "fixtures.R"], cwd=output, env=env, check=True)
    base = [args.java, "-jar", str(jar), "rphenograph", "cluster-original", "--no-config", "--no-log"]

    def command(label, args_list, code):
        with (output / (label + ".log")).open("x", encoding="utf-8") as log:
            result = subprocess.run(base + ["--out", label] + list(map(str, args_list)), cwd=output,
                                    env=env, stdout=log, stderr=subprocess.STDOUT)
        if result.returncode != code:
            raise ValueError(f"{label}: expected exit {code}, observed {result.returncode}. Inspect {label}.log")
        status = json.loads((output / label / "analysis-status.json").read_text())
        if status["exit_code"] != code:
            raise ValueError("Status JSON differs from process exit")
        if code:
            if not (output / label / "WARNINGS.md").is_file() or (output / label / "membership.tsv").exists():
                raise ValueError("Failure case has missing remediation or spurious memberships")

    def read_metrics(path):
        with path.open(encoding="utf-8", newline="") as stream:
            return {r["metric"]: r["value"] for r in csv.DictReader(stream, delimiter="\t")}

    common = ["--rscript", args.rscript, "--r-library", library]
    results = {}
    for label, data, k, seed, profile in [
        ("iris", "iris.tsv", 45, 1, "full"), ("ties", "ties.tsv", 2, 17, "full"),
        ("compact", "ties.tsv", 6, 99, "membership"),
    ]:
        command(label, [*common, "--input", data, "--k", k, "--seed", seed, "--tables", profile], 0)
        compare = [args.rscript, "--vanilla", "compare.R", data, label, str(k), str(seed), profile, label + "-stats.tsv"]
        with (output / (label + "-direct.log")).open("x") as f:
            subprocess.run(compare, cwd=output, env=env, stdout=f, stderr=subprocess.STDOUT, check=True)
        values = read_metrics(output / (label + "-stats.tsv"))
        results[label] = {key: float(v) if key == "modularity" else int(v) for key,v in values.items()}
        results[label].update(k=k, seed=seed, tables=profile)
    if results["ties"]["omitted_cells"] == 0 or results["ties"]["self_loops"] == 0:
        raise AssertionError("The tie fixture did not exercise omitted vertices and self loops")
    (output / "duplicate.tsv").write_text("cell\tx\na\t1\nb\t2\na\t3\nd\t4\n")
    (output / "nonfinite.tsv").write_text("cell\tx\na\t1\nb\tInf\nc\t3\nd\t4\n")
    (output / "ragged.tsv").write_text("cell\tx\na\t1\t2\nb\t2\t3\nc\t3\t4\nd\t4\t5\n")
    (output / "empty-graph.tsv").write_text("cell\tx\ty\na\t0\t0\nb\t0\t1\nc\t1\t1\nd\t1\t0\n")
    checks = {
        "missing-input": (3, [*common, "--input", "missing.tsv"]),
        "missing-rscript": (3, ["--input", "ties.tsv", "--rscript", output / "missing-Rscript"]),
        "missing-library": (3, ["--input", "ties.tsv", "--rscript", args.rscript, "--r-library", output / "absent-library"]),
        "too-many-neighbors": (2, [*common, "--input", "ties.tsv", "--k", 99]),
        "empty-graph": (2, [*common, "--input", "empty-graph.tsv", "--k", 2]),
        "upstream-k-one": (2, [*common, "--input", "ties.tsv", "--k", 1]),
        "duplicate-cell": (2, [*common, "--input", "duplicate.tsv", "--k", 2]),
        "nonfinite": (2, [*common, "--input", "nonfinite.tsv", "--k", 2]),
        "ragged-input": (2, [*common, "--input", "ragged.tsv", "--k", 2]),
    }
    for label, (code, request) in checks.items():
        command(label, request, code)
    if "vertices=0, edges=0, modularity=NaN" not in (output / "empty-graph" / "WARNINGS.md").read_text():
        raise AssertionError("Missing diagnostic from the genuine empty graph")
    summary = read_metrics(output / "iris" / "summary.tsv")
    versions = {k: summary[k] for k in ["r_version", "Rphenograph", "RANN", "igraph", "Rcpp", "ggplot2"]}
    report = dict(jar_sha256=hashlib.sha256(jar.read_bytes()).hexdigest(), versions=versions,
                  source_commit="0298487f0ee13aac55eb77d19992f6bd878ba2fc", cases=results,
                  comparison="All graph endpoints, weights, cluster labels, modularity and full-profile neighbor ranks checked by direct upstream execution.",
                  negative_controls={k: v[0] for k, v in checks.items()})
    (output / "report.json").write_text(json.dumps(report, indent=2, allow_nan=False) + "\n", encoding="utf-8")


if __name__ == "__main__":
    main()
