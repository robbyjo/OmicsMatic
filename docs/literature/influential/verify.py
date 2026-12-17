"""Compare native graph construction and outgoing scores against the original R package."""
import argparse
import csv
import hashlib
import json
import math
import os
from pathlib import Path
import subprocess
import tempfile


REFERENCE = r"""
library(influential)
stopifnot(packageVersion("influential") == "2.2.7",
          identical(graph_from_data_frame,igraph::graph_from_data_frame))
options(digits=17)
writeLines(c(as.character(getRversion()),as.character(packageVersion("influential")),
             as.character(packageVersion("igraph"))),"versions")
save_table <- function(x, path) write.table(x,path,sep="\t",quote=FALSE,row.names=FALSE,na="NaN")
for (case in c("explicit","derived","regular","construct")) {
    edges <- read.delim(paste0(case,".tsv"),colClasses="character")
    vertices <- if (case=="explicit") read.delim("nodes.tsv",colClasses="character") else NULL
    g <- graph_from_data_frame(edges,directed=TRUE,vertices=vertices)
    save_table(igraph::as_data_frame(g,what="vertices"),paste0(case,".nodes"))
    save_table(igraph::as_data_frame(g),paste0(case,".edges"))
    if (case=="construct") next
    d <- if (case=="explicit") 2L else 3L
    dc <- degree(g,mode="out")
    h <- h_index(g,mode="out")
    lh <- lh_index(g,mode="out",ncores=1)
    nc <- neighborhood.connectivity(g,mode="out")
    cr <- clusterRank(g,directed=TRUE,ncores=1)
    bc <- betweenness(g,directed=TRUE)
    ci <- collective.influence(g,mode="out",d=d)
    raw <- ivi.from.indices(dc,cr,lh,nc,bc,ci,scaled=FALSE)
    score <- ivi(g,directed=TRUE,mode="out",d=d,ncores=1)
    save_table(data.frame(name=names(dc),degree=dc,h_index=h,lh_index=lh,
               neighborhood_connectivity=nc,cluster_rank=cr,betweenness=bc,
               collective_influence=ci,ivi_unscaled=raw,ivi=score),paste0(case,".scores"))
}
"""


def rows(path):
    with path.open(encoding="utf-8", newline="") as stream:
        return list(csv.reader(stream, delimiter="\t"))


def verify(a, p):
    data = {"explicit": "AB AC BD DA BE BC CE AF",
            "derived": "AF EG BA EF ED GC AG FE GF GB CD CG BD BE DA AH HA",
            "regular": "AB BC CA", "construct": "AA AB AB CA"}
    nodes = p / "nodes.tsv"
    nodes.write_text("name\tpanel\n" + "".join(f"{k}\tX\n" for k in "ABCDEFG"), encoding="ascii")
    for case, links in data.items():
        edges = p / f"{case}.tsv"
        edges.write_text("from\tto\ttag\n" + "".join(f"{u}\t{v}\tE{i}\n"
                         for i, (u, v) in enumerate(links.split())), encoding="ascii")
        mode = "construct" if case == "construct" else "directed"
        extra = ["--vertices", nodes, "--distance", "2"] if case == "explicit" else []
        subprocess.run([a.java, "-jar", a.jar, "influential", mode, "--edges", edges,
                        "--out", p / case, *extra, "--no-config", "--no-log"], cwd=p, check=True)
    (p / "compare.R").write_text(REFERENCE, encoding="ascii")
    env = os.environ.copy()
    if a.r_lib:
        env["R_LIBS_USER"] = str(a.r_lib.resolve())
    subprocess.run([a.rscript, "--vanilla", "compare.R"], cwd=p, check=True, env=env)
    results = {}
    for case in data:
        for suffix, file in (("nodes", "vertices.tsv"), ("edges", "edges.tsv")):
            if rows(p / f"{case}.{suffix}") != rows(p / case / file):
                raise ValueError(f"{case} {suffix} disagrees with graph_from_data_frame")
        result = results[case] = {"graph_tables_equal": True, "edges": len(data[case].split())}
        if case == "construct":
            continue
        expected, actual = rows(p / f"{case}.scores"), rows(p / case / "centrality.tsv")
        if expected[0] != actual[0] or len(expected) < 2:
            raise ValueError(f"{case} score schema")
        finite, undefined, max_error = 0, 0, 0.
        for ref, row in zip(expected[1:], actual[1:], strict=True):
            if ref[0] != row[0]:
                raise ValueError(f"{case} vertex order")
            for key, x, y in zip(expected[0][1:], ref[1:], row[1:], strict=True):
                x, y = float(x), float(y)
                if math.isnan(x) and math.isnan(y):
                    undefined += 1
                elif math.isfinite(x) and math.isclose(x, y, rel_tol=1e-11, abs_tol=1e-11):
                    max_error = max(max_error, abs(x-y))
                    finite += 1
                else:
                    raise ValueError(f"{case} {ref[0]} {key} R={x}, Java={y}")
        result.update(finite=finite, matching_nan=undefined, max_abs_error=max_error)
    versions = (p / "versions").read_text().splitlines()
    with a.jar.open("rb") as stream:
        return {"jar_sha256": hashlib.file_digest(stream, "sha256").hexdigest(),
                "versions": dict(zip(("R", "influential", "igraph"), versions, strict=True)),
                "results": results, "data": "synthetic directed graphs"}


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--java", required=True)
    parser.add_argument("--jar", required=True, type=Path)
    parser.add_argument("--rscript", default="Rscript")
    parser.add_argument("--r-lib", type=Path)
    parser.add_argument("--out", required=True, type=Path)
    args = parser.parse_args()
    args.jar = args.jar.resolve(strict=True)
    with tempfile.TemporaryDirectory(prefix="influential-") as scratch:
        receipt = verify(args, Path(scratch))
    with args.out.open("x", encoding="utf-8", newline="\n") as stream:
        json.dump(receipt, stream, sort_keys=True, indent=2, allow_nan=False)
        stream.write("\n")
