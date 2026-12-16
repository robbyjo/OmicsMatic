#!/usr/bin/env python3
"""Compare native EMMAX kinship against the unmodified beta-07Mar2010 on public barley and controls."""
import argparse
import hashlib
import json
import math
import shutil
import subprocess
from pathlib import Path

ORIGINAL_SHA = "52b62135a0a1662fbda36d0a29bc38da4188f9a312404745260eae4f86b7b96f"
BARLEY_SHA = "7f66212f2941ab28a433d7d72a7485bdc9ecbb51ac5a39b0db18db181b43a608"
BARLEY_URL = ("https://raw.githubusercontent.com/cran/agridat/"
              "522df4238c4cb7ba731c20fddccc99bf8fd04e03/data/steptoe.morex.geno.rda")
BARLEY_R = """
args <- commandArgs(trailingOnly=TRUE)
load(args[1])
x <- steptoe.morex.geno
stopifnot(inherits(x, "dh"), identical(names(x$geno), as.character(1:7)))
ids <- as.character(x$pheno$gen)
stopifnot(length(ids) == 150L, !anyDuplicated(ids))
writeLines(paste("SxM", ids, 0L, 0L, 0L, -9L), paste0(args[2], ".tfam"))
out <- file(paste0(args[2], ".tped"), "wt")
for (chr in names(x$geno)) {
    markers <- x$geno[[chr]]
    stopifnot(nrow(markers$data) == length(ids), identical(colnames(markers$data), names(markers$map)))
    for (j in seq_len(ncol(markers$data))) {
        v <- markers$data[,j]
        stopifnot(all(is.na(v) | v %in% 1:2))
        pairs <- ifelse(is.na(v), "0 0", ifelse(v == 1L, "1 1", "2 2"))
        # Genetic positions from the deposited map. No physical coordinates are provided.
        writeLines(paste(c(chr, colnames(markers$data)[j], markers$map[j], 0L, pairs), collapse=" "), out)
    }
}
close(out)
"""
MIXED = """1 m1 0 10 1 1 1 2 2 2 0 0
2 m2 0 11 2 2 1 1 1 1 2 2
1 mono 0 12 1 1 1 1 0 0 1 1
3 m3 0 13 1 1 0 0 2 1 1 1
X mX 0 1 2 2 1 1 2 2 2 2
"""
FAMILIES = "fam b 0 0 0 -9\nfam a 0 0 0 -9\nother a 0 0 0 -9\nother c 0 0 0 -9\n"


def sha(path):
    h = hashlib.sha256()
    with path.open("rb") as source:
        for block in iter(lambda: source.read(1024 * 1024), b""):
            h.update(block)
    return h.hexdigest()


def run(args):
    proc = subprocess.run([str(x) for x in args], capture_output=True, text=True)
    if proc.returncode:
        raise RuntimeError(f"{args[0]} exited {proc.returncode}: {proc.stdout[-1500:]} {proc.stderr[-1500:]}")


def matrix(path, n):
    rows = [[float(x) for x in row.split()] for row in path.read_text().splitlines()]
    assert len(rows) == n and all(len(row) == n for row in rows)
    return rows


def compare(a, b, n):
    stock, native = matrix(a,n), matrix(b,n)
    errors = []
    undefined = 0
    for i in range(n):
        for j in range(n):
            expected, value = stock[i][j], native[i][j]
            if math.isnan(expected):
                assert math.isnan(value), (a.name,i,j,expected,value)
                undefined += 1
            else:
                assert math.isfinite(value), (a.name,i,j,expected,value)
                errors.append(abs(value-expected))
    maximum = max(errors, default=0)
    assert maximum <= 1.00001e-10, (a.name,maximum)
    return {"matrix_cells": n*n, "matching_undefined_cells": undefined,
            "identical_displayed_numeric_cells": sum(e == 0 for e in errors),
            "max_absolute_difference_at_10_decimals": maximum, "table_bytes_identical": a.read_bytes() == b.read_bytes(),
            "original_sha256": sha(a), "native_sha256": sha(b)}


def qualify(args, name, prefix):
    pedigree = prefix.with_suffix(".tfam")
    tped = prefix.with_suffix(".tped")
    samples = [line.split()[:2] for line in pedigree.read_text().splitlines()]
    markers = [line.split() for line in tped.read_text().splitlines()]
    calls = [row[j:j+2] for row in markers for j in range(4,len(row),2)]
    cases = []
    for method, missing, chroms in [(m,h,c) for m in ("bn","ibs") for h in ("mean","pairwise")
                                    for c in (("autosomal","all") if name == "mixed" else ("autosomal",))]:
        case = f"{name}-{method}-{missing}-{chroms}"
        stage = args.work / case
        stage.mkdir()
        p = stage / "input"
        shutil.copyfile(pedigree,p.with_suffix(".tfam"))
        shutil.copyfile(tped,p.with_suffix(".tped"))
        flags = (["-s"] if method == "ibs" else []) + (["-h"] if missing == "pairwise" else [])
        if chroms == "all":
            flags.append("-x")
        run([args.original,*flags,"-d","10",p])
        run([args.java,"-jar",args.jar,"emmax","kinship","--tped",tped,"--tfam",pedigree,"--method",method,
             "--missing",missing,"--chromosomes",chroms,"--out",stage/"native","--no-config","--no-log"])
        tag = ("h" if missing == "pairwise" else "") + method.upper()
        ids = (stage/"native"/"samples.tsv").read_text().splitlines()
        assert ids == ["FID\tIID"] + ["\t".join(row) for row in samples]
        cases.append({"method":method,"missing":missing,"chromosomes":chroms,"original_flags":flags,
                      **compare(stage/f"input.{tag}.kinf",stage/"native"/"kinship.tsv",len(samples))})
    return {"dataset":name, "samples":len(samples), "markers":len(markers), "diploid_calls":len(calls),
            "missing_calls":calls.count(["0","0"]), "tped_sha256":sha(tped), "tfam_sha256":sha(pedigree),
            "sample_order_verified":True,"comparisons":cases}


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    for flag in ("jar","original","barley-rda","work","out"):
        parser.add_argument("--"+flag,type=Path,required=True)
    parser.add_argument("--extra-prefix",type=Path,help="optional independent 32-sample original-adapter fixture")
    parser.add_argument("--java",default="java")
    parser.add_argument("--rscript",default="Rscript")
    args = parser.parse_args()
    assert sha(args.original) == ORIGINAL_SHA and sha(args.barley_rda) == BARLEY_SHA
    if args.out.exists():
        raise FileExistsError(args.out)
    args.work.mkdir(parents=True,exist_ok=False)
    barley = args.work/"barley"
    run([args.rscript,"--vanilla","-e",BARLEY_R,args.barley_rda,barley])
    mixed, undefined = args.work/"mixed", args.work/"all-missing"
    for prefix, rows in [(mixed,MIXED),(undefined,MIXED+"1 allNA 0 23 0 0 0 0 0 0 0 0\n")]:
        prefix.with_suffix(".tfam").write_text(FAMILIES)
        prefix.with_suffix(".tped").write_text(rows)
    inputs = [("mixed",mixed),("all-missing",undefined),("steptoe-morex-barley",barley)]
    if args.extra_prefix:
        inputs.append(("original-adapter-control",args.extra_prefix))
    results = [qualify(args,name,prefix) for name,prefix in inputs]
    record = {"scope":"Deterministic beta-07Mar2010 kinship. Independent public barley benchmark, separate from P101.",
              "upstream":"https://csg.sph.umich.edu/kang/emmax/download/index",
              "original_executable_sha256":ORIGINAL_SHA, "packaged_jar_sha256":sha(args.jar),
              "emmax_kin_c_sha256":"7dbef8289683dc0db496432c6bf49892cd3e75de69c4d495191cf85a4c12b41e",
              "verifier_sha256":sha(Path(__file__)),
              "barley":{"reference":BARLEY_URL,"rda_sha256":BARLEY_SHA,
                        "dataset_documentation":"https://kwstat.github.io/agridat/reference/steptoe.morex.pheno.html",
                        "study_doi":"10.1007/BF01184929","package":"agridat 1.27",
                        "coding":"Steptoe/Morex doubled-haploid A and B as 1/1 and 2/2, missing as 0/0; all source rows and map/chromosome order."},
              "comparison":"Numeric values at original 10 decimal places; compare NaN by location and verify every FID/IID in order.",
              "data":results,"comparison_count":sum(len(d["comparisons"]) for d in results),
              "matrix_cells_compared":sum(c["matrix_cells"] for d in results for c in d["comparisons"])}
    args.out.write_text(json.dumps(record,indent=2,allow_nan=False)+"\n")
    print(record["comparison_count"],"matrices;",record["matrix_cells_compared"],"sample-by-sample cells")


if __name__ == "__main__":
    main()
