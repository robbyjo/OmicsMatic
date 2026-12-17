"""Direct comparison with recount and the prepared-expression branch of R015, using synthetic data."""
import argparse
import csv
import hashlib
import json
import math
import os
from pathlib import Path
import shutil
import subprocess

FILES = {
    "getRPKM.R": "43921b67a1e2cb3052f6e4536835f7288138e7706ddd2bbcb63fc6834e49b972",
    "getTPM.R": "b69837d3cc8399f7e160dae70ab1d11195aea4053b9f8b1d780911dc984c614f",
    "read_counts.R": "34104c0b3c8b7deeff1746e8fa9abd57f352ac7c858cd87c3099614a217b9327",
    "scale_counts.R": "1cdd210f0451f12e38dea5b06107b4e6165d242883b758af2e95b1db7f62abe4",
    "step.R": "8098b843759fdd3eb731cf9efe2d53bb5b026107eab13d1f5eeff0013a3ac2f0",
}
R = r"""options(digits=17)
suppressPackageStartupMessages(library(SummarizedExperiment))
src <- commandArgs(TRUE)[1]
for(f in c("read_counts.R","scale_counts.R","getRPKM.R","getTPM.R")) source(file.path(src,f))
counts <- as.matrix(read.delim("counts.tsv",row.names=1,check.names=FALSE))
genes <- read.delim("genes.tsv",row.names=1,check.names=FALSE)[rownames(counts),]
samples <- read.delim("samples.tsv",row.names=1,check.names=FALSE)[colnames(counts),]
rr <- GRanges(rep("chr1",nrow(counts)), IRanges(seq_len(nrow(counts)),width=genes$Length))
mcols(rr) <- DataFrame(genes)
names(rr) <- rownames(counts)
obj <- SummarizedExperiment(assays=list(counts=counts),rowRanges=rr,colData=samples)
emit <- function(id,name,x) write.table(x, paste0(id,"-",name,".tsv"),quote=FALSE,sep="\t",col.names=NA)
for (id in c("processed","numMapped","reads","reads_rx","auc","mapped","custom")) {
  r <- switch(id, reads=read_counts(obj), reads_rx=read_counts(obj,round=TRUE),
              auc=scale_counts(obj),mapped=scale_counts(obj,by="mapped_reads"),
              custom=scale_counts(obj,by="mapped_reads",L=86,targetSize=2e7,round=FALSE),obj)
  by <- if(id=="numMapped") "numMapped" else NULL
  emit(id,"counts",assay(r))
  emit(id,"rpkm",getRPKM(r,"Length",by))
  emit(id,"tpm",getTPM(r,"Length",by))
}
# Parse the pinned author source. Evaluate only the prepared-assay calculation blocks.
# Resolve the single namespaced call against the exact R function sourced above.
e <- parse(file.path(src,"step.R"))
block <- e[[26]][[3]][[3]][[2]][[2]]
stopifnot(identical(block[[2]][[3]][[1]],quote(recount::getRPKM)))
block[[2]][[3]][[1]] <- quote(getRPKM)
. <- obj
eval(block[[2]])
eval(block[[3]])
rse <- .
sdout <- 3
for (i in 2:6) eval(e[[33]][[3]][[3]][[i]])
emit("paper","dist",cbind(mean=rowMeans(IAC),z=as.numeric(scaled.IAC),keep=as.integer(!samp.outlier)))
. <- rse[,!as.vector(samp.outlier)]
filter <- e[[39]][[3]][[3]][[2]]
stopifnot(identical(filter[[length(filter)]][[1]], quote(return)))
suppressMessages(eval(as.call(as.list(filter)[-length(filter)])))
z <- rep(NA_real_,nrow(expMat))
z[gene_filter0 & gene_filter1] <- as.vector(scale(median.gene.exprs_filtered))
emit("paper","stats",cbind(median=matrixStats::rowMedians(expMat),zeros=rowSums(expMat==0),
                      pass=as.numeric(gene_filter0 & gene_filter1),z=z,keep=as.numeric(rownames(expMat)%in%rownames(rse_merged2))))
.x <- rse_merged2
eval(e[[40]][[3]][[3]][[2]])
for (n in c("RPKM","TPM")) emit("paper",tolower(n),assays(.x)[[n]])
writeLines(c(paste("SummarizedExperiment",packageVersion("SummarizedExperiment")),
             paste("limma",packageVersion("limma")),paste("matrixStats",packageVersion("matrixStats"))),"environment.txt")
"""


def check(ok, msg):
    if not ok:
        raise ValueError(msg)


def digest(path):
    with path.open("rb") as stream:
        return hashlib.file_digest(stream, "sha256").hexdigest()


def write(path, header, rows):
    with path.open("x", encoding="utf8", newline="") as stream:
        writer = csv.writer(stream, delimiter="\t")
        writer.writerow(header)
        writer.writerows(rows)


def read(path):
    with path.open(encoding="utf8", newline="") as stream:
        return list(csv.reader(stream, delimiter="\t"))


def fixture(base):
    # Include one sample outlier, one median outlier, a mitochondrial row,
    # genes near the expression cutoffs and a repeated GENCODE membership.
    samples = ["S" + str(i) for i in range(21)]
    ids = ["g%d|ENSG%d|control" % (i, i) for i in range(96)]
    write(base/"samples.tsv", ["sample","numMapped","auc","mapped_read_count","paired_end","avg_read_length"],
          [[samples[i], 100000000, 54000000+65000*i, 700000+i*3000, i%2 == 0, 91+i] for i in reversed(range(21))])
    write(base/"genes.tsv", ["gene","Length","gencodeID","Symbol"],
          [[ids[i], 1000 if i<8 else 1000+5*i, "ENSG%d" % (8 if i==5 else i),
            "MT-X" if i==3 else "SYM%d" % i] for i in reversed(range(96))])
    rows = []
    for g, key in enumerate(ids):
        row = [key]
        for i in range(21):
            n = 50+(g*71+i*3+g*i)%101
            if g == 0:
                n = 0 if i < 4 else 10
            if g == 1:
                n = 0 if i < 5 else 10
            if g == 2:
                n = 9
            if g == 4:
                n = 125000
            if g == 5:
                n = 0
            if i == 20:
                n *= 1000
            row.append(n)
        rows.append(row)
    write(base/"counts.tsv", ["gene",*samples], rows)


def original(base, src, rscript):
    for f, expected in FILES.items():
        check(digest(src/f)==expected, f)
    (base/"compare.R").write_text(R, encoding="utf8")
    env = dict(os.environ)
    if (src/"rlib").is_dir():
        env["R_LIBS_USER"] = str(src/"rlib")
    subprocess.run([rscript, "--vanilla", "compare.R", src], check=True, cwd=base, env=env, timeout=240)


def compare(out, file, ref, columns=None, transform=float):
    got, expected = read(out/file), read(out.parent/ref)
    check(len(got) == len(expected), (file, len(got), len(expected)))
    if columns is None:
        check(got[0][1:] == expected[0][1:], file)
    else:
        check(got[0][1:] == columns, file)
    total = 0
    for obs, exp in zip(got[1:], expected[1:]):
        check(obs[0] == exp[0] and len(obs) == len(exp), (file, obs[0], exp[0]))
        for raw, target in zip(obs[1:], exp[1:]):
            total += 1
            if target == "NA":
                check(raw == "NA", (file, raw, target))
            elif raw in ("true", "false"):
                check(int(target) == int(raw=="true"), (file, raw, target))
            else:
                check(math.isclose(float(raw), transform(float(target)), rel_tol=2e-11, abs_tol=1e-11),
                      (file, obs[0], raw, target))
    return total


def main():
    ap = argparse.ArgumentParser()
    for key in ["source","java","jar","work","receipt"]:
        ap.add_argument("--"+key, type=Path, required=True)
    ap.add_argument("--rscript", default=shutil.which("Rscript") or "C:/Program Files/R/R-4.6.1/bin/Rscript.exe")
    opt = ap.parse_args()
    base = opt.work.resolve()
    base.mkdir()
    jar = opt.jar.resolve()
    fixture(base)
    original(base, opt.source.resolve(), opt.rscript)
    codes = {}

    def run(name, mode, *args, expected=0, counts="counts.tsv"):
        out = base/name
        p = subprocess.run([opt.java.resolve(), "-jar", jar, "recount", mode, "--counts", counts,
                            "--genes", "genes.tsv", "--samples", "samples.tsv", "--out", out,
                            "--no-log", "--no-config", *args], cwd=base, capture_output=True, timeout=110)
        check(p.returncode == expected, (name, p.stderr[-380:]))
        check(json.loads((out/"analysis-status.json").read_bytes())["exit_code"] == expected, name)
        if expected:
            check(not list(out.glob("*.tsv")), "partial output")
            check(("FAIL2" if expected == 2 else "SKIP3") in (out/"WARNINGS.md").read_text(), name)
        codes[name] = expected
        return out

    checks = {}
    for id_, args in {
        "processed": [],
        "numMapped": ["--denominator", "numMapped"],
        "reads": ["--mode","reads"],
        "reads_rx": ["--mode","reads","--round","true"],
        "auc": ["--mode","auc"],
        "mapped": ["--mode","mapped"],
        "custom": ["--mode","mapped","--target-size","20000000","--read-length","86","--round","false"],
        "paper": [],
    }.items():
        out = run(id_, "cotwas" if id_=="paper" else "quantify", *args)
        n = 0
        for label in ["rpkm","tpm"]:
            src = id_+"-"+label+".tsv"
            n += compare(out, label+".tsv", src)
            n += compare(out, "log2-"+label+".tsv", src, transform=lambda x: math.log2(x+1))
        if id_ != "paper":
            n += compare(out, "counts.tsv", id_+"-counts.tsv")
        else:
            n += compare(out,"samples.tsv","paper-dist.tsv",["mean_distance","z","keep"])
            n += compare(out,"genes.tsv","paper-stats.tsv",["median_rpkm","zeros","expression_pass","median_z","keep"])
        checks[id_] = n
    selected = read(base/"paper"/"tpm.tsv")
    check(len(selected[0])==21 and "S20" not in selected[0], "sample removal")
    kept = {r[0].split("|")[0] for r in selected[1:]}
    check({"g0","g5"}.issubset(kept) and not kept.intersection({"g1","g2","g3","g4"}), "gene decisions")
    check("GENCODE" in (base/"paper"/"WARNINGS.md").read_text(), "membership warning")
    run("missing","quantify",expected=3,counts="absent.tsv")
    run("invalid","quantify","--mode","bad",expected=2)
    receipt = dict(jar_sha256=digest(jar), upstream_sha256=FILES, synthetic_genes=96, synthetic_samples=21,
                   environment=(base/"environment.txt").read_text().splitlines(), retained_samples=len(selected[0])-1,
                   retained_genes=len(kept), checked_fields=checks, total_fields=sum(checks.values()), exit_checks=codes)
    with opt.receipt.open("x", encoding="utf8") as f:
        json.dump(receipt,f,indent=2)
        f.write("\n")


if __name__=="__main__":
    main()
