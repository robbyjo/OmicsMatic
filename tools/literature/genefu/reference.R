#!/usr/bin/env Rscript
# SPDX-License-Identifier: GPL-3.0-or-later
# Keep the directory private. The VDXS example includes expression measurements.
args <- commandArgs(trailingOnly=TRUE)
if (length(args) != 2L) stop("Usage: Rscript --vanilla reference.R GENEFU_TAR_GZ NEW_DIR")
archive <- normalizePath(args[1L], mustWork=TRUE)
out <- args[2L]
digests <- c("2.42.0" = "b3f2ab629b4520d19e5640a94e7663b1", "2.46.0" = "cecf3bc36479da2d6a785bec8b945e4c")
release <- names(digests)[match(unname(tools::md5sum(archive)), digests)]
if (is.na(release)) stop("Use an original Bioconductor genefu 2.42.0 or 2.46.0 source archive")
if (file.exists(out)) stop("Choose a new output directory")

# Load only the original PAM50 function closure, model and example. Extract
# under the session's temporary directory so that installed packages are untouched.
scripts <- paste0("genefu/R/", c("geneid.map", "rescale", "intrinsic.cluster.predict", "molecular.subtyping"), ".R")
dataFiles <- c("genefu/data/pam50.robust.rda", "genefu/data/vdxs.rda")
csv <- "genefu/inst/extdata/pam50_model.csv"
members <- c(scripts, dataFiles, csv)
scratch <- tempfile("genefu-")
stopifnot(dir.create(scratch))
utils::untar(archive, files=members, exdir=scratch, tar="internal")
stopifnot(all(file.exists(file.path(scratch, members))))
upstream <- new.env(parent=globalenv())
for (s in scripts) sys.source(file.path(scratch,s), envir=upstream)
for (f in dataFiles) load(file.path(scratch,f), envir=upstream)

# The CSV describes unscaled inference. Its centroid ranks and annotation,
# but not that scaling choice, are applicable to the robust Spearman model.
model <- upstream$pam50.robust
classes <- c("Basal", "Her2", "LumA", "LumB", "Normal")
probes <- rownames(model$centroids)
stopifnot(identical(colnames(model$centroids), classes), length(probes) == 50L,
          model$method.cor == "spearman", model$std == "robust", model$rescale.q == 0.05)
csvPath <- file.path(scratch,csv)
annotation <- read.csv(csvPath, comment.char="#", stringsAsFactors=FALSE)
stopifnot(identical(names(annotation), names(model$centroids.map)),
          identical(annotation$probe, probes))
for (field in names(annotation))
    stopifnot(identical(as.character(annotation[[field]]), as.character(model$centroids.map[[field]])))
lines <- readLines(csvPath)
for (cl in classes) {
    prefix <- paste0("# centroid.",cl,":")
    line <- lines[startsWith(lines, prefix)]
    stopifnot(length(line) == 1L)
    centroid <- scan(text=substring(line, nchar(prefix)+1L), quiet=TRUE)
    stopifnot(identical(rank(centroid), unname(rank(model$centroids[,cl]))))
}

# Format before cbind to avoid R's shorter character representation of doubles.
numericText <- function(m) {
    x <- as.numeric(m)
    s <- sprintf("%.17g", x)
    s[is.na(x) & !is.nan(x)] <- "NA"
    s[is.nan(x)] <- "NaN"
    s[x == Inf & !is.na(x)] <- "Inf"
    s[x == -Inf & !is.na(x)] <- "-Inf"
    matrix(s, nrow=nrow(m), dimnames=dimnames(m))
}

writeTSV <- function(x, path) {
    write.table(x, file=path, sep="\t", row.names=FALSE, col.names=TRUE, quote=FALSE,
                na="NA", fileEncoding="UTF-8")
}

writeFeatures <- function(m, path) {
    writeTSV(cbind(feature=colnames(m), t(numericText(m))), path)
}

block <- function(prefix, m) {
    part <- numericText(m[,classes,drop=FALSE])
    colnames(part) <- paste0(prefix, "_", classes)
    part
}

stopifnot(dir.create(out, recursive=TRUE))
cat("Verified CSV ranks and annotations against pam50.robust in genefu",release,"\n")
run <- function(name, expr, ids=NULL) {
    stopifnot(is.matrix(expr), !is.null(colnames(expr)), !anyDuplicated(colnames(expr)))
    rownames(expr) <- sprintf("S%03d", seq_len(nrow(expr)))
    mapped <- !is.null(ids)
    if (!mapped) ids <- annotation$EntrezGene.ID[match(colnames(expr), probes)]
    stopifnot(length(ids) == ncol(expr))
    annot <- data.frame(probe=colnames(expr), EntrezGene.ID=as.character(ids),
                        row.names=colnames(expr), stringsAsFactors=FALSE)
    fit <- upstream$molecular.subtyping(sbt.model="pam50", data=expr, annot=annot, do.mapping=mapped)
    checked <- upstream$intrinsic.cluster.predict(sbt.model=model, data=expr, annot=annot, do.mapping=mapped)
    calls <- as.character(fit$subtype)
    selected <- checked$centroids.map[,c("probe", "probe.centroids"),drop=FALSE]
    stopifnot(identical(calls, as.character(checked$subtype)),
              identical(fit$subtype.proba, checked$subtype.proba),
              identical(rownames(fit$subtype.proba), rownames(expr)),
              identical(rownames(checked$profiles), rownames(expr)),
              identical(colnames(checked$profiles), unname(selected[,1L])))
    target <- file.path(out,name)
    stopifnot(dir.create(target))
    writeFeatures(expr, file.path(target,"expression.tsv"))
    if (mapped) writeTSV(annot, file.path(target,"mapping.tsv"))
    expected <- cbind(sample=rownames(expr), raw_subtype=calls,
                      block("cor",checked$cor), block("prob",fit$subtype.proba),
                      block("crisp",fit$subtype.crisp))
    writeTSV(expected, file.path(target,"expected.tsv"))
    writeFeatures(checked$profiles, file.path(target,"expected-profiles.tsv"))
    writeTSV(selected, file.path(target,"expected-mapping.tsv"))
    cat(name, "samples", nrow(expr), "selected", nrow(selected),
        "undefined probabilities", sum(!is.finite(fit$subtype.proba)), "\n")
    invisible(checked)
}

# Replace sample names before prediction. Exclude clinical metadata from all files.
vdx <- upstream$data.vdxs
map <- upstream$annot.vdxs
stopifnot(identical(as.character(map[,"probe"]), colnames(vdx)))
v <- run("vdxs", vdx, map[,"EntrezGene.ID"])
stopifnot(nrow(v$centroids.map)==32L,
          identical(as.integer(table(factor(v$subtype, levels=classes))), c(50L,22L,55L,19L,4L)))

set.seed(1042)
full <- matrix(rnorm(50L*31L), ncol=50L, dimnames=list(NULL,probes))
run("direct50", full)
sub <- full[, c(43,6,16,49,8,1,27,26,20,11,40)]
sub[c(1,4),2] <- NA_real_
run("subset", cbind(sub, unrelated=seq_len(nrow(sub))))

# Different dispersion, an exact duplicate-score tie, a missingness penalty,
# a fully absent probe and a probe without a gene annotation.
dup <- cbind(full[,1:12], full[,1]*2, full[,2], full[,3]*1.1, NA_real_, full[,4])
dup[1:10,15] <- NA_real_
colnames(dup) <- paste0("probe",seq_len(ncol(dup)))
chosen <- run("duplicates", dup, annotation$EntrezGene.ID[c(1:12,1,2,3,4,NA_integer_)])
stopifnot(identical(unname(chosen$centroids.map[1:3,1]), c("probe13","probe2","probe3")))

# Permuting a common four-value distribution keeps all probe scales equal.
permutation <- function(columns, first) {
    m <- outer(0:3, first-1, function(x,y) (x+y) %% 4 + 1)
    colnames(m) <- probes[columns]
    m
}
tie <- run("ties", permutation(1:4, c(1,3,4,2)))
negative <- run("nonpositive", permutation(c(1,2,22,33), c(2,3,4,1)))
zero <- run("zero", permutation(c(1,2,5,8), c(2,1,3,4)))
stopifnot(tie$subtype[1]=="Her2", tie$cor[1,"Her2"] == tie$cor[1,"LumA"],
          all(negative$cor[1,] < 0), all(is.nan(negative$subtype.proba[1,])),
          all(zero$cor[1,] == 0))

low <- run("low-overlap", full[1:10,1:3])
constant <- run("constant", full[1:10,1:6]*0+2)
stopifnot(all(is.na(low$cor)), all(low$subtype=="Basal"), all(is.nan(constant$profiles)))
missing <- full[1:20,1:10]
missing[3:20,] <- NA_real_
boundary <- run("boundary", missing)
missing[2,1] <- NA_real_
excess <- run("too-missing", missing)
stopifnot(all(!is.na(boundary$subtype)), all(is.na(excess$subtype)), all(is.na(excess$profiles)))

# At 48 rows one observation in either tail lies beyond the 2.5% quantiles.
# Equal quantiles then lead to signed infinities and NaNs in the R profiles.
outlier <- matrix(0, nrow=48, ncol=8, dimnames=list(NULL,probes[1:8]))
outlier[1,] <- rep(c(1,-1), 4)
outlier[2,] <- -outlier[1,]
extreme <- run("infinite", outlier)
stopifnot(sum(is.infinite(extreme$profiles)) == 16L, all(is.nan(extreme$profiles[3:48,])))
