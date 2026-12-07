#!/usr/bin/env Rscript
# Compare Java's public prepare-covariates operation with the actual release functions.
args <- commandArgs(trailingOnly=TRUE)
if (length(args) != 5L) stop("Usage: native_compare.R JAR RLIB HUMAN_CTD.rds NEW_WORK NEW_RESULT.json")
jar <- normalizePath(args[1])
.libPaths(c(normalizePath(args[2]), .libPaths()))
ctd_file <- normalizePath(args[3])
if (dir.exists(args[4]) || file.exists(args[5])) stop("Use fresh verification paths")
dir.create(args[4], recursive=TRUE)
work <- normalizePath(args[4])
suppressPackageStartupMessages(library(Matrix))
stopifnot(as.character(packageVersion("MAGMA.Celltyping")) == "2.0.15",
          as.character(packageVersion("EWCE")) == "1.16.0")
original <- function(name) getFromNamespace(name, "MAGMA.Celltyping")
ctd <- readRDS(ctd_file)
map <- MAGMA.Celltyping::hgnc2entrez_orthogene
map_path <- file.path(work,"gene-map.tsv")
write.table(map, map_path, sep="\t", row.names=FALSE, quote=FALSE)
sha <- function(file) unname(strsplit(system2("sha256sum", shQuote(file), stdout=TRUE)," ",fixed=TRUE)[[1]][1])
write_matrix <- function(m, path) {
    # Seventeen significant digits round-trip each original binary64 specificity value.
    m <- as.matrix(m)
    formatted <- matrix(sprintf("%.17g", as.numeric(m)), nrow=nrow(m), dimnames=dimnames(m))
    write.table(data.frame(hgnc_symbol=rownames(m), formatted, check.names=FALSE), path,
                sep="\t", quote=FALSE, row.names=FALSE, col.names=TRUE)
}
run_case <- function(name, input_ctd, use_saved=FALSE) {
    case <- file.path(work,name)
    dir.create(case)
    if (!use_saved) input_ctd[[1]]$specificity_quantiles <- NULL
    prepared <- original("prepare_quantile_groups")(input_ctd, standardise=FALSE, numberOfBins=40, verbose=FALSE)
    original_linear <- original("create_gene_covar_file")("unused",prepared,1,"human",verbose=FALSE)
    original_sets <- original("create_top10percent_genesets_file")("unused",prepared,1,"human",verbose=FALSE)
    out <- file.path(case,"java")
    if (use_saved) {
        q <- file.path(case,"quantiles.tsv"); d <- file.path(case,"deciles.tsv")
        write_matrix(prepared[[1]]$specificity_quantiles,q)
        write_matrix(prepared[[1]]$specificity_deciles,d)
        flags <- c("--quantiles",q,"--deciles",d)
    } else {
        m <- file.path(case,"specificity.tsv")
        write_matrix(input_ctd[[1]]$specificity,m)
        flags <- c("--specificity",m)
    }
    params <- c("-jar",jar,"magma-celltyping","prepare-covariates",flags,"--gene-map",map_path,"--out",out)
    code <- system2("java", shQuote(params), stdout=file.path(case,"stdout"),stderr=file.path(case,"stderr"))
    if (code != 0) stop("Native command failed: ", name, ". Inspect ", file.path(case,"stderr"))
    products <- c(linear=file.path(out,"gene-covariates.tsv"),sets=file.path(out,"top-decile.sets"))
    refs <- c(linear=original_linear,sets=original_sets)
    scores <- lapply(names(products), function(key) {
        p <- products[[key]]; ref <- refs[[key]]
        if (!identical(readLines(p),readLines(ref))) stop("Inconsistent ", key, " in ", name)
        actual <- sha(p); expected <- sha(ref)
        if (actual != expected) stop("Text lines match but bytes differ: ", key, " in ", name)
        list(sha256=actual, bytes=unname(file.info(p)$size), records=length(readLines(p))-as.integer(key=="linear"))
    })
    names(scores) <- names(products)
    scores$input_genes <- nrow(input_ctd[[1]]$specificity)
    scores$input_cell_types <- ncol(input_ctd[[1]]$specificity)
    scores$set_memberships <- sum(lengths(strsplit(readLines(original_sets)," ",fixed=TRUE))-1L)
    scores
}
test <- ctd
mat <- as.matrix(test[[1]]$specificity[seq_len(160),seq_len(4)])
mat[,1] <- rep(c(0,0,1,1,1,2,2,3), length.out=nrow(mat))
mat[,2] <- 0; mat[,3] <- 0.125
colnames(mat) <- c("Tied-X","tied-x","Tied X","Full")
test[[1]]$specificity <- mat
report <- list(status="PASS", package="MAGMA.Celltyping 2.0.15", EWCE="1.16.0", jar_sha256=sha(jar),
               input_ctd_sha256=sha(ctd_file), gene_map_sha256=sha(map_path), gene_map_rows=nrow(map),
               cases=list(AIBS_saved=run_case("aibs-saved",ctd,TRUE),
                          AIBS_raw=run_case("aibs-raw",ctd),
                          tied_sparse_constant=run_case("sparse-control",test)))
jsonlite::write_json(report,args[5],pretty=TRUE,auto_unbox=TRUE,digits=17)
