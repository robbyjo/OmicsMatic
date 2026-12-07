# Recompute the P035 covariate/marker files with the historical packages.
args <- commandArgs(trailingOnly=TRUE)
if (length(args) != 4L) stop("Supply RLIB specificity.tsv Java_output new_receipt.json")
.libPaths(c(normalizePath(args[1]),.libPaths()))
stopifnot(as.character(packageVersion("MAGMA.Celltyping"))=="2.0.15",as.character(packageVersion("EWCE"))=="1.16.0")
raw <- read.delim(args[2], check.names=FALSE, row.names=1)
ctd <- list(list(specificity=as.matrix(raw)))
original <- function(name) getFromNamespace(name,"MAGMA.Celltyping")
q <- original("prepare_quantile_groups")(ctd,standardise=FALSE,numberOfBins=40,verbose=FALSE)
linear <- original("create_gene_covar_file")("unused",q,1,"human",verbose=FALSE)
sets <- original("create_top10percent_genesets_file")("unused",q,1,"human",verbose=FALSE)
sha <- function(p) unname(strsplit(system2("sha256sum",shQuote(p),stdout=TRUE)," ",fixed=TRUE)[[1]][1])
expected <- c(sha(linear),sha(sets))
java <- c(sha(file.path(args[3],"gene-covariates.tsv")),sha(file.path(args[3],"top-decile.sets")))
stopifnot(identical(expected,java))
jsonlite::write_json(list(status="PASS",gene_and_cell_dimensions=dim(raw),gene_covariates_sha256=java[1],
                         set_sha256=java[2],source_package="MAGMA.Celltyping 2.0.15",ewce="1.16.0"),
                     args[4],auto_unbox=TRUE,pretty=TRUE)
