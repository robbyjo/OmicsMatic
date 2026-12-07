# Verify the fresh installation, durable runtime, complete source tree and offline length/GC resource.
args <- commandArgs(TRUE)
if (length(args) != 3L) stop("Supply SCRATCH DURABLE_R_LIBRARY OUTPUT_JSON")
root <- normalizePath(args[[1]])
durable <- normalizePath(args[[2]])
scratch_lib <- file.path(root, "fresh-Rlib")
.libPaths(c(scratch_lib, durable, .libPaths()))
suppressPackageStartupMessages(library(EWCE))
desc <- packageDescription("EWCE")
stopifnot(desc$Version=="1.16.0", desc$git_last_commit=="fe732b5", desc$License=="GPL-3",
          normalizePath(find.package("EWCE")) == normalizePath(file.path(scratch_lib, "EWCE")))
sha <- function(p) {
    con <- file(p, "rb")
    on.exit(close(con))
    paste0(openssl::sha256(con), collapse="")
}
f <- list.files(file.path(root, "EWCE", "R"), full.names=TRUE)
source_hashes <- setNames(vapply(f, sha, character(1)), basename(f))
pkgs <- c("EWCE", "ewceData", "orthogene", "BiocParallel", "ExperimentHub", "data.table", "Matrix",
          "RNOmni", "SingleCellExperiment", "HGNChelper", "BiocFileCache")
versions <- setNames(vapply(pkgs, function(x) as.character(packageVersion(x)), character(1)), pkgs)
# Each registry can create an install timestamp or a fresh serialization; compare functions at the R-language level.
nsp <- asNamespace("EWCE")
fun_names <- Filter(function(x)is.function(get(x, envir=nsp, inherits=FALSE)), ls(nsp,all.names=TRUE))
fun_digest <- function(x) {
    f <- get(x,envir=nsp,inherits=FALSE)
    txt <- c(deparse(formals(f),width.cutoff=500L),deparse(body(f),width.cutoff=500L))
    paste0(openssl::sha256(charToRaw(paste(txt,collapse="\n"))),collapse="")
}
fresh <- setNames(vapply(fun_names,fun_digest,character(1)),fun_names)
unloadNamespace("EWCE")
.libPaths(c(durable, scratch_lib, .libPaths()))
nsp <- loadNamespace("EWCE")
stopifnot(normalizePath(find.package("EWCE")) == normalizePath(file.path(durable, "EWCE")))
current <- setNames(vapply(fun_names,fun_digest,character(1)),fun_names)
stopifnot(identical(fresh,current))
raw <- new.env()
n <- load(file.path(root,"reference","ensembl_transcript_lengths_GCcontent.rda"),envir=raw)
stopifnot(length(n)==1L)
hub <- ExperimentHub::ExperimentHub(localHub=TRUE)
annot <- hub[["EH5366"]]
stopifnot(identical(annot,raw[[n]]),nrow(annot)==217589L)
file_sha <- sha(file.path(root,"EWCE_1.16.0.tar.gz"))
stopifnot(file_sha=="bd2869452e42d1401c2a8e56ede3aa72eecfeeeb88a6c9832dae1232aa916b45")
receipt <- list(status="PASS",tested_version=desc$Version,license=desc$License,archive_sha256=file_sha,
                git_url=desc$git_url,branch=desc$git_branch,commit=desc$git_last_commit,
                date=desc$git_last_commit_date,fresh_install_successful=TRUE,
                installed_functions_compared=length(fresh),all_durable_and_fresh_R_function_digests_match=TRUE,
                R=R.version.string,platform=R.version$platform,operating_system=unname(Sys.info()["sysname"]),
                system_release=sessionInfo()$running,package_versions=as.list(versions),
                source_file_count=length(source_hashes),source_R_file_sha256=as.list(source_hashes),
                durable_R_library=durable,experimenthub_cache=Sys.getenv("EXPERIMENT_HUB_CACHE"),
                experimenthub_annotation=list(accession="EH5366",equality_to_downloaded_payload=TRUE,
                    transcript_rows=nrow(annot),fields=names(annot),original_lookup_verified_offline=TRUE))
jsonlite::write_json(receipt,args[[3]],auto_unbox=TRUE,pretty=TRUE)
