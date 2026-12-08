# Driver for the original MIT-licensed Numbat 1.4.2 package.
# Input files remain local. run_numbat owns all biological inference and figures.
cli <- commandArgs(trailingOnly=TRUE)
root <- normalizePath(cli[1])
getarg <- function(k) cli[match(k, cli)+1L]
out <- file.path(root, "original")
dir.create(out)
problems <- character()
warn <- function(msg) problems <<- unique(c(problems,msg))
save_diag <- function(s) writeLines(gsub("[\r\n\t]+"," ",s), file.path(root,"diagnostic.txt"))
if (!requireNamespace("numbat",quietly=TRUE) || as.character(utils::packageVersion("numbat")) != "1.4.2") {
    save_diag("Install numbat 1.4.2 and its R dependencies, then select that installation with --rscript and --r-library.")
    quit(status=3,save="no")
}
suppressPackageStartupMessages(library(numbat))
matrix_input <- function(path,kind) {
    if (grepl("\\.rds$",path,ignore.case=TRUE)) {
        x <- readRDS(path)
    } else {
        tab <- data.table::fread(path,check.names=FALSE,data.table=FALSE)
        if (ncol(tab)<2L || !all(vapply(tab[-1],is.numeric,logical(1)))) stop(kind," TSV needs a gene column followed by numeric columns.")
        x <- as.matrix(tab[-1]);rownames(x) <- as.character(tab[[1]])
    }
    if (!is.matrix(x) && !inherits(x,"Matrix") && !is.data.frame(x)) stop(kind," must be a gene-by-column numeric matrix.")
    if (is.data.frame(x)) x <- as.matrix(x)
    if (nrow(x)<1L || ncol(x)<1L || is.null(rownames(x)) || is.null(colnames(x)) ||
        anyNA(rownames(x)) || anyNA(colnames(x)) || any(!nzchar(rownames(x))) || any(!nzchar(colnames(x))) ||
        anyDuplicated(rownames(x)) || anyDuplicated(colnames(x))) stop(kind," needs unique, nonempty gene and column names.")
    v <- if (inherits(x,"sparseMatrix")) methods::as(x,"dgCMatrix")@x else as.vector(x)
    if (!is.numeric(v) || any(!is.finite(v)) || any(v<0)) stop(kind," values must be finite and nonnegative.")
    if (kind=="Counts" && any(v!=floor(v))) stop("Counts requires observed integer UMI counts. Provide the unnormalized gene-by-cell matrix.")
    if (kind=="Reference") x <- as.matrix(x)
    x
}
load_alleles <- function(path,count_cells) {
    x <- if (grepl("\\.rds$",path,ignore.case=TRUE)) as.data.frame(readRDS(path)) else data.table::fread(path,data.table=FALSE)
    keys <- c("cell","snp_id","CHROM","POS","cM","REF","ALT","AD","DP","GT")
    if (!all(keys %in% names(x))) stop("Missing phased allele columns: ",paste(setdiff(keys,names(x)),collapse=", "),".")
    if (nrow(x)==0L || anyNA(x$cell) || anyNA(x$snp_id) || any(!nzchar(as.character(x$cell))) || any(!nzchar(as.character(x$snp_id)))) stop("Provide nonempty cell and SNP identifiers in the phased count table.")
    for (k in c("POS","AD","DP")) if (!is.numeric(x[[k]]) || any(!is.finite(x[[k]])) || any(x[[k]]!=floor(x[[k]]))) stop(k," must contain finite integers.")
    if (any(x$POS<1) || any(x$AD<0) || any(x$DP<x$AD)) stop("Require POS >= 1 and 0 <= AD <= DP.")
    if (all(is.na(x$cM)) || !is.numeric(x$cM) || any(is.infinite(x$cM))) stop("Provide finite genetic map coordinates in cM. Individual missing positions may be NA.")
    phased <- x$GT %in% c("0|1","1|0")
    if (!any(phased & !is.na(x$cM))) stop("Supply at least one prephased heterozygous 0|1 or 1|0 SNP observation with a genetic map coordinate.")
    if (any(!phased)) warn(sprintf("%d observations have missing or nonheterozygous phase. Original get_allele_bulk selects 0|1 and 1|0 observations internally.",sum(!phased)))
    if (!length(intersect(count_cells,as.character(x$cell)))) stop("No allele cell IDs match the count matrix. Match the sample and barcode suffixes.")
    if (!all(as.character(x$cell) %in% count_cells) || !all(count_cells %in% x$cell)) warn("The allele and expression inputs have different barcode sets. Inspect coverage and the cells reported by the original model.")
    if (anyNA(x$cM)) warn(sprintf("%d allele observations have missing cM. Original Numbat received those missing values unchanged. Examine the genetic map and usable SNP coverage.",sum(is.na(x$cM))))
    x
}
check_posterior <- function(v,kind) {
    # The original sums exponentiated log-likelihood differences for clone
    # groups. Cancellation can put that sum a few parts per trillion above one.
    roundoff <- sqrt(.Machine$double.eps)
    if (any(is.infinite(v)) || any(v< -roundoff | v>1+roundoff,na.rm=TRUE) || all(is.na(v))) stop("Original posterior probabilities cannot be used.")
    excess <- pmax(-v,v-1,0)
    if (any(excess>0,na.rm=TRUE)) warn(sprintf("%d original %s posterior values fall just outside [0,1] within floating-point roundoff (maximum excursion %.5g). The tables retain the original values. Inspect them before using a strict probability threshold.",sum(excess>0,na.rm=TRUE),kind,max(excess,na.rm=TRUE)))
    if (anyNA(v)) warn("The original posterior table contains missing values. See coverage and allele counts for the affected cells and segments.")
}
run <- function() {
    counts <- matrix_input(getarg("--counts"),"Counts")
    ref <- matrix_input(getarg("--reference"),"Reference")
    if (!length(intersect(rownames(counts),rownames(ref)))) stop("Count and reference gene names do not overlap. Supply the matching genome annotation.")
    x <- load_alleles(getarg("--alleles"),colnames(counts))
    set.seed(as.integer(getarg("--seed")))
    opts <- list(count_mat=counts,lambdas_ref=ref,df_allele=x,out_dir=out,genome=getarg("--genome"),
        max_iter=as.integer(getarg("--max-iter")),ncores=as.integer(getarg("--cores")),
        ncores_nni=as.integer(getarg("--nni-cores")),min_cells=as.integer(getarg("--min-cells")),
        min_LLR=as.numeric(getarg("--min-llr")),max_entropy=as.numeric(getarg("--max-entropy")),
        t=as.numeric(getarg("--transition-prob")),gamma=as.numeric(getarg("--gamma")),
        plot=getarg("--plot")=="true",check_convergence=getarg("--check-convergence")=="true")
    num_warnings <- 0L
    outcome <- withCallingHandlers(do.call(numbat::run_numbat,opts),warning=function(w) {num_warnings <<- num_warnings+1L})
    if (num_warnings>0L) warn(sprintf("The original R analysis issued %d warnings. Inspect the private caller.log and original/log.txt before interpreting clone assignments.",num_warnings))
    if (length(outcome)!=1L || !is.character(outcome)) stop("Unexpected original run_numbat return value. Inspect caller.log and the installed R package.")
    known <- c("No CNV remains after filtering by LLR in pseudobulks. Consider reducing min_LLR.",
        "No clones remain after filtering by size. Consider reducing min_cells.",
        "No CNV remains after filtering by entropy in single cells. Consider increasing max_entropy.")
    complete <- identical(outcome,"Success")
    if (!complete && !outcome %in% known) stop("Unrecognized Numbat termination. Inspect caller.log.")
    fits <- list.files(out,pattern="^clone_post_[0-9]+\\.tsv$")
    n <- if (length(fits)) max(as.integer(sub("^clone_post_([0-9]+)\\.tsv$","\\1",fits))) else 0L
    nc <- ns <- nj <- 0L
    if (complete) {
        if (n==0L) stop("Original analysis returned success without clone assignments.")
        files <- c(sprintf("clone_post_%d.tsv",n),sprintf("segs_consensus_%d.tsv",n),
            sprintf("joint_post_%d.tsv",n),sprintf("tree_final_%d.rds",n),"bulk_clones_final.tsv.gz")
        if (any(!file.exists(file.path(out,files))) || any(file.size(file.path(out,files))==0)) stop("Original analysis omitted final clone, segment, tree or bulk outputs.")
        cp <- data.table::fread(file.path(out,files[1]),data.table=FALSE)
        seg <- data.table::fread(file.path(out,files[2]),data.table=FALSE)
        joint <- data.table::fread(file.path(out,files[3]),data.table=FALSE)
        if (!all(c("cell","clone_opt","p_cnv") %in% names(cp)) || !nrow(cp) || anyDuplicated(cp$cell) ||
            !all(as.character(cp$cell) %in% colnames(counts))) stop("Invalid cell identifiers or schema in final clone assignments.")
        if (!nrow(seg) || !nrow(joint) || !all(c("cell","seg","p_cnv") %in% names(joint))) stop("Incomplete original per-cell segment posterior results.")
        check_posterior(cp$p_cnv,"clone")
        check_posterior(joint$p_cnv,"cell-segment")
        if (is.null(readRDS(file.path(out,files[4])))) stop("Original final phylogeny is empty.")
        nc <- nrow(cp);ns <- nrow(seg);nj <- nrow(joint)
    } else {
        warn(paste("No final fit.",outcome,"Earlier iteration or pseudobulk outputs are retained under original/ for inspection."))
    }
    tab <- data.frame(status=if(complete)"complete" else "no_final_fit",upstream_outcome=outcome,
        last_clone_iteration=n,input_genes=nrow(counts),input_cells=ncol(counts),phased_observations=sum(x$GT %in% c("0|1","1|0")),
        final_cells=nc,final_segments=ns,final_cell_segments=nj)
    write.table(tab,file.path(root,"fit-status.tsv"),sep="\t",row.names=FALSE,quote=FALSE)
    utils::write.table(data.frame(package=c("numbat","hahmmr","scistreer","igraph"),
        version=vapply(c("numbat","hahmmr","scistreer","igraph"),function(k)as.character(packageVersion(k)),character(1))),
        file.path(root,"runtime-versions.tsv"),sep="\t",row.names=FALSE,quote=FALSE)
    writeLines(problems,file.path(root,"upstream-warnings.txt"))
}
tryCatch(run(),error=function(e) {
    msg <- conditionMessage(e)
    message(msg)
    save_diag(msg)
    quit(status=2,save="no")
})
