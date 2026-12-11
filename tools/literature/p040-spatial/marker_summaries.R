# SPDX-License-Identifier: GPL-3.0-or-later
# Run the two quantitative marker summaries in the released P040 imaging code.
usage <- paste("Rscript --vanilla marker_summaries.R group-means|snr",
               "--spe ORIGINAL_SPE.rds --out NEW_DIRECTORY")
args <- commandArgs(trailingOnly=TRUE)
if (length(args)==0L || args[1] %in% c("--help","-h")) { cat(usage,"\n"); quit(status=0) }
if (length(args)!=5L || !(args[1] %in% c("group-means","snr")) ||
    !setequal(args[c(2,4)],c("--spe","--out"))) { cat("FAIL2.",usage,"\n",file=stderr());quit(status=2) }
args_by_name <- setNames(args[c(3,5)],args[c(2,4)])
mode <- args[[1]]
out <- args_by_name[["--out"]]
if (file.exists(out) || !dir.create(out,recursive=TRUE)) {
    cat("FAIL2. Choose a fresh writable output directory.\n",file=stderr());quit(status=2)
}
warnings <- character()
finish <- function(status,code,action=NULL) {
    if (!is.null(action)) {
        prefix <- if (code==3L) "SKIP3." else if (code==2L) "FAIL2." else "WARNING."
        warnings <<- c(warnings,paste(prefix,action))
    }
    if (length(warnings)) {
        writeLines(c("# Marker summary warnings","",unique(warnings)),file.path(out,"WARNINGS.md"))
        cat(tail(warnings,1)," See WARNINGS.md.\n",file=stderr())
    }
    writeLines(c("mode\tstatus\texit_code",paste(mode,status,code,sep="\t")),file.path(out,"status.tsv"))
    quit(status=code,save="no")
}
write_tsv <- function(frame,name) {
    write.table(frame,file.path(out,name),sep="\t",row.names=FALSE,quote=FALSE,na="NA")
}
run <- function() {
    input <- args_by_name[["--spe"]]
    if (!file.exists(input)) finish("skipped",3L,"Restore the original spatial cell RDS and rerun.")
    pkg <- if (mode=="group-means") "scuttle" else "mclust"
    required <- c("SpatialExperiment","SummarizedExperiment","SingleCellExperiment",pkg)
    missing <- required[!vapply(required,requireNamespace,logical(1),quietly=TRUE)]
    if (length(missing))
        finish("skipped",3L,paste("Install the required R packages",paste(missing,collapse=", "),"and rerun."))
    spe <- readRDS(input)
    if (!methods::is(spe,"SingleCellExperiment")) stop("Supply a SingleCellExperiment or SpatialExperiment RDS.")
    if (!("exprs" %in% SummarizedExperiment::assayNames(spe))) stop("The original 'exprs' assay is missing.")
    markers <- rownames(spe)
    if (!length(markers) || anyNA(markers) || any(!nzchar(markers)) || anyDuplicated(markers) ||
        any(grepl("[\t\r\n]",markers))) stop("Use unique, nonempty marker row names suitable for TSV output.")
    options(digits=17)
    write_tsv(data.frame(package=pkg,version=as.character(utils::packageVersion(pkg)),
                         r_version=R.version.string,cells=ncol(spe),markers=nrow(spe),
                         behavior=if (mode=="snr") "Two-component classification of exprs with seed 220224" else "Means by celltype_level2 for marker_class type"),
              "runtime.tsv")
    if (mode=="group-means") {
        cd <- SummarizedExperiment::colData(spe)
        rd <- SummarizedExperiment::rowData(spe)
        if (!("celltype_level2" %in% colnames(cd)) || !("marker_class" %in% colnames(rd)))
            stop("Supply colData celltype_level2 and rowData marker_class.")
        ids <- cd$celltype_level2
        selected <- markers[which(as.character(rd$marker_class)=="type")]
        if (!length(selected) || all(is.na(ids))) stop("No type markers or nonmissing level-2 cell labels are available.")
        means <- scuttle::aggregateAcrossCells(methods::as(spe,"SingleCellExperiment"),ids=ids,
                    statistics="mean",use.assay.type="exprs",subset.row=selected)
        matrix <- as.matrix(SummarizedExperiment::assay(means,"exprs"))
        group <- as.character(means$ids)
        if (is.null(group) || length(group)!=ncol(matrix)) stop("Original scuttle group identifiers are unavailable.")
        if (any(grepl("[\t\r\n]",group))) stop("Cell-group labels must fit in TSV fields.")
        result <- data.frame(marker=rep(rownames(matrix),ncol(matrix)),
                             celltype_level2=rep(group,each=nrow(matrix)),ncells=rep(means$ncells,each=nrow(matrix)),
                             mean_exprs=as.numeric(matrix))
        write_tsv(result,"marker-means.tsv")
        if (anyNA(ids)) warnings <<- c(warnings,paste("scuttle excluded",sum(is.na(ids)),"cells with missing grouping labels."))
        finish("completed",0L)
    }
    # Mclust expects some helper symbols on the attached package search path.
    # This mirrors the authors' library(mclust) before the sequential per-row fit.
    suppressPackageStartupMessages(library(mclust))
    measure <- SummarizedExperiment::assay(spe,"exprs")
    set.seed(220224)
    fit_marker <- function(i) {
        m <- markers[i]; x <- as.numeric(measure[i,])
        result <- data.frame(marker=m,status="failed",cells=length(x),model=NA_character_,components=NA_integer_,
                             bic=NA_real_,log_likelihood=NA_real_,class1_n=NA_integer_,class2_n=NA_integer_,
                             class1_mean=NA_real_,class2_mean=NA_real_,signal=NA_real_,noise=NA_real_,snr=NA_real_,
                             diagnostic="",stringsAsFactors=FALSE)
        messages <- character()
        model <- tryCatch({
            if (any(!is.finite(x))) stop("Missing or nonfinite expression values.")
            if (length(unique(x))<2L) stop("Constant expression values.")
            withCallingHandlers(mclust::Mclust(x,G=2,verbose=FALSE),warning=function(w) {
                messages <<- c(messages,conditionMessage(w)); invokeRestart("muffleWarning")
            })
        },error=function(e) { messages <<- c(messages,conditionMessage(e));NULL })
        if (!is.null(model) && length(model$classification)==length(x) && model$G==2L &&
            all(model$classification %in% 1:2) && all(c(1L,2L) %in% model$classification)) {
            first <- x[model$classification==1L]; second <- x[model$classification==2L]
            result$status <- "completed"
            result$model <- model$modelName
            result$components <- model$G
            result$bic <- as.numeric(model$bic)
            result$log_likelihood <- model$loglik
            result$class1_n <- length(first); result$class2_n <- length(second)
            result$class1_mean <- mean(first); result$class2_mean <- mean(second)
            result$signal <- max(result$class1_mean,result$class2_mean)
            result$noise <- min(result$class1_mean,result$class2_mean)
            result$snr <- result$signal/result$noise
            if (!is.finite(result$snr)) messages <- c(messages,"The original fitted means give a nonfinite ratio.")
        } else if (!length(messages)) messages <- "Mclust did not produce two populated classes."
        result$diagnostic <- gsub("[\r\n\t]+"," ",paste(unique(messages),collapse=" | "))
        if (nzchar(result$diagnostic)) warnings <<- c(warnings,paste(m,result$diagnostic))
        result
    }
    result <- do.call(rbind,lapply(seq_along(markers),fit_marker))
    write_tsv(result,"marker-snr.tsv")
    bad <- sum(result$status=="failed")
    if (bad) finish("partial_or_failed",2L,paste(bad,"marker fits failed. Inspect marker-snr.tsv and restore valid expression values or compatible dependencies."))
    finish("completed",0L)
}
tryCatch(run(),error=function(e) finish("failed",2L,paste(conditionMessage(e),"Check the supplied RDS and recorded package versions before retrying.")))
