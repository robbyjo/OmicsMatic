# Summarize the released INCOMMON object for comparison with MSK cohort preparation.
# Usage: Rscript cbioportal_r018_model.R msk_met_INCOMMON.rds new-private-output
args <- commandArgs(trailingOnly=TRUE)
stopifnot(length(args)==2L, !dir.exists(args[2]))
dir.create(args[2],recursive=TRUE)
fit <- readRDS(args[1])
stopifnot(all(c("clinical_data","genomic_data","input") %in% names(fit)))
parts <- list(clinical=fit$clinical_data, genomic=fit$genomic_data, input=fit$input)
for (name in names(parts)) {
    raw <- as.character(parts[[name]]$sample)
    stopifnot(!anyNA(raw), all(nzchar(raw)))
    counts <- as.data.frame(table(raw),stringsAsFactors=FALSE)
    names(counts) <- c("sample_id","rows")
    write.table(counts,file.path(args[2],paste0(name,".tsv")),quote=FALSE,row.names=FALSE,sep="\t")
    cat(name, length(raw), nrow(counts), sum(counts$rows>=2L), "\n")
}
