# Run one unmodified EWCE 1.16.0 reference analysis.
args <- commandArgs(TRUE)
if (length(args) != 3L) stop("Supply CASE REFERENCE_DIR NEW_OUTPUT")
case <- args[1]
ref <- normalizePath(args[2]); out <- args[3]
if (dir.exists(out) || !dir.create(out,recursive=TRUE)) stop("Use a fresh result directory")
load_object <- function(file) {
    e <- new.env()
    n <- load(file.path(ref,paste0(file,".rda")),envir=e)
    stopifnot(length(n)==1L)
    e[[n]]
}
suppressPackageStartupMessages(library(EWCE))
stopifnot(packageVersion("EWCE")=="1.16.0")
allow <- c("vignette","vignette-10k","gc","microglia","astrocytes","human","schizophrenia-level2")
stopifnot(case %in% allow)
human <- case=="human"
ctd <- if(human) readRDS(file.path(ref,"ctd_AIBS.rds")) else load_object("ctd")
hits <- load_object(if(case=="schizophrenia-level2") "schiz_genes" else "example_genelist")
bg <- if(human) rownames(ctd[[1]]$specificity) else NULL
opts <- list(sct_data=ctd,hits=hits,bg=bg,genelistSpecies="human",sctSpecies=if(human) "human" else "mouse",
             output_species="human",method="homologene",annotLevel=if(case=="schizophrenia-level2") 2L else 1L,
             reps=if(case=="vignette-10k") 10000L else 100L,no_cores=1L,mtc_method="BH",
             geneSizeControl=case=="gc",localHub=case=="gc",store_gene_data=TRUE)
if(case=="microglia") opts$controlledCT <- "microglia"
if(case=="astrocytes") opts$controlledCT <- "astrocytes_ependymal"
saveRDS(ctd,file.path(out,"ctd.rds"))
writeLines(as.character(hits),file.path(out,"hits.txt"))
if(!is.null(bg)) writeLines(as.character(bg),file.path(out,"background.txt"))
set.seed(1234)
ans <- do.call(EWCE::bootstrap_enrichment_test,opts)
stopifnot(all(c("results","hit.cells","gene_data","bootstrap_data") %in% names(ans)))
saveRDS(ans,file.path(out,"ewce.rds"))
write.table(ans$results,file.path(out,"results.tsv"),quote=FALSE,sep="\t",row.names=FALSE)
writeLines(capture.output(str(ans,max.level=2)),file.path(out,"structure.txt"))
writeLines(capture.output(sessionInfo()),file.path(out,"session.txt"))
cat("ORIGINAL COMPLETED",case,nrow(ans$results),"\n")
