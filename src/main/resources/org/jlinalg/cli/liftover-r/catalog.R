# SPDX-License-Identifier: GPL-3.0-or-later
# Reproduce the S4 workflow in Bioconductor liftOver 1.26.0's liftov.Rmd.
args <- commandArgs(trailingOnly=TRUE)
stopifnot(length(args)==1L)
skip <- function(s) {message("GWAS Catalog: ",s); quit(status=3L)}
required <- c(liftOver="1.26.0",gwascat="2.34.0",rtracklayer="1.62.0")
for (p in names(required)) {
    if (!requireNamespace(p,quietly=TRUE)) skip(paste("Missing R package or dependency:",p))
    if (as.character(packageVersion(p)) != required[[p]]) skip(paste("Expected",p,required[[p]],"and found",packageVersion(p)))
}
suppressPackageStartupMessages(library(liftOver))
# GenomeInfoDb 1.38 points at a retired UCSC hostname. Its public mirror option
# preserves the upstream sequence-name mapping and supports a local reference mirror.
options(UCSC.goldenPath.url=Sys.getenv("LIFTOVER_UCSC_GOLDENPATH",
                                    "https://hgdownload.soe.ucsc.edu/goldenPath"))
write_tsv <- function(x,path) write.table(x,file=path,sep="\t",quote=TRUE,row.names=FALSE,na="NA",qmethod="double")
main <- function() {
    if (nzchar(args[[1L]])) {
        cur <- readRDS(args[[1L]])
    } else {
        data("cur",package="liftOver",envir=environment())
    }
    if (!is(cur,"gwaswloc") || !"SNPS" %in% names(mcols(cur))) stop("Supply a GRCh38 gwaswloc object with its SNPS metadata")
    assembly <- unique(as.character(genome(cur)))
    assigned <- assembly[!is.na(assembly) & nzchar(assembly)]
    if (any(!grepl("^(hg38|GRCh38([.]p[0-9]+)?)$",assigned))) stop("Expected GRCh38 coordinates; review genome labels")
    notes <- character()
    if (!length(assigned)) notes <- c(notes,"Input has no assembly label. Confirm GRCh38 before interpreting the coordinates.")
    f <- system.file(package="liftOver","extdata","hg38ToHg19.over.chain")
    if (!nzchar(f) || digest::digest(file=f,algo="sha256") != "e3a42338508eee1fa55ab8d0f70054079a3e84ed8c41984ffbf87b5b584d0838") {
        skip("Bundled hg38-to-hg19 chain is missing or its digest differs from release 1.26.0")
    }
    ch <- rtracklayer::import.chain(f)
    seqlevelsStyle(cur) <- "UCSC"
    grouped <- rtracklayer::liftOver(cur,ch)
    hits <- as.integer(lengths(grouped))
    cur19 <- unlist(grouped)
    genome(cur19) <- "hg19"
    cur19 <- new("gwaswloc",cur19)
    original_ids <- mcols(cur)$SNPS
    retained_ids <- mcols(cur19)$SNPS
    lost <- setdiff(original_ids,retained_ids)
    saveRDS(cur19,"catalog-hg19.rds")
    write_tsv(data.frame(input_row=seq_along(cur),SNPS=original_ids,mappings=hits),"counts.tsv")
    write_tsv(data.frame(input_row=rep(seq_along(cur),hits),hit=sequence(hits),
                         chrom=as.character(seqnames(cur19)),start=start(cur19),end=end(cur19),
                         strand=as.character(strand(cur19)),SNPS=retained_ids),"ranges.tsv")
    write_tsv(data.frame(SNPS=lost),"lost-snps.tsv")
    write_tsv(data.frame(input_rows=length(cur),output_rows=length(cur19),unmapped_rows=sum(hits==0L),
                         multi_hit_rows=sum(hits>1L),lost_distinct_identifiers=length(lost),
                         metadata_columns=ncol(mcols(cur19))),"summary.tsv")
    write_tsv(data.frame(package=c("R",names(required)),version=c(as.character(getRversion()),unname(required))),"versions.tsv")
    if (any(hits==0L) || any(hits>1L)) notes <- c(notes,"Review counts.tsv for unmapped and multiply mapped input records. lost-snps.tsv uses distinct source identifiers.")
    if (length(notes)) writeLines(notes,"source-warnings.txt")
}
tryCatch(main(),error=function(e) {message("GWAS Catalog: ",conditionMessage(e)); quit(status=2L)})
