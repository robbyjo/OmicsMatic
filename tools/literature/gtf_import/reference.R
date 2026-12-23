# Original rtracklayer and dplyr controls for the P032 gene mapping.
# Rscript --vanilla reference.R gencode.v41.basic.annotation.gtf.gz GSE276096_dedup_counts_all.csv.gz NEW
suppressPackageStartupMessages(library(rtracklayer))
a <- commandArgs(TRUE)
stopifnot(length(a)==3L, file.exists(a[1]), file.exists(a[2]), !file.exists(a[3]))
stopifnot(dir.create(a[3]))
v <- as.character(packageVersion("rtracklayer"))
stopifnot(v %in% c("1.62.0", "1.72.0"))
write_tab <- function(df,file) {
    write.table(df,file.path(a[3], file),sep="\t",row.names=FALSE,quote=FALSE,na="NA")
}
# Script 03 selects only these two attributes across all feature types.
obj <- import(a[1],format="gtf",colnames=c("type","gene_id","gene_name"))
stopifnot(length(obj)==1968859L,length(obj$type)==length(obj))
types <- table(as.character(obj$type))
write_tab(data.frame(type=names(types),records=as.integer(types)),"types.tsv")
tx <- as.data.frame(obj)[,c("gene_id","gene_name")]
rm(obj)
if (v=="1.72.0") {
    suppressPackageStartupMessages(library(dplyr))
    pairs <- distinct(as_tibble(tx))
    stopifnot(identical(as.data.frame(pairs),as.data.frame(unique(as_tibble(tx)))))
} else {
    pairs <- unique(tx)
}
write_tab(pairs,"genes.tsv")
rm(tx)
invisible(gc())

# Check the exact join over all GEO keys, separate from the authors' DE result table.
ids <- read.csv(a[2],check.names=FALSE,colClasses=c("character",rep("NULL",102)))[[1]]
stopifnot(length(ids)==61852L, !anyDuplicated(ids), !anyNA(ids))
left <- data.frame(gene_id=ids,input_row=seq_along(ids))
if (v=="1.72.0") {
    write_tab(left_join(left,pairs,by="gene_id"),"joined.tsv")
}

# Exercise the table projection independently of the global pair reduction.
con <- gzfile(a[1],"rt")
first <- readLines(con,n=517L)
close(con)
stopifnot(sum(!startsWith(first,"#"))==512L)
extra <- c(
  'chr2\tA\texon\t2\t9\t.\t+\t.\tgene_id "G.1"; gene_name "A"; tag "x"; tag "y";',
  'chr3\tB\tgene\t3\t5\t2.5\t.\t0\tgene_id "G.1"; gene_name "B B";',
  'chr4\t.\tgene\t4\t10\t.\t-\t.\tgene_id "G.2";',
  'chr4\tC\tgene\t4\t10\t.\t-\t.\tgene_name "NA";',
  'chr5\tC\tgene\t4\t10\t.\t-\t.\tgene_id "old"; gene_id "G.1"; gene_name "A";')
gtf <- file.path(a[3],"probe.gtf")
writeLines(c(first,extra),gtf)
cols <- c("seqnames","start","end","width","strand","source","type","score","phase",
          "gene_id","gene_name","transcript_id","tag","level")
ranges <- as.data.frame(import(gtf))
write_tab(ranges[,cols],"ranges.tsv")
probe <- unique(ranges[,c("gene_id","gene_name")])
write_tab(probe,"probe-genes.tsv")
if (v=="1.72.0") {
    extra_keys <- data.frame(gene_id=c("G.1","missing","G.2","G.1","G","NA",NA_character_),
                             input_row=seq_len(7))
    # The empty key in this TSV represents R's missing value. "NA" stays a string.
    write.table(extra_keys,file.path(a[3],"keys.tsv"),sep="\t",row.names=FALSE,quote=FALSE,na="")
    joined <- left_join(extra_keys,probe,by="gene_id",relationship="many-to-many")
    joined$gene_id[is.na(joined$gene_id)] <- ""
    write_tab(joined,"probe-joined.tsv")
}
write_tab(data.frame(R=as.character(getRversion()),rtracklayer=v,
                     dplyr=if (v=="1.72.0") as.character(packageVersion("dplyr")) else NA,
                     records=sum(types),pairs=nrow(pairs)),"versions.tsv")
