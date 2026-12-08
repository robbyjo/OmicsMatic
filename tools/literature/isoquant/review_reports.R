# Extract table data from the public, non-simulated Genentech report archives.
args=commandArgs(trailingOnly=TRUE)
root=normalizePath(args[[1]]);setwd(root)
suppressPackageStartupMessages(library(SummarizedExperiment))
for(annotation in c("correct","insufficient","over")){
  material=readRDS(sprintf("data/sirv/report_data/annotations_%s.rds",annotation))$tx_df
  write.table(as.data.frame(material)[,c("compatible_tx","intron_positions")],sprintf("data/sirv/%s.tsv",annotation),
              sep="\t",quote=FALSE,row.names=FALSE)
}
se=readRDS("data/pacbio/report_data/isosceles_ENCFF450VAU_se_transcript.rds")
ids=sort(unique(unlist(strsplit(as.data.frame(rowData(se))$compatible_tx,","))))
writeLines(ids,"data/pacbio/author-transcript-universe.txt")
