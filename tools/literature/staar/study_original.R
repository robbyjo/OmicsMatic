# Run the authors' original within-gene R routine on a restricted, published TOPMed subset.
# This is a sensitivity analysis on selected entries with a certified EAC lower bound.
args <- commandArgs(trailingOnly=TRUE)
if (length(args)!=3) stop("Usage: study_original.R PAPER_ZIP CERTIFIED_TSV OUT_DIR")
suppressPackageStartupMessages(library(dplyr))
columns <- c("trait","gene","mask","observed_snv_count","pval")
rows <- read.delim(args[2],check.names=FALSE)
stopifnot(identical(names(rows),columns),nrow(rows)==17L,
          all(rows$observed_snv_count>=10),all(is.finite(rows$pval)),!anyDuplicated(rows))
helper <- "deeprvat-analysis-main/comparison_methods/utils.R"
paper_source <- unz(args[1],helper,open="r")
on.exit(close(paper_source))
source(paper_source,local=TRUE)
options(digits=17)
groups <- aggPvalsToGene(rows,"bonferroni",c("trait","gene"))
source_result <- groups |>
    group_by(trait) |>
    mutate(tested_genes=sum(!is.na(pval)),p_adjust=p.adjust(pval,method="bonferroni"),
           significant=p_adjust<0.05) |>
    ungroup()
reported_result <- groups |>
    group_by(trait) |>
    mutate(tested_genes=19388L,p_adjust=p.adjust(pval,method="bonferroni",n=19388L),
           significant=p_adjust<0.05) |>
    ungroup()
stopifnot(nrow(source_result)==13L,nrow(reported_result)==13L)
dir.create(args[3],recursive=TRUE,showWarnings=FALSE)
for (mode in c("source","paper-wide")) {
    output <- if (mode=="source") source_result else reported_result
    write.table(output,file.path(args[3],paste0(mode,".tsv")),quote=FALSE,row.names=FALSE,sep="\t")
}
