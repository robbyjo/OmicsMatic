# Compare the four Figure 1I ROI-level contrasts in the public human cohort.
suppressPackageStartupMessages(library(data.table))
args <- commandArgs(trailingOnly=TRUE)
if (length(args) != 4L) stop("Usage: Rscript figure1i.R cells.tsv published.tsv DYADS_OR_DEPOSITED NEW_DIRECTORY")
if (!dir.create(args[4L])) stop("Choose a fresh output directory")
cells <- fread(args[1L], na.strings="NA", colClasses=list(character=c("cell_id","image")))
reported <- fread(args[2L])
use_native <- args[3L] != "DEPOSITED"
if (use_native) {
    from_java <- fread(args[3L],colClasses=list(character=c("cell_id","image")))
    stopifnot(!anyDuplicated(from_java$cell_id), !anyDuplicated(cells$cell_id),
              nrow(from_java)==nrow(cells), all(cells$cell_id %in% from_java$cell_id))
    index <- match(cells$cell_id,from_java$cell_id)
    stopifnot(all(from_java$image[index]==cells$image))
    cells[, in_dyad:=as.logical(from_java$CD8_DC_dyad[index])]
    cells[, proximity:=from_java$distance_to_dyad[index]]
} else {
    cells[,in_dyad:=as.logical(CD8_DC_dyad)]
    cells[,proximity:=Distance_to_DC_CD8_dyad]
}
# Author Figure1.Rmd lines 660–837 restrict these boxplots to the stage III paracortex
# and exclude P025. There is one observation per eligible ROI and phenotype.
selected <- cells[Group.location %in% c("S3_DF_Paracortex","S3_R_Paracortex") & !grepl("P025",ROI.ID)]
# Independent summaries keep an undefined fraction missing when any observation is missing.
measure <- function(data, index, success, label) {
    index <- which(index)
    d <- data[index,.(ROI.ID, Group)]
    d[, classified:=success[index]]
    ans <- d[,.(positive=sum(classified),cells=.N),by=.(ROI.ID,Group)]
    ans[,percentage:=100*positive/cells]
    ans[,measurement:=label]
    ans
}
records <- rbindlist(list(
  measure(selected, selected$dyad_anno=="CD8_nonNaive", selected$in_dyad,"non_naive_cd8_dc"),
  measure(selected, selected$dyad_anno=="CD8_Naive", selected$in_dyad,"naive_cd8_dc"),
  measure(selected, selected$celltype_level1=="Macrophages", selected$proximity<15,"macrophages_lt15"),
  measure(selected, selected$celltype_level1=="Macrophages", selected$proximity<30,"macrophages_lt30")
))
setorder(records,measurement,ROI.ID)
tests <- records[is.finite(percentage), {
    df <- percentage[Group=="S3_DF"]; rec <- percentage[Group=="S3_R"]
    list(df_rois=length(df),recurrence_rois=length(rec),df_median=median(df),recurrence_median=median(rec),
         welch_p=t.test(df,rec,var.equal=FALSE)$p.value,student_p=t.test(df,rec,var.equal=TRUE)$p.value)
},by=measurement]
tests <- merge(tests,reported,by="measurement",sort=TRUE)
stopifnot(nrow(tests)==4L)
tests[,welch_within_published_rounding:=abs(welch_p-published_p)<=published_half_step]
tests[,student_within_published_rounding:=abs(student_p-published_p)<=published_half_step]
fwrite(records,file.path(args[4L],"roi-values.tsv"),sep="\t",quote=FALSE,na="NA")
fwrite(tests,file.path(args[4L],"tests.tsv"),sep="\t",quote=FALSE)
