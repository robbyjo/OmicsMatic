# Direct ggbeeswarm comparison for the pooled-median ordering in the R046 notebook.
args <- commandArgs(trailingOnly = TRUE)
suppressPackageStartupMessages(library(ggbeeswarm))
stopifnot(packageVersion("ggbeeswarm") == "0.7.3", packageVersion("vipor") == "0.4.7")
a <- read.delim(args[1], stringsAsFactors=FALSE, check.names=FALSE)
a$organ <- factor(a$organ, levels=c("stomach","duodenum","ileum","colon"))
a <- a[order(-ave(a$logFC, a$anno_group, FUN=median), method="radix"),]
a$anno_group <- factor(a$anno_group, levels=unique(a$anno_group))
a$center <- ave(a$logFC, a$organ, a$anno_group, FUN=median)
m <- unique(a[,c("organ","anno_group","center")])
p <- ggplot(a, aes(anno_group, logFC, fill=organ, color=organ)) +
    geom_quasirandom(size=.8) +
    geom_point(data=m, aes(anno_group, center), color="black") +
    facet_grid(.~organ, scales="free_x") + coord_flip()
b <- ggplot_build(p)
options(digits=17)
expected <- function(tbl) {
    data.frame(organ=as.character(b$layout$layout$organ[as.integer(tbl$PANEL)]),
               anno_group=levels(a$anno_group)[round(as.numeric(tbl$x))],
               value=tbl$y,position=as.numeric(tbl$x))
}
write.table(expected(b$data[[1]]),args[2],sep="\t",row.names=FALSE,quote=FALSE)
write.table(expected(b$data[[2]]),args[3],sep="\t",row.names=FALSE,quote=FALSE)
cat(paste(getRversion(),packageVersion("ggplot2"),packageVersion("ggbeeswarm"),packageVersion("vipor")),file=args[4])
