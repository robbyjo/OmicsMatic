# R006 exploratory patient-level comparisons from de-identified group/count pairs.
args <- commandArgs(trailingOnly=TRUE)
x <- read.delim(args[1], stringsAsFactors=FALSE)
options(digits=17)
test <- function(d, pair=NULL) {
    tab <- table(d$group, d$count>0)
    p <- fisher.test(tab, workspace=2000000)$p.value
    stats <- if (is.null(pair)) kruskal.test(count ~ group, d) else
        wilcox.test(d$count[d$group==pair[1]], d$count[d$group==pair[2]], exact=FALSE, correct=TRUE)
    data.frame(scope=if (is.null(pair)) "global" else "pair",
               group1=if (is.null(pair)) NA else pair[1],
               group2=if (is.null(pair)) NA else pair[2],
               n=nrow(d), prevalence_p=p, burden_statistic=unname(stats$statistic), burden_p=stats$p.value)
}
groups <- sort(unique(x$group))
pairs <- do.call(rbind, combn(groups,2,function(g) test(x[x$group %in% g,],g), simplify=FALSE))
out <- rbind(test(x), pairs)
out$prevalence_holm <- c(NA, p.adjust(pairs$prevalence_p, "holm"))
out$burden_holm <- c(NA, p.adjust(pairs$burden_p, "holm"))
write.table(out, args[2], sep="\t", quote=FALSE, row.names=FALSE)
