# Independent analytical replay of the original plot filters and one-sided paired tests.
args <- commandArgs(trailingOnly=TRUE)
datafile <- args[[1]]
figurecode <- readLines(args[[2]],warn=FALSE)
dest <- args[[3]]
source.args <- grep("compare_means\\(fraction",figurecode,value=TRUE)
stopifnot(length(source.args)==2L, all(grepl("greater",source.args)))
stopifnot(requireNamespace("ggpubr",quietly=TRUE))
compare_means <- ggpubr::compare_means
plot.table <- read.table(datafile,header=TRUE)
exclude <- grep("plot.table <- plot.table\\[",figurecode,value=TRUE,fixed=FALSE)
stopifnot(length(exclude)==1L)
eval(parse(text=exclude))
rows <- list()
for (locus in c("BCL2","MYC")) {
    subgroup <- grep(paste0('plot.table2 <-plot.table.*Fusion=="',locus,'".*'),figurecode,value=TRUE)
    stopifnot(length(subgroup)==1L)
    eval(parse(text=subgroup))
    paired <- merge(subset(plot.table2,Tissue=="B.FL"),subset(plot.table2,Tissue=="C.DHL"),by="Case")
    stopifnot(nrow(paired)==8L, length(unique(paired$Case))==8L)
    statement <- source.args[[if(locus=="MYC")1 else 2]]
    eval(parse(text=statement))
    exact <- stats::wilcox.test(paired$fraction.y,paired$fraction.x,paired=TRUE,alternative="greater")
    stopifnot(abs(the$p-exact$p.value)<1e-12)
    rows[[locus]] <- data.frame(locus=locus,pairs=nrow(paired),median_FL=median(paired$fraction.x),median_DHL=median(paired$fraction.y),positive_changes=sum(paired$fraction.y>paired$fraction.x),negative_changes=sum(paired$fraction.y<paired$fraction.x),wilcoxon=unname(exact$statistic),p=exact$p.value,source_p_label=the$p.format,ggpubr_version=as.character(packageVersion("ggpubr")))
}
write.table(do.call(rbind,rows),dest,sep="\t",quote=FALSE,row.names=FALSE)
