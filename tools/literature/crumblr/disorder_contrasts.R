# Compare the 10 published case/control contrasts with independent case/control fits.
# Supply an output directory and run with the 1.4.5 profile used in qualify.sh.
args <- commandArgs(trailingOnly=TRUE)
stopifnot(length(args)==1L)
suppressPackageStartupMessages(library(crumblr))
suppressPackageStartupMessages(library(variancePartition))
stopifnot(as.character(packageVersion("crumblr"))=="1.4.5")
read <- function(f) read.delim(file.path("study",f),row.names=1,check.names=FALSE)
x <- as.matrix(read("disorder-counts.tsv"))
m <- read("disorder-metadata.tsv")
stopifnot(identical(rownames(x),rownames(m)))
ref <- read.delim("study/published-disorders.tsv")
dx <- strsplit(m$diagnosis,",",fixed=TRUE)
codes <- c(AD="AD",BD="BD",DLBD="DLBD",FTD="FTD",PD="PD",SCZ="SCZ",Tau="Tauopathy",Vas="Vascular")
groups <- c(as.list(codes),list(NPD=c("BD","SCZ"),NDD=unname(codes[!names(codes) %in% c("BD","SCZ")])))
rows <- lapply(names(groups),function(code) {
    case <- vapply(dx,function(d) any(d %in% groups[[code]]),logical(1))
    keep <- (m$diagnosis=="CTRL") | case
    data <- m[keep,,drop=FALSE]
    data$affected <- as.numeric(case[keep])
    fit <- dream(crumblr(x[keep,,drop=FALSE]),~scale(Age)+Sex+affected,data,BPPARAM=BiocParallel::SerialParam())
    tab <- limma::topTable(limma::eBayes(fit),coef="affected",number=Inf,sort.by="none")
    published <- subset(ref,AnnoLevel=="subclass" & coef==code)
    i <- match(rownames(tab),published$assay)
    stopifnot(nrow(tab)==27L,!anyNA(i),sum(!case[keep])==319L)
    data.frame(contrast=code,population=rownames(tab),computed=tab$logFC,published=published$estimate[i],
               computed_fdr=tab$adj.P.Val,published_fdr=published$FDR[i],cases=sum(case),controls=319)
})
write.table(do.call(rbind,rows),file.path(args[1],"publication-comparison.tsv"),sep="\t",row.names=FALSE,quote=FALSE)
