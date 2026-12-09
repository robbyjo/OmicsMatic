# Direct execution of an installed Bioconductor VIPER on the P134 untreated profiles.
args <- commandArgs(trailingOnly=TRUE)
if (length(args) != 4L) stop("Usage: Rscript contrast_direct.R LIBRARY EXPECTED_VERSION NORMALIZED NEW_OUTPUT")
.libPaths(c(normalizePath(args[1], mustWork=TRUE), .libPaths()))
if (!requireNamespace("viper",quietly=TRUE) || as.character(packageVersion("viper")) != args[2])
    stop("Supply an installed copy of the specified viper release")
if (dir.exists(args[4]) || !dir.create(args[4])) stop("Select a new output directory")
options(digits=17)
for (name in c("cpm","median-ratio","hpaf-vs-kp4","patu-vs-kp4")) {
    root <- file.path(args[3],name)
    x <- as.matrix(read.delim(file.path(root,"expression.tsv"),check.names=FALSE,row.names=1))
    group <- read.delim(file.path(root,"groups.tsv"))
    stopifnot(identical(group$sample,colnames(x)))
    fit <- viper::rowTtest(x[,group$group=="GLS",drop=FALSE], x[,group$group=="MOS",drop=FALSE],
                           alternative="two.sided")
    tab <- data.frame(gene=rownames(x), statistic=as.numeric(fit$statistic), p_value=as.numeric(fit$p.value))
    write.table(tab,file.path(args[4],paste0(name,".tsv")),sep="\t",quote=FALSE,row.names=FALSE,na="NaN")
}
cat(as.character(packageVersion("viper")),file=file.path(args[4],"version.txt"))
