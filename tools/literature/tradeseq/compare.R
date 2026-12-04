args <- commandArgs(trailingOnly=TRUE)
ref <- args[1]; output <- args[2]; report <- args[3]
stats <- readRDS(file.path(ref,"statistics.rds"))
obs <- read.delim(file.path(output,"associations.tsv"),check.names=FALSE,row.names=1)
distance <- function(x,y) {
    x <- as.matrix(x); y <- as.matrix(y)
    stopifnot(identical(dim(x),dim(y)),identical(rownames(x),rownames(y)),identical(is.na(x),is.na(y)))
    finite <- is.finite(x)&is.finite(y)
    if (!any(finite)) return(0)
    err <- max(abs(x[finite]-y[finite])/pmax(1,abs(x[finite])))
    stopifnot(err<1e-8)
    err
}
stopifnot(identical(names(stats),names(obs)))
relative <- distance(stats,obs)
raw <- read.delim(file.path(output,"selected.tsv"),stringsAsFactors=FALSE)
stopifnot(identical(raw$gene,readLines(file.path(ref,"selected-genes.txt"))))
curve.count <- 0L; curve.error <- NA_real_
if (file.exists(file.path(ref,"curves.rds"))) {
    cur <- readRDS(file.path(ref,"curves.rds"))
    tab <- if(file.exists(file.path(output,"scaled-smoothers.tsv"))) "scaled-smoothers.tsv" else "smoothers.tsv"
    y <- read.delim(file.path(output,tab),row.names=1,check.names=FALSE)
    curve.error <- distance(cur,y); curve.count <- length(as.matrix(cur))
    if (tab=="scaled-smoothers.tsv") {
        g <- rownames(cur)[!grepl("^MT|^RPL|^HB|^RPS",rownames(cur))]
        direction <- read.delim(file.path(output,"receiver-directions.tsv"),stringsAsFactors=FALSE)
        first <- as.matrix(cur)[g,1]; last <- as.matrix(cur)[g,ncol(cur)]
        expected <- ifelse(!is.na(last<first) & last<first,"negative","positive")
        stopifnot(identical(direction$gene,g),identical(direction$direction,unname(expected)),
                  identical(direction$missing_endpoint,unname(!is.finite(first)|!is.finite(last))),
                  isTRUE(all.equal(direction$waldStat,stats[g,"waldStat_1"],tolerance=1e-10)),
                  isTRUE(all.equal(direction$pvalue,stats[g,"pvalue_1"],tolerance=1e-10)))
    }
}
write.table(data.frame(statistic_rows=nrow(stats),statistic_columns=ncol(stats),missing_cells=sum(is.na(stats)),
                       statistic_max_scaled_difference=relative,selected_genes=nrow(raw),curve_values=curve.count,
                       curve_max_scaled_difference=curve.error),report,sep="\t",quote=FALSE,row.names=FALSE)
