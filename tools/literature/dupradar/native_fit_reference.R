# Demonstrate each exact dupRadar::duprateExpFit behavior on the original R package.
# Arguments are the existing dupRadar/Rsubread library, output directory and a release label.
a <- commandArgs(TRUE)
stopifnot(length(a) == 3L)
.libPaths(c(normalizePath(a[1]), .libPaths()))
suppressPackageStartupMessages(library(dupRadar))
options(digits=17)
dir.create(a[2], recursive=TRUE, showWarnings=FALSE)
data(dupRadar_examples)
vectors <- list(
    ordinary=list(c(.1,1,5,10,100,1000,0), c(0,.05,.5,.2,.85,1,NaN)),
    constant=list(rep(1,4), c(0,.25,.5,1)), one=list(1,.4),
    separation=list(10^c(-2,-1,-.01,.01,1,2), c(0,0,0,1,1,1)),
    noduplicates=list(c(.01,1,100), rep(0,3)), duplicates=list(c(.01,1,100), rep(1,3)),
    undefined=list(c(0,0), c(NaN, NaN)), invalid=list(c(0,1), c(.3,.4)))
cases <- lapply(vectors, function(v) data.frame(ID=paste0("g",seq_along(v[[1]])),RPK=v[[1]],dupRate=v[[2]]))
for (n in names(dupRadar_examples)) cases[[n]] <- dupRadar_examples[[n]][c("ID","RPK","dupRate")]
write_tsv <- function(x, name) {
    for (k in names(x)) if (is.double(x[[k]])) {
        v <- x[[k]]; ok <- is.finite(v); x[[k]] <- as.character(v)
        x[[k]][ok] <- sprintf("%.17g", v[ok])
    }
    write.table(x,name,sep="\t",row.names=FALSE,quote=FALSE,na="NA")
}
for (n in names(cases)) {
    dest <- file.path(a[2], paste0(a[3], "-", n)); dir.create(dest)
    x <- cases[[n]]
    write_tsv(x, file.path(dest,"input.tsv"))
    # Fit the precise serialized inputs supplied to Java as well as R's original objects.
    x <- read.delim(file.path(dest,"input.tsv"),check.names=FALSE,stringsAsFactors=FALSE)
    f <- try(dupRadar::duprateExpFit(x), silent=TRUE)
    if (inherits(f,"try-error")) {
        writeLines("UNESTIMABLE", file.path(dest,"status.txt"))
    } else {
        m <- f$glm
        used <- if (length(m$na.action)) seq_len(nrow(x))[-as.integer(m$na.action)] else seq_len(nrow(x))
        write_tsv(data.frame(genes_total=nrow(x), genes_used=length(used), rank=m$rank,
            iterations=m$iter, converged=m$converged, log_intercept=unname(coef(m)[1]),
            log_slope=unname(coef(m)[2]), intercept=unname(f$intercept), slope=unname(f$slope),
            deviance=m$deviance), file.path(dest,"reference-fit.tsv"))
        write_tsv(data.frame(input_row=used, ID=x$ID[used], log10_RPK=log10(x$RPK[used]),
            dupRate=x$dupRate[used], fitted=as.numeric(fitted(m))), file.path(dest,"reference-fitted.tsv"))
        writeLines("ESTIMATED",file.path(dest,"status.txt"))
    }
}
writeLines(as.character(packageVersion("dupRadar")),file.path(a[2],paste0(a[3],"-version.txt")))
