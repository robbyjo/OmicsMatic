# Independent direct calculation for the R021 heatmap, with the archived default.
load_function <- function(path, name) {
    expr <- parse(path)
    selected <- vapply(expr, function(e)
        is.call(e) && identical(e[[1L]], as.name("<-")) && identical(e[[2L]],as.name(name)),
        logical(1L))
    stopifnot(sum(selected)==1)
    eval(expr[[which(selected)]],envir=globalenv())
}
load_function("parameters.R",".get_parameters")
load_function("seriate_spectral.R","seriate_dist_spectral")

a <- read.delim("raw.tsv",row.names=1,check.names=FALSE)
meta <- read.delim("times.tsv",colClasses=c("character","numeric"))
x <- meta$pseudotime[match(colnames(a),meta$cell)]
stopifnot(all(is.finite(x)))
cols <- order(x)
curve <- t(apply(a,1,function(y) predict(smooth.spline(x,y,df=12),x[cols])$y))
colnames(curve) <- names(a)[cols]
options(digits=17)
write.table(curve,"reference.tsv",sep="\t",col.names=NA,quote=FALSE)
euclidean <- dist(curve)
legacy <- seriate_dist_spectral(euclidean)
current <- seriation::get_order(seriation::seriate(euclidean,method="Spectral"))
stopifnot(all(as.integer(legacy)==as.integer(current)))
olo <- seriation::get_order(seriation::seriate(euclidean,method="OLO"))
writeLines(rownames(a)[legacy],"spectral.txt")
writeLines(rownames(a)[olo],"olo.txt")
writeLines(c(R.version.string,as.character(packageVersion("seriation"))),"versions.txt")
