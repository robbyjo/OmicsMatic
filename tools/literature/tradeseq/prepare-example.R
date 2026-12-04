# From tradeSeq 1.16.0's distributed mouse bone marrow counts and Slingshot curves.
suppressPackageStartupMessages(library(tradeSeq))
stopifnot(as.character(packageVersion("tradeSeq"))=="1.16.0")
data(countMatrix,package="tradeSeq"); data(crv,package="tradeSeq")
time <- slingshot::slingPseudotime(crv,na=FALSE); weights <- slingshot::slingCurveWeights(crv)
stopifnot(identical(rownames(time),colnames(countMatrix)))
write.case <- function(path,counts,t,w) {
    stopifnot(dir.create(path),identical(colnames(counts),rownames(t)),identical(rownames(t),rownames(w)))
    Matrix::writeMM(counts,file.path(path,"counts.mtx"))
    writeLines(rownames(counts),file.path(path,"genes.txt")); writeLines(colnames(counts),file.path(path,"cells.txt"))
    for (nm in c("time","weights")) {
        x <- if (nm=="time") t else w
        write.table(data.frame(cell=rownames(x),x,check.names=FALSE),file.path(path,paste0(nm,".tsv")),
                    row.names=FALSE,quote=FALSE,sep="\t")
    }
}
# Spread cells across the original ordering and retain the 120 most abundant example genes.
genes <- head(order(Matrix::rowSums(countMatrix),decreasing=TRUE),120L)
cells <- seq(1L,ncol(countMatrix),by=4L)
write.case("trajectory",countMatrix[genes,cells],time[cells,,drop=FALSE],weights[cells,,drop=FALSE])
cells <- which(weights[,1]>0.99)[seq(1L,sum(weights[,1]>0.99),by=2L)]
single <- time[cells,1,drop=FALSE]
write.case("axis",countMatrix[genes,cells],single,matrix(1,nrow(single),1L,dimnames=dimnames(single)))
