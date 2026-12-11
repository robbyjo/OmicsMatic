# Exercise equal limits and an empty rectangle on a real study ROI.
args <- commandArgs(trailingOnly=TRUE)
stopifnot(length(args)==2L,!dir.exists(args[2]))
dir.create(args[2],recursive=TRUE)
suppressPackageStartupMessages(library(cytomapper))
obj <- readRDS(args[[1]])
roi <- "P007_9"
obj <- obj[,as.character(obj$ID)==roi]
stopifnot(ncol(obj)==2944L)
markers <- c("CD11c","CD8a")
values <- as.matrix(assay(obj, "exprs")[markers,,drop=FALSE])
x <- values[1,]; y <- values[2,]
rectangles <- list(equality=c(x[1],x[1],y[1],y[1]),
                   empty=c(max(x)+1,max(x)+2,max(y)+1,max(y)+2))
write_tsv <- function(data,name)write.table(data,file.path(args[2],name),sep="\t",quote=FALSE,row.names=FALSE)
bounds <- list()
for (case in names(rectangles)) {
    q <- as.numeric(rectangles[[case]])
    brush <- list(xmin=q[1],xmax=q[2],ymin=q[3],ymax=q[4],
                  mapping=list(x=markers[1],y=markers[2]),direction="xy")
    state <- shiny::reactiveValues(object1=obj)
    gated <- shiny::isolate({
        getFromNamespace(".brushObject","cytomapper")(
            list(assay="exprs",sample=roi,plot_brush1=brush),NULL,state,1L)
        state$object2
    })
    chosen <- if (is.null(gated)) character(0) else colnames(gated)
    expected <- x>=q[1] & x<=q[2] & y>=q[3] & y<=q[4]
    stopifnot(identical(chosen,colnames(obj)[expected]))
    if (case=="equality") stopifnot(sum(expected)>0,expected[1])
    if (case=="empty") stopifnot(sum(expected)==0,is.null(gated))
    write_tsv(data.frame(cell_id=colnames(obj),x=x,y=y,selected=unname(expected)),paste0("gate-",case,".tsv"))
    bounds[[case]] <- data.frame(case=case,roi=roi,x_marker=markers[1],y_marker=markers[2],
                                 xmin=sprintf("%.17g",q[1]),xmax=sprintf("%.17g",q[2]),
                                 ymin=sprintf("%.17g",q[3]),ymax=sprintf("%.17g",q[4]),
                                 cells=length(expected),selected=sum(expected))
}
write_tsv(do.call(rbind,bounds),"gate-bounds.tsv")
