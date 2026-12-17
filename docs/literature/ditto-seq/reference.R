# P040 dittoSeq comparisons on prepared metadata vectors and a stored embedding.
args <- commandArgs(trailingOnly=TRUE)
stopifnot(length(args) == 2)
invisible(Sys.setlocale("LC_COLLATE","C"))
RNGkind(kind="Mersenne-Twister",sample.kind="Rejection")
for (file in c("utils-getters.R","utils-data-edit.R","dittoBarPlot.R",
               "DittoScatterPlot.R","DittoDimPlot.R","dittoColors.R")) {
    source(file.path(args[1],file), local=TRUE, encoding="UTF-8")
}
setwd(args[2])
d <- read.delim("cells.tsv",colClasses="character",check.names=FALSE,na.strings=character())
# Exercise dittoSeq's legacy name accessor with a minimal container and direct vectors.
setClass("NameContainer",slots=c(cell.names="character"))
obj <- new("NameContainer",cell.names=d$cell)
save_table <- function(x,file) write.table(x,file,sep="\t",row.names=FALSE,quote=FALSE)
for (name in c("Group","Location")) {
    by <- if (name == "Group") "Location" else "Group"
    out <- .dittoBarPlot_data_gather(obj,d[[name]],d[[by]],NULL,NULL,
        NULL,NULL,NULL,NULL,FALSE,FALSE,FALSE,FALSE)
    save_table(out,paste0(name,"-reference.tsv"))
}
m <- as.matrix(data.frame(UMAP1=as.numeric(d$UMAP1),UMAP2=as.numeric(d$UMAP2)))
x <- .extract_Reduced_Dim(m,1,obj)
y <- .extract_Reduced_Dim(m,2,obj)
for (name in c("celltype_level2","Patient.ID","Location")) {
    all_data <- .scatter_data_gather(obj,NULL,x$embeddings,y$embeddings,d[[name]],
        NULL,NULL,NULL,"col",NULL,NULL,NULL,NULL,NULL,NULL,NULL,NULL,NULL,NULL,NULL,NULL)
    Target_data <- all_data$Target_data
    # Evaluate the unchanged draw-order conditional from dittoScatterPlot.
    order <- if (name=="celltype_level2") "unordered" else "randomize"
    exprs <- as.list(body(dittoScatterPlot))
    selected <- Filter(function(e) is.call(e) && identical(e[[1]],as.name("if")) &&
        grepl("sample(nrow(Target_data))",paste(deparse(e),collapse=" "),fixed=TRUE), exprs)
    stopifnot(length(selected)==1)
    set.seed(121)
    eval(selected[[1]])
    save_table(data.frame(cell=rownames(Target_data),Target_data),
               paste0(name,"-points.tsv"))
}
save_table(data.frame(hex=dittoColors(reps=1)),"colors.tsv")
