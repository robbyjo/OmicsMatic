#!/usr/bin/env Rscript
# Create independent, synthetic comparison tables with an installed GeneOverlap.
# R_LIBS_USER=/path/to/library Rscript --vanilla native_oracle.R NEW_DIRECTORY
suppressPackageStartupMessages(library(GeneOverlap))
args <- commandArgs(trailingOnly=TRUE)
stopifnot(length(args) == 1L, !file.exists(args[1L]), dir.create(args[1L]))
options(digits=17, warn=1)
out <- args[1L]
write_tsv <- function(rows, file) {
    write.table(rows, file.path(out, file), sep="\t", quote=FALSE,
                row.names=FALSE, na="NA")
}
format_number <- function(x) sprintf("%.17g", x)
cases <- list()
add <- function(id, a, b, n) {
    cases[[length(cases) + 1L]] <<- list(id=id, a=a, b=b, n=n)
}
from_counts <- function(id, neither, onlyA, onlyB, both) {
    # String IDs keep count-only fixtures independent of any identifier database.
    ids <- function(prefix, n) if (n == 0L) character() else paste0(prefix, seq_len(n))
    common <- ids("C", both)
    add(id, c(common, ids("A", onlyA)), c(common, ids("B", onlyB)),
        neither + onlyA + onlyB + both)
}
for (n in 0:7) {
    for (a in 0:n) for (b in 0:(n-a)) for (c in 0:(n-a-b)) {
        from_counts(paste("small",n,a,b,c,sep="_"), a,b,c,n-a-b-c)
    }
}
for (i in 1:80) {
    from_counts(paste0("wide_",i), 83*i, (31*i) %% 79L, (29*i) %% 83L, (7*i) %% 37L)
}
from_counts("underflow",50000L,20L,20L,2000L)
from_counts("sparse_large_universe",2147483500,17L,11L,3L)
add("ordered", c("B",NA,"a","", "NA","B","X","Ω"), c("Ω","X","Z","a","NA",NA,""), 74L)
add("invalid_small", c("a","b"), c("c","b"), 2L)
add("invalid_negative", NULL, NULL, -1L)
add("all_missing", c(NA_character_,NA_character_), NULL, 0L)
# Encode data and labels independently of TSV's NA representation. A line starting
# with an underscore gives hexadecimal UTF-8 bytes; a period marks actual R NA.
token <- function(v) {
    if (is.na(v)) return(".")
    paste0("_", paste(as.character(charToRaw(enc2utf8(v))),collapse=""))
}
vec <- function(v) paste(vapply(v,token,""),collapse=",")
keys <- function(...) data.frame(..., check.names=FALSE, stringsAsFactors=FALSE)
inputs <- do.call(rbind, lapply(cases, function(t)
    keys(case=t$id, a=vec(t$a), b=vec(t$b), genome=t$n)))
write_tsv(inputs, "fixtures.tsv")
pair <- function(t) {
    x <- tryCatch(testGeneOverlap(newGeneOverlap(t$a,t$b,genome.size=t$n)),
                  error=function(e) structure(conditionMessage(e),class="failed"))
    if (inherits(x,"failed")) {
        return(c(case=t$id,status="error",error=as.character(x),rep("",12L)))
    }
    m <- getContbl(x)
    c(case=t$id,status="tested",error="",sizeA=length(getListA(x)),
      sizeB=length(getListB(x)),intersect=vec(getIntersection(x)),
      union=vec(getUnion(x)),neither=m[1,1],onlyA=m[1,2],onlyB=m[2,1],both=m[2,2],
      jaccard=format_number(getJaccard(x)),odds=format_number(getOddsRatio(x)),
      p=format_number(getPval(x)),tested=getTested(x))
}
results <- t(vapply(cases,pair,character(15)))
colnames(results) <- c("case","status","error","sizeA","sizeB","intersection",
                       "union","neither","onlyA","onlyB","both","jaccard","odds","p","tested")
write_tsv(results,"reference.tsv")
# sapply in getMatrix simplifies a one-row result to a named vector.
matrix_sets <- list(a=c("x","z"),b="t",c=c("x","t"),d=NULL)
matrix_cases <- list(self=list(matrix_sets,list()), rectangular=list(matrix_sets,list(E="x",F=NULL)),
                     one_row=list(matrix_sets[1],list(E="x",F=NULL)),
                     one_column=list(matrix_sets,list(E="x")))
matrix_rows <- list()
for (key in names(matrix_cases)) {
    args <- matrix_cases[[key]]
    x <- try(newGOM(args[[1L]],args[[2L]],genome.size=19L),silent=TRUE)
    if (inherits(x,"try-error")) next
    for (field in c("pval","odds.ratio","intersection","union","Jaccard")) {
        z <- getMatrix(x,field)
        matrix_rows[[length(matrix_rows)+1L]] <- data.frame(case=key,field=field,
            shape=if(is.null(dim(z))) "vector" else paste(dim(z),collapse="x"),
            values=paste(format_number(as.numeric(z)),collapse=","))
    }
}
if(length(matrix_rows)) write_tsv(do.call(rbind,matrix_rows), "matrix-reference.tsv")
writeLines(c(R.version.string, as.character(packageVersion("GeneOverlap"))),
           file.path(out,"runtime.txt"))

# Matrix with exact zero P values, equal P values, empty sets and masked self cells.
red <- paste0("X",seq_len(400))
mixed <- c(red[1:40],paste0("Y",seq_len(20)))
extra <- paste0("Z",seq_len(25))
a <- list(A=red,B=red,C=mixed,D=mixed,E=extra,F=character())
b <- list(G=red,H=red,I=mixed,J=character(),K=extra)
save_sets <- function(x,path) {
    rows <- lapply(names(x),function(k) {
        ids <- x[[k]]
        if(length(ids)) data.frame(set=k,gene=ids,missing=FALSE)
        else data.frame(set=k,gene="",missing=TRUE)
    })
    write_tsv(do.call(rbind,rows),path)
}
save_sets(a,"sets-a.tsv")
save_sets(b,"sets-b.tsv")
for (kind in c("rect","self")) {
    z <- try(newGOM(a,if(kind=="self") list() else b,genome.size=50000L),silent=TRUE)
    if(inherits(z,"try-error")) next
    fields <- c("pval","odds.ratio","intersection","union","Jaccard")
    p <- getMatrix(z,"pval")
    write_matrix <- function(v,suffix) {
        d <- data.frame(set_a=rownames(v),check.names=FALSE)
        for (j in seq_len(ncol(v))) d[[colnames(v)[j]]] <- format_number(v[,j])
        write_tsv(d,paste0(kind,"-",suffix,".tsv"))
    }
    for (field in fields) write_matrix(getMatrix(z,field),field)
    include <- if(kind=="self") upper.tri(p,diag=TRUE) else matrix(TRUE,nrow(p),ncol(p))
    for (method in p.adjust.methods) {
        q <- p
        q[include] <- p.adjust(p[include],method)
        write_matrix(q,paste0("adj-",method))
    }
}
