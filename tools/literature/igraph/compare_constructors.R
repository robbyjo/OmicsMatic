# Compare native graph tables with the original release on deliberately small synthetic inputs.
# Rscript --vanilla compare_constructors.R VERSION /private/R/library /path/adapter.jar NEW_DIRECTORY
args <- commandArgs(trailingOnly=TRUE)
stopifnot(length(args)==4L, args[1] %in% c("1.2.7","2.0.3","2.1.4"))
.libPaths(c(normalizePath(args[2]), .libPaths()))
suppressPackageStartupMessages(library(igraph))
stopifnot(as.character(packageVersion("igraph"))==args[1])
jar <- normalizePath(args[3])
stopifnot(dir.create(args[4], showWarnings=FALSE))
setwd(args[4])

escaped <- function(x) {
  x <- as.character(x)
  x <- gsub("\\","\\\\",x,fixed=TRUE)
  x <- gsub("\t","\\t",x,fixed=TRUE)
  x <- gsub("\r","\\r",x,fixed=TRUE)
  x <- gsub("\n","\\n",x,fixed=TRUE)
  x[is.na(x)] <- "\\N"
  x
}
save_table <- function(x,path) {
  lines <- paste(names(x),collapse="\t")
  if (nrow(x)) lines <- c(lines,do.call(paste,c(unname(lapply(x,escaped)),sep="\t")))
  writeBin(charToRaw(enc2utf8(paste0(paste(lines,collapse="\n"),"\n"))),path)
}
checks <- list()
run_case <- function(label,command,get_graph,loops=TRUE,expected_error=FALSE) {
  dir.create(label)
  original <- tryCatch(get_graph(),error=identity)
  native <- file.path(label,"native")
  log <- file.path(label,"native.log")
  status <- system2("java",c("-Xmx512m","-jar",shQuote(jar),"igraph",command,"--out",shQuote(native)),stdout=log,stderr=log)
  if (expected_error) {
    stopifnot(inherits(original,"error"),status==2L,!file.exists(native))
  } else {
    stopifnot(!inherits(original,"error"),status==0L)
    vertices <- as_data_frame(original,what="vertices")
    vertices <- vertices[,c("name",setdiff(names(vertices),"name")),drop=FALSE]
    edges <- as_data_frame(original,what="edges")
    degrees <- data.frame(name=V(original)$name,
                          "in"=unname(degree(original,mode="in",loops=loops)),
                          "out"=unname(degree(original,mode="out",loops=loops)),
                          all=unname(degree(original,mode="all",loops=loops)),check.names=FALSE)
    tables <- list(vertices=vertices,edges=edges,degree=degrees)
    for (name in names(tables)) {
      direct <- file.path(label,paste0("original-",name,".tsv"))
      save_table(tables[[name]],direct)
      packaged <- file.path(native,paste0(name,".tsv"))
      stopifnot(identical(readBin(direct, "raw", n=file.size(direct)), readBin(packaged, "raw", n=file.size(packaged))))
    }
  }
  checks[[label]] <<- if (expected_error) "original error and fail-closed Java result" else "three tables identical"
}

if (args[1]=="1.2.7") {
  m <- matrix(c(-2,0,0,1.3,2,0,3,1.3,0),3,dimnames=list(c("r2","r1","isolated"),c("c2","c1","c3")))
  save_matrix <- function(x,path) save_table(data.frame(name=rownames(x),x,check.names=FALSE),path)
  save_matrix(m,"inc.tsv")
  incidence_case <- function(label,weighted,directed,mode,cutoff=NULL,strict=FALSE) {
    cmd <- c("incidence","--matrix","inc.tsv","--mode",if(weighted)"weighted" else "binary",
             "--directed",tolower(directed),"--direction",mode)
    if (!is.null(cutoff)) cmd <- c(cmd,"--min-weight",as.character(cutoff),"--threshold",if(strict)"strict" else "inclusive")
    run_case(label,cmd,function() {
      g <- graph_from_incidence_matrix(m,directed=directed,mode=mode,weighted=if(weighted)TRUE else NULL)
      if (!is.null(cutoff)) {
        below <- if (strict) E(g)$weight <= cutoff else E(g)$weight < cutoff
        g <- delete_edges(g,which(below))
      }
      g
    },expected_error=weighted && directed && mode=="all")
  }
  incidence_case("weighted-undirected",TRUE,FALSE,"all")
  incidence_case("weighted-out",TRUE,TRUE,"out")
  incidence_case("weighted-in",TRUE,TRUE,"in")
  incidence_case("weighted-inclusive",TRUE,FALSE,"all",1.3)
  incidence_case("weighted-strict",TRUE,FALSE,"all",1.3,TRUE)
  incidence_case("binary-reciprocal",FALSE,TRUE,"all")
  incidence_case("binary-undirected",FALSE,FALSE,"all")
  incidence_case("weighted-reciprocal-failure",TRUE,TRUE,"all")
  one <- m[1,1,drop=FALSE]; save_matrix(one,"one.tsv")
  run_case("weighted-reciprocal-single",c("incidence","--matrix","one.tsv","--mode","weighted","--directed","true"),
           function() graph_from_incidence_matrix(one,directed=TRUE,mode="all",weighted=TRUE))
} else {
  d <- data.frame(from=c("b","b","a","c"),to=c("a","a","a","c"),weight=c(3,2,1,0),label=c("x\ty",NA,"","\\N"),check.names=FALSE)
  v <- data.frame(name=c("c","a","b","isolated"),label=c(NA,"line\nbreak","\\N",""),check.names=FALSE)
  save_table(d,"edges.tsv");save_table(v,"vertices.tsv")
  for (directed in c(TRUE,FALSE)) for (keep_loops in c(TRUE,FALSE)) {
    run_case(paste("explicit",directed,keep_loops,sep="-"),c("edges","--edges","edges.tsv","--vertices","vertices.tsv",
             "--directed",tolower(directed),"--loops",tolower(keep_loops)),function() graph_from_data_frame(d,directed=directed,vertices=v),loops=keep_loops)
  }
  run_case("pruned-inferred",c("edges","--edges","edges.tsv","--directed","true","--min-weight","2","--threshold","strict"),function() {
    g <- graph_from_data_frame(d,directed=TRUE); delete_edges(g,which(E(g)$weight <= 2))
  })
  missing <- d;missing$from[2] <- NA; save_table(missing,"missing.tsv")
  run_case("missing",c("edges","--edges","missing.tsv","--directed","true"),function() suppressWarnings(graph_from_data_frame(missing)))
}
write.table(data.frame(case=names(checks),status=unlist(checks,use.names=FALSE)),"checks.tsv",sep="\t",row.names=FALSE,quote=FALSE)
