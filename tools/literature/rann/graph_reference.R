# Check weighted edges, loops, multiplicities and degrees with original RANN and igraph.
args <- commandArgs(trailingOnly=TRUE)
stopifnot(length(args)==4)
jar <- normalizePath(args[1]); lib <- normalizePath(args[2]); out <- normalizePath(args[3])
.libPaths(c(lib,.libPaths()))
stopifnot(as.character(packageVersion("RANN"))=="2.6.2",
          strsplit(system2("sha256sum",jar,stdout=TRUE)," ",fixed=TRUE)[[1]][1]==args[4])
x <- data.frame(id=LETTERS[1:5], x=c(0,0,150,150,2000), y=c(0,0,200,451,2000))
points <- file.path(out,"points.tsv")
write.table(x,points,sep="\t",row.names=FALSE,quote=FALSE)
run <- function(opts) stopifnot(system2("java",c("-jar",jar,"rann",opts))==0)
nn <- file.path(out,"original")
run(c("nn2-original","--data",points,"--k","5","--version","2.6.2","--r-library",lib,"--out",nn))
direct <- RANN::nn2(x[,c("x","y")],k=5)
raw <- data.frame(from=rep(x$id,each=5),to=x$id[as.vector(t(direct$nn.idx))],weight=as.vector(t(direct$nn.dists)))
stopifnot(any(raw$weight==250),any(raw$weight>250))
results <- list()
for (self in c("drop","keep")) for (reciprocal in c("collapse","keep")) {
    tag <- paste(self,reciprocal,sep="-")
    dest <- file.path(out,tag)
    run(c("graph","--data",points,"--neighbors",file.path(nn,"neighbors.tsv"),"--self",self,
          "--reciprocal",reciprocal,"--max-distance","250","--out",dest))
    e <- raw[raw$weight<=250 & (self=="keep" | raw$from!=raw$to),]
    if (reciprocal=="collapse") e <- e[!duplicated(data.frame(lo=pmin(e$from,e$to),hi=pmax(e$from,e$to))),]
    g <- igraph::graph_from_data_frame(e,directed=FALSE,vertices=x$id)
    want <- igraph::as_data_frame(g,what="edges")
    got <- read.delim(file.path(dest,"edges.tsv"),check.names=FALSE)
    deg <- read.delim(file.path(dest,"degree.tsv"),check.names=FALSE)
    stopifnot(identical(got$from,want$from),identical(got$to,want$to),
              identical(as.numeric(got$weight),as.numeric(want$weight)),identical(deg$name,x$id),
              identical(as.numeric(deg$all),as.numeric(igraph::degree(g,loops=TRUE))))
    results[[tag]] <- data.frame(self=self,reciprocal=reciprocal,vertices=igraph::vcount(g),
                                 edges=igraph::ecount(g),loops=sum(igraph::which_loop(g)),degree_sum=sum(deg$all))
}
write.table(do.call(rbind,results),file.path(out,"checked.tsv"),quote=FALSE,row.names=FALSE,sep="\t")
cat("RANN",as.character(packageVersion("RANN")),"igraph",as.character(packageVersion("igraph")),"all graph checks passed\n")
