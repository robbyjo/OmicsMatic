# Independent direct reference. Every successful table comes from the installed RANN package.
a <- commandArgs(TRUE)
stopifnot(length(a)==2L, as.character(packageVersion("RANN"))==a[1], dir.create(a[2]))
root <- normalizePath(a[2])
set.seed(1731)
write_points <- function(file, x, labels) {
    x <- as.matrix(x)
    colnames(x) <- paste0("axis",seq_len(ncol(x)))
    df <- data.frame(id=labels,x,check.names=FALSE)
    write.table(df,file.path(root,paste0(file,".tsv")),sep="\t",quote=FALSE,row.names=FALSE)
}
write_points("random",matrix(sample.int(201L,512L*7L,replace=TRUE)-101L,ncol=7L)/10,
             c("001","NA","quoted' A",paste0("data ",4:512)))
write_points("queries",matrix(sample.int(161L,93L*7L,replace=TRUE)-81L,ncol=7L)/10,
             paste0("query-",seq_len(93L)))
write_points("cross",rbind(c(0,0),c(1,0),c(-1,0),c(0,1),c(0,-1),c(2,0)),LETTERS[1:6])
write_points("cross-q",rbind(c(0,0),c(100,100),c(2,0)),c("origin","far","two"))
write_points("duplicates",matrix(c(0,0,1,2,3,3),ncol=1),paste0("d",1:6))
write_points("line-q",matrix(c(0,3,1.5),ncol=1),c("left","right","mid"))
write_points("singleton",matrix(4,ncol=1),"one")
read_points <- function(name) {
    f <- file.path(root,paste0(name,".tsv"))
    h <- strsplit(readLines(f,n=1),"\t",fixed=TRUE)[[1]]
    d <- read.delim(f,quote="",comment.char="",check.names=FALSE,colClasses=c("character",rep("numeric",length(h)-1)),
                    na.strings=character())
    list(id=d$id,x=as.matrix(d[-1]))
}
cases <- list()
direct <- function(name,data,query="",k=NA_integer_,tree="kd",search="standard",eps=0,radius=0) {
    x <- read_points(data); q <- if (nzchar(query)) read_points(query) else x
    params <- list(data=x$x, treetype=tree, searchtype=search, eps=eps, radius=radius)
    if (nzchar(query)) params$query <- q$x
    if (!is.na(k)) params$k <- k
    r <- do.call(RANN::nn2,params)
    k_actual <- ncol(r$nn.idx)
    i <- as.vector(t(r$nn.idx))
    d <- as.vector(t(r$nn.dists))
    labels <- rep("NA",length(i))
    labels[i>0L] <- x$id[i[i>0L]]
    output <- data.frame(query_id=rep(q$id,each=k_actual),rank=rep(seq_len(k_actual),length(q$id)),
                         index=i,neighbor_id=labels,distance=sprintf("%.17g",d))
    write.table(output,file.path(root,paste0(name,".tsv")),sep="\t",quote=FALSE,row.names=FALSE)
    cases[[name]] <<- data.frame(name=name,data=data,query=query,k=if(is.na(k)) "" else as.character(k),
                                 tree=tree,search=search,eps=eps,radius=radius,query_count=length(q$id),
                                 neighbors=k_actual,empty=sum(i==0L))
}
for (tree in c("kd","bd")) for (search in c("standard","priority","radius")) for (eps in c(0,1.25)) {
    radius <- if (search=="radius") 11 else 0
    direct(paste("random",tree,search,eps,sep="-"),"random","queries",8L,tree,search,eps,radius)
}
for (tree in c("kd","bd")) for (search in c("standard","priority","radius")) {
    direct(paste("ties",tree,search,sep="-"),"cross","cross-q",6L,tree,search,0,1)
}
direct("exact-boundary","cross","cross-q",6L,"kd","radius",0,1)
direct("default-self","cross")
direct("default-10","random")
direct("duplicate-self","duplicates")
direct("duplicate-zero","duplicates","line-q",6L,"kd","radius",0,0)
direct("singleton-self","singleton")
write.table(do.call(rbind,cases),file.path(root,"cases.tsv"),sep="\t",quote=FALSE,row.names=FALSE)
