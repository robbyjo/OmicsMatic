# Original CRAN nn2, using its compiled ANN code and its own neighbor order.
a <- commandArgs(TRUE)
stopifnot(length(a) == 10L)
if (nzchar(a[2])) .libPaths(c(a[2],.libPaths()))
if (!requireNamespace("RANN", quietly=TRUE) || as.character(utils::packageVersion("RANN")) != a[1]) {
    message("SKIP3. Install RANN ",a[1]," and select its Rscript/library.")
    quit(status=3L)
}

run <- function() {
    read_points <- function(path) {
        header <- strsplit(readLines(path,n=1L,warn=FALSE),"\t",fixed=TRUE)[[1]]
        frame <- utils::read.delim(path, colClasses=c("character",rep("numeric",length(header)-1L)),
                       quote="",comment.char="",check.names=FALSE,na.strings=character(),fileEncoding="UTF-8")
        list(id=frame[[1L]], points=as.matrix(frame[-1L]))
    }
    data <- read_points(a[3])
    self <- !nzchar(a[4])
    query <- if (self) data else read_points(a[4])
    k <- as.integer(a[5])
    params <- list(data=data$points,k=k,treetype=a[6],searchtype=a[7],
                   radius=as.numeric(a[8]),eps=as.numeric(a[9]))
    if (!self) params$query <- query$points
    result <- do.call(RANN::nn2,params)
    count <- length(query$id)
    stopifnot(identical(dim(result$nn.idx), c(count,k)), identical(dim(result$nn.dists),c(count,k)))
    expected_sentinel <- sqrt(.Machine$double.xmax)
    empty <- 0
    out <- file(file.path(a[10],"neighbors.tsv"),"w",encoding="UTF-8")
    on.exit(close(out),add=TRUE)
    writeLines("query_id\trank\tindex\tneighbor_id\tdistance",out)
    batch <- max(1L,floor(50000/k))
    for (first in seq(1L,count,by=batch)) {
        rows <- seq(first,min(count,as.double(first)+batch-1L))
        idx <- as.vector(t(result$nn.idx[rows,,drop=FALSE]))
        dist <- as.vector(t(result$nn.dists[rows,,drop=FALSE]))
        stopifnot(all(idx >= 0L & idx <= length(data$id)),all(is.finite(dist)),all(dist >= 0),
                  all(dist[idx == 0L] == expected_sentinel))
        label <- data$id[pmax(1L,idx)]
        label[idx==0L] <- "NA"
        table <- data.frame(query_id=rep(query$id[rows],each=k),rank=rep(seq_len(k),length(rows)),
                            index=idx,neighbor_id=label,distance=sprintf("%.17g",dist),check.names=FALSE)
        utils::write.table(table,file=out,sep="\t",row.names=FALSE,col.names=FALSE,quote=FALSE)
        empty <- empty + sum(idx == 0L)
    }
    settings <- c(R=as.character(getRversion()),RANN=a[1],tree=a[6],search=a[7],radius=a[8],eps=a[9],
                  k=k,data_points=length(data$id),query_points=count,dimensions=ncol(data$points),
                  self_query=self,empty_slots=empty)
    utils::write.table(data.frame(key=names(settings),value=unname(settings)),file=file.path(a[10],"settings.tsv"),
                       sep="\t",quote=FALSE,row.names=FALSE)
    if (empty > 0L) warning(empty," neighbor slots are empty (index 0 and sqrt(DBL_MAX)). Inspect the radius and coordinates.")
}
notes <- character()
tryCatch(withCallingHandlers(run(),warning=function(w) notes <<- unique(c(notes,conditionMessage(w)))),
         error=function(e) {message("FAIL2. ",conditionMessage(e)); quit(status=2L)})
if (length(notes)) writeLines(gsub("[\r\n]+"," ",notes),file.path(a[10],"source-warnings.txt"))
