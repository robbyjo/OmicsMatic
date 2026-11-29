# Capture complete authored populations from unchanged original scDblFinder1.23.4.
# No function is replaced and no original namespace is modified.
args <- commandArgs(TRUE)
out <- args[1L]
stopifnot(dir.create(out), as.character(getRversion()) == "4.4.3")
library(scDblFinder)
library(jsonlite)
stopifnot(as.character(packageVersion("scDblFinder")) == "1.23.4")
source(args[3L])
guard <- original_namespace_guard(args[2L],out)
set.seed(9341234L)
original <- function(n) get(n, asNamespace("scDblFinder"), inherits=FALSE)
write.population <- function(name, records) {
    values <- c(length(records), unlist(records, use.names=FALSE))
    con <- file(file.path(out, paste0(name, ".f64")), "wb")
    writeBin(as.double(values), con, size=8, endian="little")
    close(con)
    list(records=length(records), binary_doubles=length(values),
         bytes=file.info(file.path(out, paste0(name, ".f64")))$size,
         md5=unname(tools::md5sum(file.path(out, paste0(name, ".f64")))))
}

thresholds <- list()
add.threshold <- function(real, scores, threshold, expectedFN, expected) {
    values <- c(original(".FNR")(real,scores,threshold,expectedFN),
                original(".FDR")(real,scores,threshold),
                original(".FPR")(real,scores,threshold),
                original(".prop.dev")(real,scores,expected,threshold))
    thresholds[[length(thresholds)+1L]] <<-
        c(length(real),threshold,expectedFN,length(expected),
          as.numeric(real),scores,expected,values)
}
add.threshold(logical(),numeric(),.5,0,0)
add.threshold(TRUE,.5,.5,0,0)
add.threshold(FALSE,.5,.5,0,0)
add.threshold(c(TRUE,FALSE,TRUE,FALSE),c(.5,.5,.25,.75),.5,0,c(0,2))
add.threshold(c(TRUE,FALSE,TRUE,FALSE),c(.5,.5,.25,.75),.5,4,c(1,3))
add.threshold(c(TRUE,FALSE),c(.5,.5),2,-.5,c(0,1,4))
add.threshold(c(TRUE,FALSE),c(.5,.5),-1,0,c(1,1))
for(i in seq_len(320L)) {
    n <- sample.int(120L,1L)
    real <- sample(c(TRUE,FALSE),n,replace=TRUE)
    scores <- round(runif(n),2)
    threshold <- if(i%%2L==0L) sample(scores,1L) else runif(1)
    add.threshold(real,scores,threshold,sample(c(0,.5,1,5),1L),
                  sort(sample(0:n,sample.int(3L,1L),replace=TRUE)))
}

counts <- list()
add.counts <- function(sizes, rate, per1k, heterotypic) {
    # Explicit factor levels preserve the declared cluster order. Every cell
    # from this authored complete population enters the original function.
    labels <- as.character(seq_along(sizes)-1L)
    clusters <- factor(rep(labels,sizes),levels=labels)
    result <- getExpectedDoublets(clusters,rate,heterotypic,per1k)
    if(length(sizes)==1L) {
        pairs <- c(0,0,as.numeric(result))
    } else {
        ids <- lapply(strsplit(names(result),"+",fixed=TRUE),as.numeric)
        pairs <- unlist(lapply(seq_along(result),function(i)
                         c(ids[[i]],as.numeric(result[i]))),use.names=FALSE)
    }
    counts[[length(counts)+1L]] <<- c(length(sizes),
        if(is.null(rate))NaN else rate,per1k,as.numeric(heterotypic),sizes,
        propHomotypic(clusters),length(result),pairs)
}
for(heterotypic in c(TRUE,FALSE)) {
    add.counts(10,NULL,.008,heterotypic)
    add.counts(c(2,3),.1,.008,heterotypic)
    add.counts(c(3,7,11),NULL,.008,heterotypic)
    add.counts(c(150000,201737),NULL,.008,heterotypic)
    add.counts(c(1,1,1),0,0,heterotypic)
}
for(i in seq_len(220L))
    add.counts(sample.int(1500,sample.int(12,1L),replace=TRUE),
               if(i%%2L==0L)NULL else runif(1),.008,i%%3L!=0L)

global <- list()
add.global <- function(sizes, rates, per1k) {
    labels <- paste0("sample",seq_along(sizes))
    sample.ids <- factor(rep(labels,sizes+1L),levels=labels)
    origin <- unlist(lapply(sizes,function(n)c(rep("real",n),"artificial")))
    d <- data.frame(sample=sample.ids,src=origin)
    result <- original(".gdbr")(d,rates,per1k)
    global[[length(global)+1L]] <<- c(length(sizes),
        if(is.null(rates))-1 else length(rates),per1k,sizes,rates,result)
}
add.global(c(100,900),NULL,.008)
add.global(c(100,900),c(.01,.2),.008)
add.global(c(100,900),.05,.008)
add.global(c(0,100,0),NULL,.008)
add.global(c(0,0),.05,.008)
for(i in seq_len(200L)) {
    sizes <- sample(0:2500,sample.int(8L,1L),replace=TRUE)
    if(sum(sizes)==0L) sizes[1L] <- 1L
    rates <- if(i%%3L==0L)NULL else if(i%%3L==1L)runif(1L) else runif(length(sizes))
    add.global(sizes,rates,.008)
}

neighbors <- list()
add.neighbors <- function(n,k) {
    result <- original(".defaultKnnKs")(k,n)
    neighbors[[length(neighbors)+1L]] <<- c(n,if(is.null(k))-1 else length(k),
                                             k,length(result),result)
}
for(n in c(0:80,100,1000,10000,100000,351737,.Machine$integer.max)) {
    add.neighbors(n,NULL)
    add.neighbors(n,integer())
    add.neighbors(n,c(25L,3L,10L,3L,1L,1000L))
}
for(i in seq_len(160L))
    add.neighbors(sample.int(100000L,1L),sample.int(1000L,15L,replace=TRUE))

pins <- list(thresholds=write.population("thresholds",thresholds),
             cluster_counts=write.population("cluster-counts",counts),
             global_rates=write.population("global-rates",global),
             neighbors=write.population("neighbors",neighbors))
functions <- c(".FNR",".FDR",".FPR",".prop.dev","getExpectedDoublets",
               "propHomotypic",".gdbr",".defaultKnnKs")
definitions <- setNames(lapply(functions,function(n)
    paste(deparse(original(n),width.cutoff=500L),collapse="\n")),functions)
write_json(list(status="COMPLETE_ORIGINAL_NUMERICAL_POPULATIONS_NOT_A_CLASSIFIER",
    edition=as.character(packageVersion("scDblFinder")),
    r_version=as.character(getRversion()),seed=9341234L,
    files=pins,original_functions=definitions,original_namespace_functions=guard$function_count,
    all_authored_rows_retained=TRUE,
    original_namespace_modified=FALSE,source_patched=FALSE,
    runtime_or_workflow_family_credit=0L,whole_goal_complete=FALSE),
    file.path(out,"PROVENANCE.json"),pretty=TRUE,auto_unbox=TRUE,na="null")
writeLines(capture.output(sessionInfo()),file.path(out,"SESSION.txt"))
cat("ORIGINAL_SCDBLFINDER_NUMERICS",sum(vapply(pins,function(x)x$records,integer(1))),"complete authored cases\n")
