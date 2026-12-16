# Rscript --vanilla check_reference.R /path/to/omicsmatic.jar new-directory
# Base R oracle for the effective test count, per-gene adjustment and graph optimum.
args <- commandArgs(TRUE)
stopifnot(length(args)==2)
if (!file.exists(args[1]) || !nzchar(Sys.which("java"))) {
    message("SKIP3 Supply the packaged JAR and put Java on PATH.")
    quit(status=3)
}
jar <- normalizePath(args[1])
if (!dir.create(args[2],recursive=TRUE)) stop("FAIL2 Supply a new results directory")
setwd(args[2])
options(digits=17)
set.seed(74318)
run <- function(op, name, input, extra) {
    path <- paste0(name,".tsv")
    write.table(input,path,sep="\t",quote=FALSE,row.names=FALSE)
    rc <- system2("java",c("-jar",shQuote(jar),"study-stats",op,"--input",path,"--out",name,
                           extra,"--no-config","--no-log"))
    if (rc!=0) stop("Command failed. Check the input and restart in a new output directory.")
    read.delim(file.path(name,"results.tsv"),check.names=FALSE)
}

# Compute the fourth moment from each observation's squared outer product.
# Use the Frobenius distance of the empirical covariance from the target.
window <- function(x, threshold) {
    p <- ncol(x)
    if (p==1) return(c(0,1,1))
    x <- scale(x,center=TRUE,scale=FALSE)
    empirical <- crossprod(x)/nrow(x)
    target <- diag(mean(diag(empirical)),p)
    numerator <- sum(crossprod(x*x)/nrow(x)-empirical^2)/nrow(x)
    denom <- sum((empirical-target)^2)
    alpha <- if(denom==0) 0 else max(0,min(1,numerator/denom))
    values <- eigen(cov2cor((1-alpha)*empirical+alpha*target),symmetric=TRUE,only.values=TRUE)$values
    count <- which(cumsum(pmax(values,0))>=threshold*p)[1]
    c(alpha,count,sum(values[seq_len(count)])/p)
}

n <- 79
base <- matrix(rbinom(n*14,2,0.3),n)
geno <- base[,rep(1:14,each=4)]
# Duplicate, anticorrelated and partially correlated dosages.
geno[,seq(2,ncol(geno),4)] <- 2-geno[,seq(2,ncol(geno),4)]
geno[,seq(3,ncol(geno),4)] <- 0.7*geno[,seq(3,ncol(geno),4)]+0.3*base[,14:1]
data <- data.frame(variant=paste0("v",1:ncol(geno)),t(geno))
differences <- c()
for (width in c(5,11,28,200)) {
    name <- paste0("windows",width)
    threshold <- if (width==28) .95 else .99
    part <- split(seq_len(ncol(geno)),ceiling(seq_len(ncol(geno))/width))
    expected <- t(vapply(part,function(ix) window(geno[,ix,drop=FALSE],threshold),numeric(3)))
    result <- run("eigenmt",name,data,c("--window",width,"--variance",threshold))
    actual <- read.delim(file.path(name,"windows.tsv"))
    diff <- abs(expected-as.matrix(actual[,c("shrinkage","effective_tests","variance_explained")]))
    stopifnot(sum(expected[,2])==result$effective_tests,all(diff<1e-10))
    differences <- c(differences,apply(diff,1,max))
}
hits <- data.frame(gene=rep(paste0("g",1:60),each=10),
                   variant=paste0("v",1:10),nominal_p=runif(600)^3,
                   effective_tests=rep(sample(1:10,60,replace=TRUE),each=10))
adj <- run("eigenmt-adjust","adjustment",hits,character())
minima <- tapply(hits$nominal_p*hits$effective_tests,hits$gene,min)
reference <- setNames(p.adjust(pmin(minima,1),"BH"),names(minima))
max_bh_error <- max(abs(reference[adj$gene]-adj$bh_p))
stopifnot(nrow(adj)==60,max_bh_error<1e-12)

# Solve 100 disconnected networks by exhaustively checking all 2^9 subsets.
all_masks <- as.matrix(expand.grid(rep(list(0:1),9)))
expected <- integer(100)
records <- lapply(1:100,function(i) {
    edges <- t(combn(9,2))
    d <- sample(1:8,nrow(edges),replace=TRUE)
    conflict <- edges[d<=3,,drop=FALSE]
    invalid <- rowSums(all_masks[,conflict[,1],drop=FALSE]*all_masks[,conflict[,2],drop=FALSE])>0
    expected[i] <<- max(rowSums(all_masks)[!invalid])
    data.frame(id1=paste(i,edges[,1],sep="_"),id2=paste(i,edges[,2],sep="_"),degree=d)
})
id <- as.vector(outer(1:100,1:9,paste,sep="_"))
writeLines(c("id",id,"isolated"),"roster.tsv")
graph <- do.call(rbind,records)
cohort <- run("unrelated","unrelated",graph,c("--roster","roster.tsv","--degree","3"))
selected <- cohort$id[tolower(cohort$selected)=="true"]
counts <- table(as.integer(sub("_.*","",setdiff(selected,"isolated"))))
stopifnot("isolated" %in% selected,all(as.integer(counts)==expected),
          !any(graph$degree<=3 & graph$id1 %in% selected & graph$id2 %in% selected))
stats <- data.frame(windows=length(differences),max_window_delta=max(differences),
                    genes=nrow(adj),max_bh_delta=max_bh_error,networks=length(expected),
                    roster=nrow(cohort),kept=length(selected))
write.table(stats,"checks.tsv",sep="\t",row.names=FALSE,quote=FALSE)
print(stats)
