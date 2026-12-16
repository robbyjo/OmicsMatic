# SPDX-License-Identifier: GPL-3.0-or-later
# Rscript --vanilla evidence_checks.R /path/to/java packaged.jar NEW
args <- commandArgs(TRUE)
stopifnot(length(args)==3)
java <- normalizePath(args[1],mustWork=TRUE)
jar <- normalizePath(args[2],mustWork=TRUE)
stopifnot(dir.create(args[3],recursive=TRUE))
setwd(args[3])
rscript <- file.path(R.home("bin"),if (.Platform$OS.type=="windows") "Rscript.exe" else "Rscript")
options(digits=17,device=function(...) pdf(file=NULL))
versions <- c(car="3.1.5",mediation="4.5.0",GxEprs="1.2",ClustImpute="0.2.4",
              NbClust="3.0.1",factoextra="2.2.0",mclust="6.1.4")
for (p in names(versions)) stopifnot(as.character(packageVersion(p))==versions[[p]])
audit <- list(versions=as.list(versions),R=R.version.string)
write_tsv <- function(x,p) write.table(x,p,sep="\t",quote=FALSE,row.names=FALSE)
read_tsv <- function(path) read.delim(path,check.names=FALSE)
check <- function(actual,expected,tol=1e-9) {
    a <- as.matrix(actual)
    b <- as.matrix(expected)
    stopifnot(identical(dim(a),dim(b)),all(is.finite(a)),all(is.finite(b)))
    err <- max(abs(a-b))
    if (err>tol) stop("Maximum error ",err)
    err
}
run <- function(op,d,label=op,...,code=0L,r=FALSE) {
    write_tsv(d,paste0(label,".tsv"))
    flags <- c("-jar",shQuote(jar),"study-stats",op,"--input",paste0(label,".tsv"),"--out",label,
               "--no-log","--no-config",if(r) c("--rscript",shQuote(rscript)),...)
    log <- paste0(label,".log")
    status <- system2(java,flags,stdout=log,stderr=log)
    if(status!=code) stop(label," exit ",status," ",paste(tail(readLines(log)),collapse=" "))
    output <- file.path(label,"results.tsv")
    if(code!=0L) {
        stopifnot(!file.exists(output),any(grepl(if(code==3) "SKIP3" else "FAIL2",readLines(log))))
        return(status)
    }
    read_tsv(output)
}
set.seed(220224)
n <- 180
d <- data.frame(exposure=rnorm(n),age=rnorm(n),x=rnorm(n))
d$mediator <- .6*d$exposure+.4*d$age+rnorm(n)
d$outcome <- .45*d$exposure-.1*d$age+.55*d$mediator+.15*d$x+rnorm(n)
d$cis <- d$exposure+.7*d$x
d$trans <- .35*d$cis+.6*d$mediator+.3*d$x
d <- as.data.frame(lapply(d,function(x) signif(x,12)))
checks <- list()
for (adjust in c("age,x","age,x,cis")) {
    for (added in if (grepl("cis",adjust)) "trans" else c("cis","trans","cis,trans")) {
        label <- paste0("nested",length(checks)+1)
        result <- run("car",d,label,"--outcome","outcome","--adjust",adjust,"--add",added)
        f <- read_tsv(file.path(label,"anova.tsv"))
        reduced <- lm(reformulate(strsplit(adjust,",")[[1]],"outcome"),data=d)
        extra <- strsplit(added,",")[[1]]
        full <- lm(reformulate(c(strsplit(adjust,",")[[1]],extra),"outcome"),data=d)
        orig <- car::linearHypothesis(full,extra,test="F")
        ml <- 2*as.numeric(logLik(full)-logLik(reduced))
        test <- anova(full,reduced)
        checks[[label]] <- check(c(f$F,f$p_f,f$F,f$p_f,result$lr,result$p),
                                c(orig$F[2],orig[["Pr(>F)"]][2],test$F[2],test[["Pr(>F)"]][2],
                                  ml,pchisq(ml,length(extra),lower.tail=FALSE)))
    }
}
audit$car <- checks
suppressPackageStartupMessages(library(mediation))
a <- lm(mediator~exposure+age+x,data=d)
b <- lm(outcome~exposure+mediator+age+x,data=d)
checks <- list()
for(seed in c(1998,227)) {
    label <- paste0("med",seed)
    treat <- if (seed==1998) 1 else -.25
    result <- run("mediation",d,label,"--adjust","age,x","--sims","500","--seed",seed,"--treat",treat)
    set.seed(seed)
    ref <- mediate(a,b,treat="exposure",mediator="mediator",boot=TRUE,sims=500,treat.value=treat)
    target <- cbind(ref$d.avg.sims,ref$z.avg.sims,ref$tau.sims,ref$n.avg.sims)
    summaries <- rbind(c(ref$d.avg,ref$d.avg.ci,ref$d.avg.p),c(ref$z.avg,ref$z.avg.ci,ref$z.avg.p),
                       c(ref$tau.coef,ref$tau.ci,ref$tau.p),c(ref$n.avg,ref$n.avg.ci,ref$n.avg.p))
    draws <- read_tsv(file.path(label,"draws.tsv"))
    checks[[label]] <- list(draws=nrow(draws),draw_error=check(draws[,-1],target),
                            summary_error=check(result[,-1],summaries))
}
audit$mediation <- checks
set.seed(524)
n <- 123L
z <- matrix(signif(rnorm(n*4),10),ncol=4)
z[,1] <- z[,1]+10
z[,2] <- z[,2]+7
z[1:43,] <- z[1:43,]+5
z[44:79,] <- z[44:79,]+10
colnames(z) <- c("AA","BB","CC","DD")
z <- abs(z)+.04
ids <- sprintf("ID%04d",1:n)
d <- data.frame(id=ids,z)
markers <- run("mclust",d,r=TRUE)
calls <- read_tsv("mclust/assignments.tsv")
library(mclust)
set.seed(220224)
audit$mclust <- lapply(seq_len(ncol(z)),function(j) {
    fit <- Mclust(z[,j],G=2,verbose=FALSE)
    avg <- sort(tapply(z[,j],fit$classification,mean))
    block <- calls[calls$marker==colnames(z)[j],]
    stopifnot(identical(ids,block$cell),all(block$component==fit$classification),
              fit$modelName==markers$model[j])
    list(n=n,probability_error=check(block[,4:5],fit$z),
         summary_error=check(as.numeric(markers[j,3:7]),c(fit$bic,avg[2],avg[1],avg[2]/avg[1],log2(avg[2]/avg[1]))))
})
d[seq(2,n,5),2] <- NA_real_
d[seq(3,n,7),4] <- NA_real_
labels <- run("clustimpute",d,"clusters","--clusters",3,"--iterations",20,r=TRUE)
set.seed(150519)
obj <- ClustImpute::ClustImpute(d[,-1],nr_cluster=3,nr_iter=20,seed_nr=150519)
stopifnot(identical(labels$id,ids),all(labels$cluster==obj$clusters))
imputed <- read_tsv("clusters/imputed.tsv")
stopifnot(identical(ids,imputed$id))
audit$clusters <- list(rows=n,missing=sum(is.na(d)),imputed_error=check(imputed[,-1],obj$complete_data),
                      centroid_error=check(read_tsv("clusters/centroids.tsv")[,-1],obj$centroids_matrix),
                      distance_error=check(labels$distance,sqrt(rowSums((as.matrix(obj$complete_data)-
                                        obj$centroids_matrix[obj$clusters,,drop=FALSE])^2))))
scores <- run("factoextra",imputed,r=TRUE)
fit <- prcomp(imputed[,-1],center=TRUE,scale.=TRUE)
audit$factoextra <- list(rows=n,score_error=check(scores[,-1],fit$x),
                        variance_error=check(read_tsv("factoextra/variance.tsv")[,2],fit$sdev^2))
votes <- run("nbclust",imputed,"votes","--max-clusters",6,r=TRUE)
set.seed(150519)
orig <- NbClust::NbClust(as.matrix(imputed[,-1]),min.nc=2,max.nc=6,method="kmeans",index="all")
chosen <- orig$Best.nc[1,]
stopifnot(all(votes$votes==tabulate(chosen[is.finite(chosen)],nbins=6)[-1]))
audit$nbclust <- list(indices=length(chosen),numeric_votes=sum(votes$votes),winner=votes$clusters[votes$top_vote])
checks <- list()
for (family in c("binary","quantitative")) for (cov in c(FALSE,TRUE)) {
    label <- paste(family,cov,sep="-")
    set.seed(113)
    d <- data.frame(id=ids,outcome=rnorm(n),environment=rnorm(n),additive=rnorm(n),interaction=rnorm(n))
    if(cov) d$age <- rnorm(n)
    d[-1] <- lapply(d[-1],function(x) signif(x,10))
    if(family=="binary") d$outcome <- as.numeric(d$outcome>0)
    reported <- run("gxeprs",d,label,"--iterations",100,"--family",family,"--seed",113,r=TRUE)
    i <- seq_len(n)
    write.table(cbind(i,i,d$outcome),"phen",row.names=FALSE,col.names=FALSE)
    fields <- data.frame(i,i,d$environment,0)
    if(cov) fields$age <- d$age
    write.table(fields,"cov",row.names=FALSE,col.names=FALSE)
    f <- if(family=="binary") GxEprs::summary_permuted_binary else GxEprs::summary_permuted_quantitative
    set.seed(113)
    expected <- f("phen","cov",100,data.frame(FID=i,IID=i,PRS=d$additive),data.frame(FID=i,IID=i,PRS=d$interaction))
    checks[[label]] <- list(iterations=100,p=expected,error=check(reported$p,expected))
}
audit$gxeprs <- checks
audit$negative <- list(missing=run("factoextra",imputed,"noR",code=3),
                       singular=run("mediation",data.frame(exposure=1,mediator=1:10,outcome=1:10),"singular",code=2),
                       invalid=run("factoextra",data.frame(id=ids,a=1,b=seq_len(n)),"constant",code=2,r=TRUE))
jsonlite::write_json(audit,"checks.json",auto_unbox=TRUE,digits=17,pretty=TRUE)
