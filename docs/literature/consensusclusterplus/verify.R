# Compare against the unmodified package and independently check the PC1 calculation.
args <- commandArgs(TRUE)
stopifnot(length(args)==2L, packageVersion("ConsensusClusterPlus")=="1.50.0")
jar <- normalizePath(args[1], mustWork=TRUE)
stopifnot(!file.exists(args[2]), dir.create(args[2]))
setwd(args[2])
java <- Sys.which("java")
rscript <- file.path(R.home("bin"),if (.Platform$OS.type=="windows") "Rscript.exe" else "Rscript")
stopifnot(nzchar(java),file.exists(rscript))
options(digits=17)
emit <- function(x,f) write.table(x,f,sep="\t",row.names=FALSE,quote=FALSE)
invoke <- function(input,dest,extra,expected=0L,r=rscript) {
  cmd <- c("-jar",jar,"consensusclusterplus","--no-config","--no-log",
           "--input",input,"--out",dest,"--rscript",r,extra)
  log <- paste0(dest,".log")
  status <- system2(java,shQuote(cmd),stdout=log,stderr=log)
  if (status!=expected) stop("Unexpected exit code ",status,". Inspect ",log)
  if (status!=0L) {
    msg <- readLines(file.path(dest,"WARNINGS.md"))
    stopifnot(any(grepl(if (status==3L) "SKIP3" else "FAIL2",msg)),
              !any(file.exists(file.path(dest,c("scores.tsv","consensus.tsv","assignments.tsv","area.tsv")))))
  }
}
# Table S4 item counts per cluster. Simulate four continuous source factors.
simulate <- function(sizes,n,seed,flip=0L) {
  set.seed(seed)
  age <- sample(30:80,n,replace=TRUE)
  sex <- sample(0:1,n,replace=TRUE)
  f <- matrix(rnorm(4*n),n,4)
  f[1,1] <- 12
  x <- f[,rep(1:4,sizes)] + matrix(rnorm(n*sum(sizes),sd=.55),n) + 0.03*age + sex/2
  if (flip>0) x[,flip] <- -x[,flip]
  colnames(x) <- paste0("q",seq_len(ncol(x)))
  data.frame(id=paste0("p",seq_len(n)),age,sex,x)
}
compare <- function(tag,trial,maxK,chosen,reps,seed,ward,flip=0L,resid=FALSE,scale=TRUE) {
  file <- paste0(tag,".tsv")
  emit(trial,file)
  data <- read.delim(file,check.names=FALSE)
  adj <- "age" %in% names(data)
  x <- as.matrix(data[,!names(data) %in% c("id","age","sex")])
  if (flip>0) x[,flip] <- -x[,flip]
  y <- if (adj) residuals(lm(x ~ (age+I(age^2))*sex,data=data)) else x
  d <- as.dist(1-cor(y))
  attr(d,"method") <- "pearson"
  direct <- ConsensusClusterPlus::ConsensusClusterPlus(d, maxK=maxK,reps=reps,pItem=.8,
        pFeature=1,clusterAlg="hc",innerLinkage=ward,finalLinkage=ward,
        distance="pearson",title=paste0(tag,"-reference"),plot="pdf",seed=seed)
  extra <- c("--max-k",maxK,"--reps",reps,"--seed",seed,"--inner",ward,"--final",ward,
             "--scores-k",chosen,"--pc-source",if (resid) "residuals" else "input",
             "--pc-scale",if (scale) "correlation" else "covariance")
  if (adj) extra <- c(extra,"--adjust","age-sex")
  if (flip>0) extra <- c(extra,"--reverse",colnames(x)[flip])
  invoke(file,tag,extra)
  tableAt <- function(file) read.delim(file.path(tag,file),check.names=FALSE)
  membership <- tableAt("assignments.tsv")
  consensus <- tableAt("consensus.tsv")
  cdf <- tableAt("cdf.tsv")
  area <- tableAt("area.tsv")
  m <- ncol(x)
  stopifnot(nrow(membership)==m*(maxK-1), nrow(consensus)==choose(m,2)*(maxK-1),
            nrow(cdf)==100*(maxK-1),identical(area$k,2:maxK),
            file.size(file.path(tag,"consensus.pdf"))>0)
  set.seed(seed)
  draws <- replicate(reps,as.integer(seq_len(m) %in% sample.int(m,floor(.8*m))))
  hits <- tcrossprod(draws)
  errors <- numeric()
  for (k in 2:maxK) {
    f <- direct[[k]]
    a <- membership[membership$k==k,]
    s <- consensus[consensus$k==k,]
    ij <- cbind(match(s$item1,colnames(x)),match(s$item2,colnames(x)))
    stopifnot(all(a$item==colnames(x)),all(f$consensusClass==a$cluster),all(a$tree_position==order(f$consensusTree$order)),
              all(diag(hits)==a$times_drawn), all(hits[ij]==s$draws),all(ij[,1]<ij[,2]),!anyDuplicated(ij,MARGIN=1))
    v <- f$consensusMatrix[lower.tri(f$consensusMatrix)]
    h <- hist(v,breaks=seq(0,1,by=.01),plot=FALSE)
    density <- cumsum(h$counts)/length(v)
    auc <- sum(diff(h$breaks)*density)
    delta <- if (k==2L) auc else (auc-old)/old
    old <- auc
    errors <- c(errors,f$consensusMatrix[ij]-s$consensus,density-cdf$cdf[cdf$k==k],
                auc-area$area[k-1],delta-area$delta[k-1])
  }
  cl <- direct[[chosen]]$consensusClass
  scores <- tableAt("scores.tsv")
  loadings <- tableAt("loadings.tsv")
  stopifnot(all(scores$id==data$id),all(loadings$cluster==cl),all(loadings$item==colnames(x)))
  pcError <- numeric()
  for (j in seq_len(chosen)) {
    block <- if (resid) y[,cl==j,drop=FALSE] else x[,cl==j,drop=FALSE]
    std <- base::scale(block,scale=scale)
    vec <- eigen(crossprod(std),symmetric=TRUE)$vectors[,1]
    pc <- as.vector(base::scale(std %*% vec))
    direction <- sign(cor(pc,rowMeans(base::scale(x[,cl==j,drop=FALSE]))))
    pc <- pc*direction
    pc[abs(pc)>3] <- NA
    observed <- scores[[j+1]]
    stopifnot(identical(is.na(observed),is.na(pc)))
    pcError <- c(pcError, vec*direction-loadings$loading[cl==j], (pc-observed)[!is.na(pc)])
  }
  stopifnot(max(abs(errors))<1e-12, max(abs(pcError))<1e-10)
  data.frame(control=tag,rows=nrow(data),items=m,class_checks=nrow(membership),pair_checks=nrow(consensus),
      cdf_checks=nrow(cdf),score_checks=nrow(data)*chosen,excluded=sum(is.na(scores[,-1])),
      max_cluster_error=max(abs(errors)),max_pc_error=max(abs(pcError)))
}
us <- data.frame(id=rownames(USArrests),USArrests)
result <- rbind(compare("states",us,3L,2L,50L,2001L,"ward.D2"),
                compare("uk_like",simulate(c(8,8,2,3),500,340,18),10L,4L,100L,1234L,"ward.D2",flip=18),
                compare("jp_like",simulate(c(6,3,2,4),360,707),10L,4L,80L,449L,"ward.D",resid=TRUE,scale=FALSE))
invoke("states.tsv","skip-runtime",c("--max-k","3"),3L,"missing-Rscript")
bad <- read.delim("jp_like.tsv")
bad$age <- 52+bad$sex
emit(bad,"bad.tsv")
invoke("bad.tsv","rank-failure",c("--adjust","age-sex"),2L)
emit(result,"checks.tsv")
print(result)
