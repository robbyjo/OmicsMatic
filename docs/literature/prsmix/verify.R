# Compare native PRSmix equations to an independent R implementation using glmnet.
# Usage: Rscript --vanilla verify.R path/to/omicsmatic.jar [path/to/java]
suppressPackageStartupMessages(library(glmnet))
stopifnot(as.character(packageVersion("glmnet"))=="5.2")
options(digits=17, scipen=0)
args <- commandArgs(trailingOnly=TRUE)
stopifnot(length(args) %in% c(1,2))
jar <- normalizePath(args[1], mustWork=TRUE)
java <- if(length(args) == 2) args[2] else "java"
write_tsv <- function(z, path) write.table(z,path,quote=FALSE,sep="\t",row.names=FALSE)
auc <- function(y, x) {
  a <- x[y==1]
  b <- x[y==0]
  mean(outer(a,b,">")) + .5*mean(outer(a,b,"=="))
}

check <- function(family,mode) {
  set.seed(310447)
  n <- 600
  train <- 1:500
  test <- 501:600
  fold <- c(sample(rep(1:5,100)),rep(0,100))
  g <- matrix(rbinom(n*6,2,.35),n)
  B <- matrix(c(.15,.3,0,.1,0,0, .25,0,.65,0,0,.12, 0,.3,0,0,-.35,.3, 0,0,.45,-.25,0,.1),6)
  colnames(B) <- c("a1","a2","b1","b2")
  scores <- g %*% B
  age <- rnorm(n,55,6)
  pc1 <- rnorm(n)
  eta <- as.vector(scale(scores %*% c(2,-1,1.75,0))) + .04*(age-55) - .3*pc1
  y <- if(family=="binomial") rbinom(n,1,plogis(eta)) else eta+rnorm(n)
  df <- data.frame(sample_id=paste0("sim",seq_len(n)),fold=fold,response=y,pc1,scores,age)
  screening <- data.frame(score=colnames(B),trait=c("a","a","b","b"),
                          power=c(.99,.99,.96,.95),p=c(.02,.05,.03,.01))
  ij <- which(B!=0,arr.ind=TRUE)
  variants <- data.frame(variant=paste0("v",ij[,1]),effect_allele="A",other_allele="C",
                         score=colnames(B)[ij[,2]],beta=B[ij])
  src <- tempfile()
  dir.create(src)
  on.exit(unlink(src,recursive=TRUE),add=TRUE)
  dest <- file.path(src,"results")
  write_tsv(df,file.path(src,"input.tsv"))
  write_tsv(screening,file.path(src,"screen.tsv"))
  write_tsv(variants,file.path(src,"effects.tsv"))
  lambda <- c(.3,.1,.04,.02,.01,.005,.002,.001)
  params <- c("-jar",shQuote(jar),"prsmix","combine","--no-config","--no-log",
              "--input",shQuote(file.path(src,"input.tsv")),
              "--screen",shQuote(file.path(src,"screen.tsv")),
              "--target","a","--mode",mode,"--family",family,"--alpha","0.5",
              "--covariates","age,pc1","--lambdas",paste(lambda,collapse=","),
              "--effects",shQuote(file.path(src,"effects.tsv")),"--out",shQuote(dest))
  stopifnot(system2(java,params)==0)
  read_product <- function(name) read.delim(file.path(dest,paste0(name,".tsv")),check.names=FALSE)
  data <- read_product("heldout")
  wt <- read_product("weights")
  fit <- read_product("fit")
  cv <- read_product("cv")
  effects <- read_product("variants")
  keep <- if(mode=="plus") 1:3 else 1:2
  X <- cbind(scores[,keep],age,pc1)
  Z <- scale(X[train,])
  ref <- cv.glmnet(Z,y[train],family=family,alpha=.5,lambda=lambda,
                   foldid=fold[train],type.measure="deviance",control=list(thresh=1e-14))
  b <- as.matrix(coef(ref,s="lambda.min"))[,1]
  raw <- b[-1]/attr(Z,"scaled:scale")
  adjIntercept <- b[1]-sum(raw*attr(Z,"scaled:center"))
  allele <- B[,keep] %*% raw[keep]
  prs <- as.vector(g[test,] %*% allele)
  lp <- as.vector(X[test,] %*% raw + adjIntercept)
  prediction <- if(family=="binomial") plogis(lp) else lp
  metric <- if(family=="binomial") function(x) auc(y[test],x) else function(x) cor(y[test],x)^2
  stopifnot(identical(data$sample_id,df$sample_id[test]), identical(wt$term,colnames(X)),
            fit$lambda==ref$lambda.min, all(cv$lambda==lambda), nrow(effects)==6,
            setequal(effects$variant,paste0("v",1:6)), all(wt$kind[keep]=="score"))
  err <- c(loss=max(abs(cv$loss-ref$cvm)),se=max(abs(cv$se-ref$cvsd)),
           standardized=max(abs(wt$standardized_beta-b[-1])),raw=max(abs(wt$raw_beta-raw)),
           intercept=abs(unname(fit$raw_intercept-adjIntercept)),
           allele=max(abs(effects$combined_beta[match(paste0("v",1:6),effects$variant)]-allele)),
           prs=max(abs(data$combined_prs-prs)),lp=max(abs(data$linear_predictor-lp)),
           prediction=max(abs(data$prediction-prediction)),
           prs_metric=abs(fit$validation_prs-metric(prs)),
           full_metric=abs(fit$validation_full-metric(lp)))
  cat("CHECK",family,mode,fit$lambda,fit$validation_prs,fit$validation_full,
      paste(names(err),format(err,digits=12,trim=TRUE),sep="="),"\n")
  stopifnot(max(err)<1e-6)
}
for(family in c("binomial","gaussian")) for(mode in c("plus","target")) check(family,mode)
