# SPDX-License-Identifier: GPL-3.0-or-later
# Independent calls to the original 1.1.5 release on its simulated cell-type model.
a <- commandArgs(TRUE)
dir <- normalizePath(a[2],mustWork=TRUE)
suppressPackageStartupMessages(library(scDist))
stopifnot(as.character(packageVersion("scDist"))=="1.1.5")
write_tsv <- function(x,name) write.table(x,file.path(dir,name),row.names=FALSE,quote=FALSE,sep="\t")
options(digits=17,contrasts=c("contr.treatment","contr.poly"))
RNGkind("Mersenne-Twister","Inversion","Rejection")

if (a[1]=="prepare") {
  set.seed(4712)
  sim <- getFromNamespace("simCellType","scDist")
  aa <- sim(D=4,tau=0.3,G=64,N1=4,N2=4,J=5,label="A")
  bb <- sim(D=2,tau=0.4,G=64,N1=4,N2=4,J=6,label="B")
  expr <- cbind(aa$Y,bb$Y,aa$Y[,1:4])
  rownames(expr) <- sprintf("gene%03d",seq_len(nrow(expr)))
  colnames(expr) <- sprintf("cell%03d",seq_len(ncol(expr)))
  meta <- rbind(aa$meta.data,bb$meta.data,aa$meta.data[1:4,])
  meta$clusters[(nrow(meta)-3L):nrow(meta)] <- "small"
  meta <- data.frame(cell=colnames(expr),arm=ifelse(meta$response==0,"case","control"),
                     donor=as.character(meta$patient),batch=rep(c("X","Y"),length.out=nrow(meta)),
                     arm3=rep(c("case","control","other"),length.out=nrow(meta)),
                     continuous=seq_len(nrow(meta))/nrow(meta),type=meta$clusters)
  write_tsv(data.frame(gene=rownames(expr),expr,check.names=FALSE),"expression.tsv")
  write_tsv(meta[sample(nrow(meta)),],"metadata.tsv")
  write_tsv(data.frame(gene=rev(rownames(expr)),weight=rev(seq(0,2,length.out=nrow(expr)))),"weights.tsv")
  saveRDS(expr,file.path(dir,"dense.rds"))
  saveRDS(Matrix::Matrix(expr,sparse=TRUE),file.path(dir,"sparse.rds"))
  saveRDS(unname(expr),file.path(dir,"unnamed.rds"))
  saveRDS(as.data.frame(expr),file.path(dir,"frame.rds"))
  write_tsv(meta[-1,],"missing.tsv")
} else if (a[1]=="fit") {
  mode <- a[3]
  data <- if (mode=="dense" || mode=="sparse") readRDS(file.path(dir,paste0(mode,".rds"))) else {
    t <- read.delim(file.path(dir,"expression.tsv"),check.names=FALSE)
    m <- as.matrix(t[-1]); rownames(m) <- t$gene; m
  }
  meta <- read.delim(file.path(dir,"metadata.tsv"),colClasses="character")
  meta <- meta[match(colnames(data),meta$cell),]
  rownames(meta) <- meta$cell
  condition <- if (mode=="multi") "arm3" else if (mode=="continuous") "continuous" else "arm"
  if (mode=="continuous") meta$continuous <- as.numeric(meta$continuous) else
    meta[[condition]] <- relevel(factor(meta[[condition]]),"control")
  meta$donor <- factor(meta$donor)
  meta$batch <- factor(meta$batch)
  weight <- NULL
  if (mode=="weighted") {
    w <- read.delim(file.path(dir,"weights.tsv"))
    weight <- w$weight[match(rownames(data),w$gene)]
  }
  mixed <- mode %in% c("mixed","weighted")
  set.seed(123)
  result <- scDist::scDist(data,meta,fixed.effects=if(mixed) c(condition,"batch") else condition,
                           random.effects=if(mixed) "donor" else character(),clusters="type",
                           d=4,min.count.per.cell=10,truncate=mode=="weighted",weights=weight)
  saveRDS(result,file.path(dir,paste0("direct-",mode,".rds")))
} else if (a[1]=="check") {
  mode <- a[3]
  direct <- readRDS(file.path(dir,paste0("direct-",mode,".rds")))
  folder <- file.path(dir,paste0("packaged-",mode))
  packaged <- readRDS(file.path(folder,"fit.rds"))
  stopifnot(identical(rownames(direct$results),c("A","B")),identical(names(direct$vals),names(packaged$vals)),
            identical(direct$gene.names,packaged$gene.names))
  rt <- function(name) read.delim(file.path(folder,name),check.names=FALSE)
  res <- rt("results.tsv"); co <- rt("components.tsv"); gg <- rt("genes.tsv"); ld <- rt("loadings.tsv")
  cs <- rt("cluster-status.tsv")
  stopifnot(identical(res$cluster,c("A","B")),identical(cs$status,c("fitted","fitted","below_minimum_cells")),
            identical(co$pc,rep(1:4,2)),identical(ld$gene,rep(direct$gene.names,8)))
  maximum <- 0
  eq <- function(x,y) {
    stopifnot(length(x)==length(y),all(is.finite(x)),all(is.finite(y)))
    delta <- max(abs(as.numeric(x)-as.numeric(y))); maximum <<- max(maximum,delta)
    stopifnot(isTRUE(all.equal(as.numeric(x),as.numeric(y),tolerance=1e-11)))
  }
  for (cl in names(direct$vals)) {
    v <- direct$vals[[cl]]; vp <- packaged$vals[[cl]]
    for (key in c("D.post.med","D.post.lb","D.post.ub","p.sum","p.max","D.hat","D.se","W")) {
      eq(v[[key]],vp[[key]]); eq(v[[key]],res[res$cluster==cl,key])
    }
    for (key in c("beta","beta_sd","dfs","beta.hat","lambda","scores","loadings")) eq(v[[key]],vp[[key]])
    eq(v$beta,co$beta[co$cluster==cl]); eq(v$beta_sd,co$se[co$cluster==cl]); eq(v$dfs,co$df[co$cluster==cl])
    eq(v$beta.hat,gg$beta.hat[gg$cluster==cl]); eq(v$loadings,ld$loading[ld$cluster==cl])
  }
  cat("VERIFIED",mode,nrow(co),nrow(gg),nrow(ld),sprintf("%.17g",maximum),"\n")
} else stop("unknown action")
