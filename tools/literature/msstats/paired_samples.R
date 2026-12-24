# SPDX-License-Identifier: GPL-3.0-or-later
# Independent R/lme4 comparison at sample level. The archived historical
# analysis was fitted to the technical runs and has a different estimand.
args <- commandArgs(TRUE)
stopifnot(length(args)==2L,dir.create(args[2]))
suppressPackageStartupMessages(library(lme4))
read <- function(name) read.csv(file.path(args[1],name),check.names=FALSE,stringsAsFactors=FALSE)
design <- read("experimentalDesign_quant_annotation.csv")
tab <- read("Meierhofer2016_MaxQuant_sampleQuant_byMSstats.csv")
groups <- c("Cerebellum","Liver")
subjects <- paste0("WT",1:6)
stopifnot(nrow(design)==24L,all(table(design$Condition,design$BioReplicate)==2L),
          setequal(design$BioReplicate,subjects),setequal(design$Condition,groups),
          nrow(tab)==3131L,!anyDuplicated(tab$Protein))
layout <- expand.grid(SUBJECT=subjects,GROUP=groups,stringsAsFactors=FALSE)
layout$RUN <- paste(layout$GROUP,layout$SUBJECT,sep="_")
stopifnot(identical(colnames(tab)[-(1:2)],layout$RUN))
mat <- as.matrix(tab[,layout$RUN])
put <- function(data,name) {
  for (k in seq_along(data)) if (is.numeric(data[[k]])) {
    x <- data[[k]]
    data[[k]] <- ifelse(is.na(x),"NA",sprintf("%.17g",x))
  }
  write.table(data,file.path(args[2],paste0(name,".tsv")),quote=FALSE,row.names=FALSE,sep="\t",na="NA")
}
runs <- data.frame(Protein=rep(tab$Protein,each=12L),layout[rep(1:12,nrow(tab)),],
                   LogIntensities=as.vector(t(mat)))
put(runs,"runs")
put(data.frame(Label="Liver-Cerebellum",Cerebellum=-1,Liver=1),"contrasts")
fit <- function(y) {
  alert <- character()
  gridSE <- gridFC <- ratio <- best <- obj <- optimum <- NA_real_
  d <- transform(layout,y=y)
  d <- d[is.finite(d$y),]
  counts <- table(factor(d$GROUP,levels=groups))
  both <- sum(table(d$SUBJECT)==2)
  fc <- se <- df <- tval <- pv <- NA_real_
  model <- "none"
  issue <- NA_character_
  if (any(counts==0L)) {
    fc <- if (counts[1]==0L) Inf else -Inf
    issue <- "oneConditionMissing"
  } else if (all(counts==1L)) {
    fc <- diff(tapply(d$y,d$GROUP,mean))[[1]]
    model <- "fixed"
    df <- 0
  } else if (both>0L) {
    model <- "subject"
    df <- df.residual(lm(y~GROUP+SUBJECT,d))
    stopifnot(df==both-1L)
    m <- withCallingHandlers(suppressMessages(lmer(y~GROUP+(1|SUBJECT),d,REML=TRUE)),
        warning=function(w) {
          alert <<- c(alert,conditionMessage(w))
          invokeRestart("muffleWarning")
        })
    ratio <- unname(getME(m,"theta"))^2
    obj <- REMLcrit(m)
    if (df>0L) {
      # Independently evaluate the release's own REML objective over a grid
      # in log variance ratio. Refine its lowest grid point, retaining zero.
      dev <- lmer(y~GROUP+(1|SUBJECT),d,REML=TRUE,devFunOnly=TRUE)
      f <- function(z) dev(sqrt(expm1(z)))
      grid <- seq(0,26,by=.5)
      loc <- grid[which.min(vapply(grid,f,0.0))]
      opt <- optimize(f,c(max(0,loc-.5),min(26,loc+.5)),tol=1e-10)
      best <- if (f(0)<=opt$objective) 0 else expm1(opt$minimum)
      optimum <- dev(sqrt(best))
      # Dense GLS at the independently selected variance ratio. Cholesky
      # whitening uses the full observation covariance, not collapsed cells.
      Z <- model.matrix(~0+SUBJECT,d)
      L <- t(chol(diag(nrow(d)) + best*tcrossprod(Z)))
      X <- forwardsolve(L,model.matrix(~GROUP,d))
      gls <- lm.fit(X,forwardsolve(L,d$y))
      gridFC <- unname(gls$coefficients[2])
      gridSE <- sqrt(sum(gls$residuals^2)/gls$df.residual*chol2inv(qr.R(gls$qr))[2,2])
    }
    fc <- unname(fixef(m)[2])
    se <- sqrt(vcov(m)[2,2])
    tval <- fc/se
    if (df>0) pv <- 2*(1-pt(abs(tval),df))
  }
  data.frame(Model=model,Pairs=both,DefaultRatio=ratio,DefaultREML=obj,GridRatio=best,GridREML=optimum,GridFC=gridFC,GridSE=gridSE,
             Warnings=gsub("[[:cntrl:]]+"," ",paste(unique(alert),collapse=" | ")),log2FC=fc,SE=se,Tvalue=tval,DF=df,pvalue=pv,issue=issue)
}
ref <- do.call(rbind,lapply(seq_len(nrow(tab)),function(i) fit(mat[i,])))
ref$adj.pvalue <- p.adjust(ref$pvalue,"BH")
ref$adj.pvalue[which(ref$issue=="oneConditionMissing")] <- 0
ref$GridT <- ref$GridFC/ref$GridSE
ok <- is.finite(ref$GridT) & ref$DF>0
ref$GridP <- NA_real_
ref$GridP[ok] <- 2*(1-pt(abs(ref$GridT[ok]),ref$DF[ok]))
ref$GridQ <- p.adjust(ref$GridP,"BH")
stopifnot(sum(ok)==1784L)
put(data.frame(Protein=tab$Protein,Label="Liver-Cerebellum",ref),"expected")
writeLines(c(R.version.string,paste("lme4",packageVersion("lme4"))),file.path(args[2],"versions.txt"))
print(table(ref$Model,ref$Pairs))
print(sum(is.finite(ref$pvalue)))
