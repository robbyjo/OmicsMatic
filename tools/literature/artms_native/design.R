# SPDX-License-Identifier: GPL-3.0-or-later
# Numerical controls for artms quantify-native. No donor labels from a paper are assumed.
args <- commandArgs(TRUE)
# Optional independent check of the Gaussian mixed model on the public run summaries.
if (length(args)==3 && args[1]=="--blocked") {
  suppressPackageStartupMessages(library(lme4))
  path <- args[2]
  stopifnot(!file.exists(args[3]))
  read <- function(file) read.delim(file.path(path,file),check.names=FALSE,stringsAsFactors=FALSE,
                                    quote="",comment.char="",na.strings="NA",colClasses="character")
  runs <- read("protein-runs.tsv")
  runs$LogIntensities <- as.numeric(runs$LogIntensities)
  by_protein <- split(runs,runs$Protein)
  original <- read("comparisons.tsv")
  # Include the full finite adjustment family, even the failed censored-regression row.
  ids <- original$Protein[is.finite(as.numeric(original$pvalue))]
  stopifnot(length(ids)==2078L)
  controls <- lmerControl(optimizer="bobyqa",optCtrl=list(maxfun=10000),
                          check.conv.singular="ignore")
  model <- function(protein) {
    d <- by_protein[[protein]]
    d$GROUP <- factor(d$GROUP,levels=c("UPS5","UPS10"))
    fit <- lmer(LogIntensities ~ GROUP + (1|SUBJECT), data=d, REML=TRUE,control=controls)
    df <- df.residual(lm(LogIntensities ~ GROUP + SUBJECT,data=d))
    b <- unname(fixef(fit)[2])
    se <- sqrt(as.numeric(vcov(fit)[2,2]))
    stopifnot(df>0, is.finite(se), se>0,fit@optinfo$conv$opt==0)
    data.frame(Protein=protein,log2FC=b,SE=se,DF=df,pvalue=2*pt(-abs(b/se),df),
               subject=as.numeric(VarCorr(fit)$SUBJECT),residual=sigma(fit)^2,
               singular=isSingular(fit),warning=length(fit@optinfo$conv$lme4$messages)>0L)
  }
  result <- do.call(rbind,lapply(ids,model))
  result$adj.pvalue <- p.adjust(result$pvalue,"BH")
  options(digits=17)
  write.table(result,args[3],sep="\t",quote=FALSE,row.names=FALSE)
  cat("lme4",as.character(packageVersion("lme4")),nrow(result),"control rows\n")
  quit(save="no")
}
stopifnot(length(args) %in% 1:2, dir.create(args[1]))
original <- length(args)==2
if (original) {
  stopifnot(args[2]=="--msstats",requireNamespace("MSstats"),
            packageVersion("MSstats")=="4.8.7",packageVersion("MSstatsConvert")=="1.10.5")
  data.table::setDTthreads(1L)
}
saveTable <- function(x, name) {
  x <- as.data.frame(x)
  for (j in seq_along(x)) if (is.numeric(x[[j]])) x[[j]] <- sprintf("%.17g",x[[j]])
  write.table(x,file.path(args[1],paste0(name,".tsv")),sep="\t",row.names=FALSE,quote=FALSE)
}
set.seed(431)
groups <- LETTERS[1:4]
n <- 6L
k <- 16L
design <- expand.grid(id=seq_len(n),g=seq_along(groups))
nr <- nrow(design)
# Interior random subject variance, a broad abundance range and two features per protein.
subjects <- matrix(rnorm(k*n,sd=.71),k,n)
conditions <- matrix(rnorm(k*4,sd=.23),k,4)
level <- c(seq(18,26,length.out=k-1),33)
x <- level + subjects[,design$id] + conditions[,design$g] + matrix(rnorm(k*nr,sd=.17),k)
p <- sprintf("P%02d",1:k)
raw <- paste0("file",seq_len(nr))
y <- rbind(x-.25,x+.25)
med <- apply(y,2,median)
normalized <- sweep(x,2,med,"-")+median(med)
z <- sweep(y,2,med,"-")+median(med)
cut <- quantile(z,.25)+quantile(z,.75)-quantile(z,.999)
stopifnot(min(z)>cut)
features <- data.frame(Proteins=rep(p,2),Leading.razor.protein=rep(p,2),
                       Modified.sequence=paste0("_feat",seq_len(2*k),"_"),Charge=2)
evidence <- do.call(rbind,lapply(seq_len(nr),function(i)
  data.frame(Raw.file=raw[i],features,Intensity=2^y[,i])))
saveTable(evidence[sample(nrow(evidence)),],"evidence")
W <- rbind(B_A=c(-1,1,0,0),D_C=c(0,0,-1,1),interaction=c(1,-1,-1,1),
           mean=c(-.5,-.5,.5,.5),reverse=c(1,-1,0,0))
colnames(W) <- groups
saveTable(data.frame(Label=rownames(W),W[,c(4,2,1,3)],check.names=FALSE),"weights")
writeLines(c("B-A","D-C"),file.path(args[1],"pairs.txt"))
for (mode in c("paired","independent")) {
  paired <- mode=="paired"
  keys <- data.frame(RawFile=raw,IsotopeLabelType="L",Condition=groups[design$g],
                     BioReplicate=paste0("S",if (paired) design$id else seq_len(nr)),
                     Run=paste0("R",seq_len(nr)))
  saveTable(keys[sample(nr),],paste0(mode,"-keys"))
  # For a balanced random-intercept fit with positive subject variance,
  # zero-sum contrasts use the within-subject residual MS and additive-model df.
  expected <- do.call(rbind,lapply(seq_len(k),function(i) {
    v <- normalized[i,]
    g <- factor(keys$Condition)
    id <- factor(keys$BioReplicate)
    fit <- if (paired) lm(v~0+g+id) else lm(v~0+g)
    if (paired) stopifnot(var(tapply(v,id,mean))>sigma(fit)^2/length(groups))
    C <- cbind(W,matrix(0,nrow(W),length(coef(fit))-ncol(W)))
    effect <- drop(C%*%coef(fit))
    se <- sqrt(diag(C%*%vcov(fit)%*%t(C)))
    df <- df.residual(fit)
    v <- effect/se
    data.frame(Protein=p[i],Label=rownames(W),log2FC=effect,SE=se,DF=df,Tvalue=v,
               pvalue=2*pt(-abs(v),df),ci95_lower=effect-qt(.975,df)*se,
               ci95_upper=effect+qt(.975,df)*se)
  }))
  expected$adj.pvalue <- ave(expected$pvalue,expected$Label,FUN=function(x) p.adjust(x,"BH"))
  saveTable(expected,paste0(mode,"-expected"))
  if (original) {
    tab <- merge(evidence, keys, by.x="Raw.file",by.y="RawFile")
    tab <- data.frame(ProteinName=tab$Proteins,PeptideSequence=gsub("_","",tab$Modified.sequence),
                      PrecursorCharge=tab$Charge,FragmentIon=NA_character_,ProductCharge=NA_real_,
                      IsotopeLabelType="L",Condition=tab$Condition,BioReplicate=tab$BioReplicate,
                      Run=tab$Run,Fraction=1,Intensity=tab$Intensity)
    data <- MSstats::dataProcess(tab,normalization="equalizeMedians",use_log_file=FALSE,verbose=FALSE)
    stopifnot(identical(sort(unique(as.character(data$ProteinLevelData$GROUP))),groups))
    fit <- MSstats::groupComparison(contrast.matrix=W,data=data,use_log_file=FALSE,verbose=FALSE)
    saveTable(fit$ComparisonResult,paste0(mode,"-msstats"))
  }
}
writeLines(R.version.string,file.path(args[1],"version.txt"))
