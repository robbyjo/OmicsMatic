# Run after the packaged CLI on the same study cohort, in the selected upstream R library.
a <- commandArgs(trailingOnly=TRUE)
stopifnot(length(a)==4)
profile <- a[1]; cohort <- a[2]; variant <- a[3]; out <- a[4]
suppressPackageStartupMessages(library(crumblr))
suppressPackageStartupMessages(library(variancePartition))
stopifnot(as.character(packageVersion("crumblr")) == profile)
options(digits=17)
read <- function(path) read.delim(path,check.names=FALSE,row.names=1,quote="",comment.char="")
counts <- as.matrix(read(file.path("study",paste0(cohort,"-counts.tsv"))))
metadata <- read(file.path("study",paste0(cohort,"-metadata.tsv")))
stopifnot(identical(rownames(counts),rownames(metadata)))
custom <- variant=="custom"
binary <- variant=="binary"
cr <- if (custom && profile=="1.4.5") crumblr(counts,pseudocount=1,tau=2,max.ratio=3,quant=.25) else
      if (custom) crumblr(counts,pseudocount=1,tau=2) else
      if (binary) crumblr(counts,method="clr_2class") else crumblr(counts)
checks <- list()
compare <- function(label,x,y) {
    x <- as.matrix(x); y <- as.matrix(y)
    stopifnot(identical(dim(x),dim(y)),identical(rownames(x),rownames(y)),identical(colnames(x),colnames(y)),
              identical(is.na(x),is.na(y)),all(is.finite(x[!is.na(x)])),all(is.finite(y[!is.na(y)])))
    d <- abs(x-y)
    checks[[label]] <<- data.frame(check=label,n=sum(!is.na(d)),max_abs=max(d,na.rm=TRUE),
                                  max_scaled=max(d/pmax(1,abs(y)),na.rm=TRUE))
}
getout <- function(file) read(file.path(out,"results",file))
compare("CLR",getout("clr.tsv"),cr$E)
compare("precision",getout("weights.tsv"),cr$weights)
if (profile=="0.99.6") compare("studentized",getout("studentized.tsv"),studentize(cr)) else
    compare("standardized",getout("standardized.tsv"),standardize(cr))
if (!custom && !binary) {
    trend <- variant=="trend"
    disorder <- cohort=="disorder"
    if (disorder) metadata$diagnosis <- relevel(factor(metadata$diagnosis),"CTRL")
    f <- if (trend) ~Sex + Source + scale(PMI) else if (disorder) ~scale(Age) + Sex + diagnosis else
        if (cohort=="lifespan-development") ~log2(Age+1) + Sex + scale(PMI) else ~log2(Age+1) + Sex + scale(PMI) + Source
    term <- if (trend) "Sexmale" else if (disorder) "diagnosisAD" else "log2(Age + 1)"
    fit <- dream(cr,f,metadata,BPPARAM=BiocParallel::SerialParam())
    compare("residuals",getout("residuals.tsv"),fit$residuals)
    stopifnot(identical(class(fit)[1],"MArrayLM"))
    fit <- limma::eBayes(fit)
    tab <- limma::topTable(fit,coef=term,number=Inf,sort.by="none")
    compare("model",getout("coefficients.tsv"),tab)
    if (trend) {
        trends <- t(vapply(seq_len(nrow(fit$residuals)),function(i) {
            y <- fit$residuals[i,]; age <- metadata[colnames(fit$residuals),"Age"]
            m <- lm(y~log2(age+1)); s <- coef(summary(m))[2,]
            c(linear_BIC=BIC(lm(y~age)),log_BIC=BIC(m),log_age_slope=unname(s[1]),P.Value=unname(s[4]))
        },numeric(4)))
        rownames(trends) <- rownames(fit$residuals)
        trends <- cbind(trends,adj.P.Val=p.adjust(trends[,"P.Value"],method="BH"))
        compare("residual_age_trends",getout("age-trends.tsv"),trends)
    } else {
        g <- if (cohort=="lifespan") "all" else sub("^lifespan-","",cohort)
        if (disorder) {
            refs <- read.delim("study/published-disorders.tsv",check.names=FALSE)
            codes <- c(AD="AD",BD="BD",DLBD="DLBD",FTD="FTD",PD="PD",SCZ="SCZ",Tau="Tauopathy",Vas="Vascular")
            effect <- do.call(rbind,lapply(names(codes),function(code) {
                t <- limma::topTable(fit,coef=paste0("diagnosis",codes[[code]]),number=Inf,sort.by="none")
                ref <- subset(refs,AnnoLevel=="subclass" & coef==code)
                i <- match(rownames(t),ref$assay)
                stopifnot(!anyNA(i))
                data.frame(contrast=code,population=rownames(t),computed=t$logFC,published=ref$estimate[i],
                           computed_fdr=t$adj.P.Val,published_fdr=ref$FDR[i])
            }))
        } else {
            ref <- read(file.path("study",paste0("published-",g,".tsv")))[rownames(tab),]
            stopifnot(!anyNA(ref$logFC))
            effect <- data.frame(contrast=g,population=rownames(tab),computed=tab$logFC,published=ref$logFC,
                                 computed_fdr=tab$adj.P.Val,published_fdr=ref$adj.P.Val)
        }
        write.table(effect,file.path(out,"publication-comparison.tsv"),quote=FALSE,row.names=FALSE,sep="\t")
    }
}
report <- do.call(rbind,checks)
write.table(report,file.path(out,"direct-comparison.tsv"),sep="\t",quote=FALSE,row.names=FALSE)
stopifnot(all(report$max_scaled < 1e-8))
