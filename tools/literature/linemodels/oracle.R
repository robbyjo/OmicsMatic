# SPDX-License-Identifier: GPL-3.0-or-later
# Rscript --vanilla oracle.R INPUT NEW [all|ukb] or oracle.R --example NEW
args <- commandArgs(trailingOnly=TRUE)
if (!(length(args) %in% 2:3)) stop("Supply INPUT NEW [all|ukb] or --example NEW")
options(digits=17)
if (!requireNamespace("linemodels",quietly=TRUE)) {
    message("SKIP3. Install linemodels 0.4.0 for the software comparison.")
    quit(status=3)
}
stopifnot(as.character(packageVersion("linemodels"))=="0.4.0")
library(linemodels)
out <- args[2]
if (file.exists(out)) stop("Use a fresh output directory")
training <- if(length(args)==3L) args[3] else "all"
stopifnot(training %in% c("all","ukb"))
example <- args[1]=="--example"
if (example) {
    data(linemodels.ex1,package="linemodels")
    d <- linemodels.ex1
    raw <- data.frame(TRAIT=paste0("example",seq_len(nrow(d))),X=d$beta1,X_SE=d$se1,
                      Y=d$beta2,Y_SE=d$se2)
    dat <- data.frame(TRAIT=raw$TRAIT,FEMALE=raw$X,FEMALE_SE=raw$X_SE,MALE=raw$Y,
                      MALE_SE=raw$Y_SE,REGION="custom")
    mods <- data.frame(MODEL=c("same","opposite","shallow"),SCALE=c(.2,.1,.15),
                       SLOPE=c(1,-1,.25),COR=c(.95,.98,.9),PRIOR=c(.2,.3,.5))
} else {
    dat <- read.delim(args[1],stringsAsFactors=FALSE,check.names=FALSE,
                      quote="",comment.char="",colClasses="character")
    stopifnot(setequal(unique(dat$REGION),c("X","autosome")))
    for (k in c("FEMALE","FEMALE_SE","MALE","MALE_SE")) dat[[k]] <- as.numeric(dat[[k]])
}
parameters <- posteriors <- list()
for (region in unique(dat$REGION)) {
    d <- dat[dat$REGION==region,]
    X <- as.matrix(d[,c("FEMALE","MALE")])
    SE <- as.matrix(d[,c("FEMALE_SE","MALE_SE")])
    keep <- training=="all" | !startsWith(d$TRAIT,"FinnGen:")
    stopifnot(sum(keep)>1,!anyDuplicated(d$TRAIT),all(is.finite(X)),all(is.finite(SE)),all(SE>0))
    x <- X[keep,,drop=FALSE]
    se <- SE[keep,,drop=FALSE]
    if (!example) {
        slopes <- c(2,1.75,.5) / (if (region=="X") 1 else 2)
        mods <- data.frame(MODEL=c("F-XCI","E-XCI","N-XCI"),SCALE=max(apply(x,2,sd)),
                           SLOPE=slopes,COR=.999,PRIOR=1/3)
    }
    err <- if (example) 0.15 else 0
    scales <- mods$SCALE
    w <- mods$PRIOR
    for (stage in c("initial","shared","separate")) {
        if (stage!="initial") {
            fit <- line.models.optimize(x,se,par.include=list(scales=rep(TRUE,3)),
                    force.same.scales=stage=="shared",init.scales=scales,
                    init.slopes=mods$SLOPE,init.cors=mods$COR,model.names=mods$MODEL,
                    model.priors=w,r.lkhood=err,print.steps=0)
            scales <- fit$scales
            w <- as.numeric(fit$weights)
        }
        ll <- linemodels:::line.models.loglkhood(x,se,scales,mods$SLOPE,mods$COR,
                                                  model.priors=w,r.lkhood=err)
        parameters[[length(parameters)+1L]] <- data.frame(REGION=region,STAGE=stage,MODEL=mods$MODEL,
                SLOPE=mods$SLOPE,COR=mods$COR,SCALE=scales,WEIGHT=w,LOGLIK=ll)
    }
    predict.models <- function(prior) line.models(X,SE,scales,mods$SLOPE,mods$COR,
                                      model.names=mods$MODEL,model.priors=prior,r.lkhood=err)
    pp <- predict.models(mods$PRIOR)
    fitted <- predict.models(w)
    posteriors[[region]] <- data.frame(REGION=region,TRAIT=rep(d$TRAIT,each=3),
            MODEL=mods$MODEL,PRIOR=mods$PRIOR,PROBABILITY=as.vector(t(pp)),
            FITTED_PROBABILITY=as.vector(t(fitted)))
}
if (!dir.create(out)) stop("Use a fresh output directory")
emit <- function(d,file) write.table(d,file.path(out,file),sep="\t",quote=FALSE,row.names=FALSE)
emit(do.call(rbind,parameters),"parameters.tsv")
emit(do.call(rbind,posteriors),"posterior.tsv")
if (example) {
    emit(raw,"example.tsv")
    emit(mods,"models.tsv")
}
