# SPDX-License-Identifier: GPL-3.0-or-later
# Rscript reference.R INPUT_DIRECTORY NEW_DIRECTORY
args <- commandArgs(TRUE)
stopifnot(length(args)==2L,dir.exists(args[1]),!file.exists(args[2]),dir.create(args[2]))
library(VGAM)
library(betareg)
stopifnot(packageDescription("VGAM")$Version %in% c("1.1-6","1.1-15"),
          packageDescription("betareg")$Version == "3.2-6")
options(digits=17,contrasts=c("contr.treatment","contr.poly"))
writeLines(c(R.version.string,packageDescription("VGAM")$Version,packageDescription("betareg")$Version),
           file.path(args[2],"versions.txt"))
save.table <- function(x,name) {
    write.table(x,file.path(directory,paste0(name,".tsv")),sep="\t",quote=FALSE,row.names=FALSE)
}
wald <- function(estimate,se) {
    z <- estimate/se
    data.frame(estimate,se,z,p=2*pnorm(-abs(z)),lower=estimate-qnorm(.975)*se,upper=estimate+qnorm(.975)*se)
}
result <- function(fit,n,p) {
    ll <- as.numeric(logLik(fit))
    save.table(data.frame(rows=n,parameters=p,log_likelihood=ll,aic=2*(p-ll)),"fit")
}
for (key in c("wgs","ffpe")) {
    directory <- file.path(args[2],key)
    stopifnot(dir.create(directory))
    d <- read.delim(file.path(args[1],paste0(key,".txt")),stringsAsFactors=FALSE)
    if (key=="wgs") {
        d$Tissue <- relevel(factor(d$Tissue),"Cancer")
        who <- d$Patient
        form <- PropBurden ~ SampleType + Tissue + Patient + Escape + Purity
    } else {
        d$SampleType <- relevel(factor(d$SampleType),"superficial")
        who <- d$PatientEPICC
        form <- PropBurden ~ SampleType + Patient + Purity
    }
    d$Patient <- relevel(factor(paste0("=",who)),"=C531")
    keep <- complete.cases(d[all.vars(form)])
    fit <- betareg(form,data=d,na.action=na.omit)
    b <- coef(fit,model="mean")
    phi <- coef(fit,model="precision")
    terms <- c(names(b),"(phi)")
    cf <- data.frame(component=c(rep("mean",length(b)),"precision"),
                     term=terms,wald(unname(c(b,phi)),sqrt(diag(vcov(fit)))))
    save.table(cf,"coefficients")
    save.table(data.frame(row=which(keep),id=d$Sample[keep],observed=d$PropBurden[keep],
                          fitted=fitted(fit),precision=predict(fit,type="precision")),"estimates")
    patient <- b[startsWith(names(b),"Patient")]
    ix <- c(which.min(patient),which.max(patient))
    save.table(data.frame(position=c("min","max"),term=names(patient)[ix],estimate=patient[ix]),"extremes")
    result(fit,sum(keep),length(terms))
}

# P128 controls use the model structure only. None of these rows is a study participant.
set.seed(128137)
n <- 1300L
d <- data.frame(id=sprintf("synthetic%04d",seq_len(n)),prs=rnorm(n),age=rnorm(n,71,6),
                sex=sample(c("F","M"),n,TRUE),education=sample(8:20,n,TRUE),
                e4=rbinom(n,2,.22),e2=rbinom(n,2,.12),
                ancestry=sample(c("g1","g2","g3"),n,TRUE))
pc <- paste0("pc",1:10)
d[pc] <- as.data.frame(matrix(rnorm(n*10),n))
scores <- with(d,cbind(-1+.1*prs+.04*(age-71)+.3*(sex=="M"),
           -.3+.25*prs+.45*e4-.22*e2+.13*(ancestry=="g3")+.04*pc2,
           -.1+.51*prs+.22*e4+.02*(education-12)+.06*pc1,0))
categories <- c("neg_pos","pos_neg","pos_pos","neg_neg")
d$AT <- apply(scores,1,function(s) sample(categories,1,prob=exp(s)))
d$age[9] <- NA
d$pc3[12] <- NA
d$sex[17] <- NA
directory <- args[2]
save.table(d,"synthetic")
d <- read.delim(file.path(directory,"synthetic.tsv"),stringsAsFactors=FALSE)
d$row <- seq_len(nrow(d))
d <- d[complete.cases(d),]
d$AT <- factor(d$AT,levels=categories)
for (subset in c("all","F","M")) {
    key <- switch(subset,all="vgam",F="stratum-1",M="stratum-2")
    directory <- file.path(args[2],key)
    stopifnot(dir.create(directory))
    z <- if (subset=="all") d else d[d$sex==subset,]
    terms <- c("prs","age",if (subset=="all") "sex","education","e4","e2","ancestry",pc)
    form <- reformulate(terms,response="AT")
    fit <- vglm(form,multinomial(refLevel="(Last)"),data=z,control=vglm.control(epsilon=1e-11,maxit=100))
    b <- coef(fit)
    V <- vcov(fit)
    x <- model.matrix(form,z)
    nr <- nrow(z)
    M <- length(categories)-1L
    stopifnot(max(abs(unname(coef(fit,matrix=TRUE))-matrix(b,ncol=M,byrow=TRUE)))<1e-10)
    result(fit,nr,length(b))
    # Audit the covariance independently using the final fitted weights.
    fitted.prob <- fitted(fit)[,categories,drop=FALSE]
    information <- matrix(0,nrow=length(b),ncol=length(b))
    for (a in seq_len(M)) for (h in seq_len(M)) {
        w <- fitted.prob[,a]*((a==h)-fitted.prob[,h])
        information[seq(a,length(b),by=M),seq(h,length(b),by=M)] <- crossprod(x,w*x)
    }
    final <- data.frame(category=rep(categories[1:M],ncol(x)),term=rep(colnames(x),each=M),
                        se=sqrt(diag(solve(information))))
    save.table(final,"information")
    cf <- data.frame(category=rep(categories[1:M],ncol(x)),term=rep(colnames(x),each=M),
                     wald(b,sqrt(diag(V))))
    save.table(cf,"coefficients")
    fit.p <- predict(fit,type="response")[,categories]
    save.table(data.frame(row=z$row,id=z$id,observed=z$AT,category=rep(categories,each=nr),
                          probability=as.vector(fit.p)),"estimates")
    save.table(data.frame(category=categories,count=as.vector(table(z$AT)),
                          proportion=as.vector(table(z$AT))/nr),"observed")
    margins <- NULL
    for (point in c(-2,-1,0,1,2)) {
        at <- z
        at$prs <- point
        probabilities <- colMeans(predict(fit,newdata=at,type="response")[,categories])
        X <- model.matrix(form,at)
        # Numerical gradient of the standardized predictions, independent of the Java analytic derivative.
        f <- function(theta) {
            t <- cbind(exp(X %*% matrix(theta,ncol=M,byrow=TRUE)),1)
            colMeans(t/rowSums(t))
        }
        stopifnot(max(abs(probabilities-f(b)))<1e-10)
        delta <- diag(1e-5/pmax(1,apply(abs(X),2,max))[rep(seq_len(ncol(X)),each=M)])
        jac <- vapply(seq_along(b),function(j) (f(b+delta[,j])-f(b-delta[,j]))/(2*delta[j,j]),numeric(M+1))
        se <- sqrt(diag(jac %*% V %*% t(jac)))
        margins <- rbind(margins,data.frame(score=point,category=categories,probability=probabilities,se=se,
                lower=pmax(0,probabilities-qnorm(.975)*se),upper=pmin(1,probabilities+qnorm(.975)*se)))
    }
    save.table(margins,"marginal")
}
