# Independent references on supplied numerical fixtures. Run from verify.py.
options(digits=17, warn=1)
pkgs <- c("boot", "pROC", "fmsb", "cocor")
versions <- vapply(pkgs, function(x) as.character(packageVersion(x)), character(1))
writeLines(c(R.version.string, paste(pkgs,versions)), "runtime.txt")
read <- function(name) read.delim(paste0(name, ".tsv"),check.names=FALSE)
emit <- function(name, x) write.table(x, paste0(name,".ref"), quote=FALSE, row.names=FALSE, sep="\t")
d <- read("roc")
r <- lapply(d[c("baseline","new","third")], function(s)
    pROC::roc(d$outcome,s,levels=c(0,1),direction="<",quiet=TRUE))
emit("auc", do.call(rbind,lapply(r, function(a) {
    ci <- as.numeric(pROC::ci.auc(a,method="delong"))
    c(auc=ci[2],se=sqrt(pROC::var(a)),lower95=ci[1],upper95=ci[3])
})))
emit("curve", do.call(rbind,lapply(r,function(a)
    data.frame(threshold=a$thresholds,sensitivity=a$sensitivities,specificity=a$specificities))))
emit("paired", do.call(rbind,lapply(r[-1], function(a) {
    b <- r[[1]]
    test <- pROC::roc.test(a,b,method="delong",paired=TRUE)
    delta <- as.numeric(a$auc)-as.numeric(b$auc)
    c(delta=delta,se=sqrt(pROC::var(a)+pROC::var(b)-2*pROC::cov(a,b)),
      lower95=unname(test$conf.int[1]),upper95=unname(test$conf.int[2]),
      z=as.numeric(test$statistic),p=test$p.value)
})))
fits <- list(glm(outcome ~ baseline,data=d,family=binomial()),
             glm(outcome ~ baseline+new,data=d,family=binomial()),
             glm(outcome ~ baseline+new+third,data=d,family=binomial()))
fits[[3]]$null.deviance <- deviance(fits[[1]])
emit("nagelkerke",do.call(rbind,lapply(fits,function(f)
    c(n=nobs(f),null_deviance=f$null.deviance,deviance=deviance(f),
      r2=as.numeric(fmsb::NagelkerkeR2(f)$R2)))))
groups <- read("groups")
for (alternative in c("two.sided","greater","less")) {
    results <- lapply(seq_len(nrow(groups)),function(i) {
        g <- groups[i,]
        a <- cocor::cocor.indep.groups(g$r1,g$r2,g$n1,g$n2,alternative=alternative)
        c(difference=g$r1-g$r2,z=as.numeric(a@fisher1925$statistic),
          p=as.numeric(a@fisher1925$p.value),lower95=as.numeric(a@zou2007$conf.int[1]),
          upper95=as.numeric(a@zou2007$conf.int[2]))
    })
    emit(alternative,do.call(rbind,results))
}

d <- read("models")
d$fixed <- residuals(lm(x~covariate,d))
ordinary <- function(data,i) {
    z <- data[i,]
    a <- cor(z$y,z$first)
    b <- cor(z$y,z$second)
    c(a,a^2,b,b^2,a-b,a^2-b^2)
}
partial <- function(data,i) {
    z <- data[i,]
    a <- summary(lm(y~covariate+other,z))
    b <- summary(lm(y~covariate+other+score,z))
    c(1-(1-b$r.squared)/(1-a$r.squared),1-(1-b$adj.r.squared)/(1-a$adj.r.squared))
}
resid_compare <- function(data,i) {
    z <- data[i,]
    z$refit <- residuals(lm(x~covariate,z))
    c(cor(z$y,z$fixed)-cor(z$y,z$x),
      summary(lm(y~refit,z))$r.squared-summary(lm(y~x,z))$r.squared)
}
methods <- list(bootstrap=ordinary, partial=partial, residual=resid_compare)
for (mode in names(methods)) {
    RNGkind("Mersenne-Twister", "Inversion", "Rejection")
    set.seed(123)
    b <- boot::boot(d,methods[[mode]],R=1199)
    emit(mode,do.call(rbind,lapply(seq_along(b$t0), function(i) {
        ci <- boot::boot.ci(b,type=c("norm","perc"),index=i)
        c(estimate=b$t0[i],valid=nrow(b$t),bias=mean(b$t[,i])-b$t0[i],se=sd(b$t[,i]),
          normal_lower95=ci$normal[1,2],normal_upper95=ci$normal[1,3],
          percentile_lower95=ci$percent[1,4],percentile_upper95=ci$percent[1,5],
          fraction_nonpositive=if (mode=="residual" || i>4) 1-mean(b$t[,i]>0) else NA_real_)
    })))
}
