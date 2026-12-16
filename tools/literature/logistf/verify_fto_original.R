# Verify original fits against archived R model objects on the results host; stdout is aggregate.
args <- commandArgs(trailingOnly=TRUE)
stopifnot(length(args)==1L)
base <- normalizePath(args[1],mustWork=TRUE)
targets <- list("india-rs9939609-additive"="A_dosage","india-rs9939609-categorical"=c("TA","AA"),
                "spain-rs9939609-additive"="A_dosage","spain-rs9939609-categorical"=c("TA","AA"),
                "spain-rs12445162-recessive"="AA")
numerical <- c(estimate=0,std_error=0,covariance=0,profile=0,loglik=0,probability=0)
checked <- setNames(integer(6),names(numerical))
quantity <- function(name,a,b) {
    stopifnot(length(a)==length(b),all(is.finite(a)),all(is.finite(b)))
    checked[name] <<- checked[name]+length(a)
    numerical[name] <<- max(numerical[name],abs(a-b))
}
cases <- 0L
for (design in names(targets)) {
    reference <- readRDS(file.path(base,"direct",design,"original.rds"))
    stopifnot(inherits(reference,"logistf"))
    for (test in targets[[design]]) {
        dir <- file.path(base,"linux-original",paste(design,test,sep="-"))
        tsv <- function(file) read.delim(file.path(dir,paste0(file,".tsv")),check.names=FALSE)
        b <- tsv("coefficients"); v <- tsv("covariance"); q <- tsv("test"); ci <- tsv("profile")
        nm <- names(coef(reference)); j <- match(test,nm); k <- length(nm)
        stopifnot(identical(b$term,nm),identical(q$term,test),q$null_value==0,identical(ci$term,test),ci$confidence==0.95,
                  identical(v$term1,rep(nm,k)),identical(v$term2,rep(nm,each=k)))
        quantity("estimate",b$estimate,as.numeric(coef(reference)))
        quantity("std_error",b$std_error,sqrt(diag(reference$var)))
        quantity("covariance",v$covariance,as.numeric(reference$var))
        quantity("profile",c(ci$lower,ci$upper),c(reference$ci.lower[j],reference$ci.upper[j]))
        quantity("loglik",q$penalized_loglik_full,unname(reference$loglik[1]))
        quantity("probability",q$p_value,unname(reference$prob[j]))
        cases <- cases + 1L
    }
}
stopifnot(cases==7L,all(numerical<1e-8))
cat(jsonlite::toJSON(list(designs=length(targets),selected_term_tests=cases,compared_fields=as.list(checked),
    largest_absolute_difference=as.list(numerical)),auto_unbox=TRUE,digits=NA),"\n")
