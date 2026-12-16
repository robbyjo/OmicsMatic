# Compare original logistf 1.26.1 to direct optimization of the grouped Jeffreys likelihood.
# Input: a binary response followed by numeric design columns, expanded from a published table.
args <- commandArgs(trailingOnly = TRUE)
stopifnot(length(args) == 2)
suppressPackageStartupMessages(library(logistf))
stopifnot(as.character(packageVersion("logistf")) == "1.26.1")
data <- read.delim(args[1], check.names = FALSE)
out <- args[2]
stopifnot(dir.create(out, recursive = TRUE))
predictors <- setdiff(names(data), "outcome")
formula <- reformulate(predictors, response = "outcome")
stock <- logistf(formula, data = data)
saveRDS(stock, file.path(out, "original.rds"))
# Work only with the distinct patterns and binomial totals in the independent calculation.
patterns <- aggregate(list(cases=data$outcome, n=rep(1, nrow(data))), data[predictors], sum)
X <- model.matrix(reformulate(predictors), patterns)
score <- function(b, gradient=FALSE) {
    eta <- drop(X %*% b)
    prob <- plogis(eta)
    weight <- patterns$n * prob * (1-prob)
    info <- crossprod(X, X * weight)
    if (gradient) {
        leverage <- rowSums((X %*% solve(info)) * X) * weight
        return(drop(crossprod(X, patterns$cases-patterns$n*prob+(0.5-prob)*leverage)))
    }
    softplus <- pmax(eta,0) + log1p(exp(-abs(eta)))
    sum(patterns$cases*eta - patterns$n*softplus) + as.numeric(determinant(info, logarithm=TRUE)$modulus)/2
}
maximize <- function(initial, fixed=integer(), value=0) {
    free <- setdiff(seq_along(initial),fixed)
    place <- function(v) {b <- initial;b[free] <- v;b[fixed] <- value;b}
    opt <- optim(initial[free], function(v) -score(place(v)),
                 function(v) -score(place(v), TRUE)[free], method="BFGS",
                 control=list(reltol=1e-14,maxit=1000))
    stopifnot(opt$convergence==0)
    b <- place(opt$par)
    list(b=b, ll=score(b))
}
full <- maximize(rep(0,ncol(X)))
p <- plogis(drop(X %*% full$b))
information <- crossprod(X,X*(patterns$n*p*(1-p)))
se <- sqrt(diag(solve(information)))
leverage <- rowSums((X %*% solve(information)) * X) * patterns$n*p*(1-p)
augmented <- crossprod(X,X*((patterns$n+leverage)*p*(1-p)))
augmented_se <- sqrt(diag(solve(augmented)))
write.table(data.frame(term=colnames(X), stock=unname(coef(stock)), independent=full$b,
                       stock_se=sqrt(diag(stock$var)), ordinary_fisher_se=se, augmented_se=augmented_se),
            file=file.path(out,"coefficients.tsv"),sep="\t",row.names=FALSE,quote=FALSE)
estimates <- vector("list",length(predictors))
for(k in seq_along(predictors)) {
    j <- k+1
    orig <- logistftest(stock,test=j,values=0)
    null <- maximize(full$b,j,0)
    lr <- 2*(full$ll-null$ll)
    cutoff <- full$ll-qchisq(.95,1)/2
    crossing <- function(v) maximize(full$b,j,v)$ll - cutoff
    limits <- vapply(c(-1,1),function(side) {
        gap <- 1
        while(crossing(full$b[j]+side*gap)>0) { gap <- gap*2;stopifnot(gap<=64) }
        uniroot(crossing,sort(c(full$b[j],full$b[j]+side*gap)),tol=1e-9)$root
    }, numeric(1))
    estimates[[k]] <- data.frame(term=predictors[k],stock_full=unname(orig$loglik[1]),
                          stock_null=unname(orig$loglik[2]),stock_lr=unname(2*diff(rev(orig$loglik))),
                          stock_p=unname(orig$prob),stock_lower=unname(stock$ci.lower[j]),
                          stock_upper=unname(stock$ci.upper[j]),independent_full=full$ll,
                          independent_null=null$ll,independent_lr=lr,independent_p=pchisq(lr,1,lower.tail=FALSE),
                          independent_lower=limits[1],independent_upper=limits[2])
}
write.table(do.call(rbind,estimates),file=file.path(out,"tests.tsv"),sep="\t",row.names=FALSE,quote=FALSE)
