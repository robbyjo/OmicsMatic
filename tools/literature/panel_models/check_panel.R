# Compare prepared study tables with the published R functions. No package installation.
# Usage: Rscript check_panel.R PINNED_SOURCE_DIR NEW_OUTPUT_DIR
a <- commandArgs(trailingOnly=TRUE)
stopifnot(length(a)==2, dir.create(a[2], recursive=TRUE))
for (f in c("ebal-line.searcher.r","ebal-eb.R","ebal-ebalance.R","misty-dominance.manual.R")) {
  source(file.path(a[1], f))
}
set.seed(20261215)
options(digits=17)
emit <- function(x, name) write.table(x, file.path(a[2], paste0(name,".tsv")),
                                      row.names=FALSE, quote=FALSE, sep="\t")
for (i in 1:5) {
  ref <- sample(c(rep(0,150+i), rep(1,81)))
  m <- cbind(sex=rbinom(length(ref),1,.50+.04*ref),
             age=rnorm(length(ref),30+ref,4),
             education=rbinom(length(ref),1,.44+.05*ref))
  ans <- ebalance(Treatment=ref, X=m, constraint.tolerance=1e-8, max.iterations=200, print.level=-1)
  stopifnot(ans$converged)
  w <- rep(1, length(ref))
  w[ref==0] <- ans$w
  emit(data.frame(id=seq_along(ref), ref, m), paste0("balance",i))
  emit(data.frame(weight=w), paste0("weights",i))
  z <- matrix(rnorm(200*(i+2)), 200)
  z[,1] <- z[,1]+z[,2]*.5-z[,3]*.3
  z[,3] <- z[,3]+z[,2]*.4
  colnames(z) <- c("y", paste0("v",seq_len(i+1)))
  r <- cor(z)
  result <- dominance.manual(r, output=FALSE)$result
  emit(data.frame(id=rownames(r),r),paste0("dominance",i))
  emit(data.frame(predictor=rownames(result),result),paste0("importance",i))
}
# Independent normal-interval and two-cohort common-effect controls
b <- c(-.037, .057)
se <- c(.021,.027)
w <- 1/se^2
emit(data.frame(group=c("A","B"),effect=b,se=se), "cohorts")
estimate <- c(b, weighted.mean(b,w))
s <- c(se, 1/sqrt(sum(w)))
emit(data.frame(effect=estimate, se=s, lower=estimate+qnorm(.025)*s, upper=estimate+qnorm(.975)*s), "fixed")
