# Verify the sample-only path and the two original equal-total behaviors.
args <- commandArgs(TRUE)
stopifnot(length(args)==2L)
mode <- args[[1]]
work <- args[[2]]
library(hdp)
if (mode == "state") {
    ref <- chains(readRDS(file.path(work,"denovo/input.rds")))
    got <- readRDS(file.path(work,"pack-state-sampled/posterior.rds"))
    stopifnot(length(ref)==length(got))
    for (i in seq_along(ref)) {
        for (fun in list(lik, numcluster, cp_values, clust_categ_counts, clust_dp_counts, hdp_settings)) {
            stopifnot(isTRUE(all.equal(fun(ref[[i]]),fun(got[[i]]),tolerance=0,check.attributes=FALSE)))
        }
        x <- dp(final_hdpState(ref[[i]]))
        y <- dp(final_hdpState(got[[i]]))
        stopifnot(length(x)==length(y))
        for (j in seq_along(x)) stopifnot(identical(x[[j]]@datass,y[[j]]@datass))
    }
    cat("exact saved histories and observations\n")
} else if (mode == "equal") {
    got <- readRDS(file.path(work,"pack-equal/posterior.rds"))
    counts <- read.delim(file.path(work,"edges/equal-counts.tsv"))[-1]
    stopifnot(length(got)==2L)
    for (x in got) {
        state <- final_hdpState(x)
        stopifnot(numdp(state)==5L)
        for (i in seq_len(nrow(counts))) stopifnot(all(tabulate(dp(state)[[i+1L]]@datass,3L)==as.integer(counts[i,])))
    }
    cat("8 observations preserved in each chain\n")
} else if (mode=="prior") {
    priors <- read.delim(file.path(work,"prior/priors.tsv"),check.names=FALSE)
    priors[2,-1] <- c(rep(0,7),.6,.3,.1,rep(0,86))
    x <- t(as.matrix(priors[,-1]))
    write.table(priors,file.path(work,"edges/prior-equal.tsv"),sep="\t",quote=FALSE,row.names=FALSE)
    set.seed(123)
    s <- hdp_prior_init(x,rep(5,2),rep(1,96),c(1,1),c(1,1))
    intended <- colSums(round(x*5))
    actual <- vapply(dp(s)[pseudoDP(s)],numdata,integer(1))
    stopifnot(all(intended==5),all(actual==1))
    cat("Original stored",sum(actual),"of",sum(intended),"rounded prior items\n")
} else stop("Unknown control")
