# SPDX-License-Identifier: GPL-3.0-or-later
# Self-contained synthetic example. First generate inputs, then verify the fitted output.
args <- commandArgs(TRUE)
stopifnot(length(args) >= 2L)
dir <- args[2]
i <- seq_len(16)
id <- paste0("s", i)
x <- round(.10 + i/100, 5)
y <- round(.55*x + c(-.025,.042,-.031,.021,.034,-.04,.011,-.051,
                     .023,.014,-.017,.029,.02,-.01,.02,.03), 5)
if (args[1] == "generate") {
    stopifnot(!file.exists(dir), dir.create(dir))
    flip <- i %% 3 == 0
    swap <- i %% 2 == 0
    input <- data.frame(variant=id, chr=1, bp=c(100000+i[1:15],501001),
                       maf=ifelse(i==14,.01,.22), p_exposure=ifelse(i==15,5e-8,i*1e-12),
                       effect_exposure="A",other_exposure="G",
                       beta_exposure=ifelse(flip,-x,x), se_exposure=.01,
                       effect_outcome=ifelse(swap,"G","A"),other_outcome=ifelse(swap,"A","G"),
                       beta_outcome=ifelse(xor(swap,flip),-y,y),se_outcome=.012)
    v <- rev(id[1:13])
    r <- diag(13)
    dimnames(r) <- list(v,v)
    r["s13","s1"] <- r["s1","s13"] <- -.95
    ld <- data.frame(variant=v,r)
    write.table(input[16:1,],file.path(dir,"summary.tsv"),quote=FALSE,sep="\t",row.names=FALSE)
    write.table(ld[13:1,],file.path(dir,"ld.tsv"),quote=FALSE,sep="\t",row.names=FALSE)
    quit(status=0)
}
stopifnot(args[1]=="verify",length(args)==3L)
iterations <- as.integer(args[3])
get_table <- function(f) read.delim(file.path(dir,f))
leads <- get_table("instruments.tsv")
selected <- get_table("selection.tsv")
stopifnot(identical(leads$variant,id[1:12]),
          identical(leads$beta_exposure,x[1:12]),identical(leads$beta_outcome,y[1:12]),
          identical(selected$status,c("outside_cis","exposure_p","maf","ld",rep("selected",12))),
          selected$blocked_by[4]=="s1")
direct <- list(beta_hat_a=x[1:12],beta_hat_b=y[1:12],sd_a=rep(.01,12),sd_b=rep(.012,12))
fit <- mrlocus::fitSlope(mrlocus::extractForSlope(direct,plot=FALSE),
                         iter=iterations,chains=4,cores=1,seed=4321,refresh=0,
                         control=list(adapt_delta=.99,max_treedepth=12))
expected <- rstan::summary(fit$stanfit)$summary[c("alpha","sigma"),c("mean","sd","2.5%","50%","97.5%")]
observed <- get_table("results.tsv")
stopifnot(identical(observed$parameter,c("alpha","sigma")))
difference <- max(abs(expected - as.matrix(observed[,2:6])))
stopifnot(is.finite(difference),difference<1e-10)
cat(sprintf("Verified selection and 10 posterior statistics. Maximum absolute error %.17g\n",difference))
