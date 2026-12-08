# Inspect each real-data deletion using the operator's original R installation.
args <- commandArgs(trailingOnly=TRUE)
stopifnot(length(args)==3L, !dir.exists(args[3]))
input <- normalizePath(args[1])
source.dir <- normalizePath(args[2])
dir.create(args[3], recursive=TRUE, mode="0700")
out <- normalizePath(args[3])
setwd(source.dir)
source("MomentFunctions.R")
panel <- read.delim(input)
n <- nrow(panel)
blocks <- 100L
width <- n %/% blocks
first <- 1L + (0:(blocks-1L))*width
last <- c(first[-1]-1L,n)
moments <- matrix(NA_real_, nrow=blocks, ncol=8)
for (i in seq_len(blocks)) {
    keep <- seq_len(n) < first[i] | seq_len(n) > last[i]
    moments[i,] <- EstimateK4(panel$L2[keep],panel$Z1[keep],panel$Z2[keep],nargout=8)
}
colnames(moments) <- c("rho","moment31","moment13","intercept12","scale1","scale2","intercept1","intercept2")
report <- as.data.frame(moments)
report$cumulant31 <- report$moment31 - 3*report$rho
report$cumulant13 <- report$moment13 - 3*report$rho
report$first_omitted_row <- first
report$last_omitted_row <- last
options(digits=17, scipen=0)
write.table(report,file.path(out,"jackknife.tsv"),sep="\t",row.names=FALSE,quote=FALSE)
grid <- data.frame(gcp=(-100:100)/100)
grid$statistic <- vapply(grid$gcp,function(point) {
    power <- abs(report$rho)^point
    left <- report$cumulant31*power
    right <- report$cumulant13/power
    scaled <- (left-right)/pmax(1/abs(report$rho),sqrt(left^2+right^2))
    mean(scaled)/(sd(scaled)*sqrt(blocks+1))
},numeric(1))
grid$likelihood <- dt(grid$statistic,df=blocks-2)
grid$posterior_mass <- grid$likelihood/sum(grid$likelihood)
write.table(grid,file.path(out,"posterior.tsv"),sep="\t",row.names=FALSE,quote=FALSE)
