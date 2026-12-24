# SPDX-License-Identifier: GPL-3.0-or-later
# Run only the pinned model function and two in-memory data frame transforms
# extracted by verify.py. No notebook setup, cloud, individual data or plots.
suppressPackageStartupMessages(library(dplyr))
args <- commandArgs(trailingOnly=TRUE)
stopifnot(length(args)==2)
setwd(args[1])
source("selection.R")
source("model.R")
source("bins.R")
options(digits=17)
conditions <- c("asthma","ckd","coronary_heart_disease","hypercholesterolemia",
                "breast_cancer","prostate_cancer")
d <- read.delim(args[2], stringsAsFactors=FALSE, colClasses=c(person_id="character"),
                na.strings=c("NA",""), check.names=FALSE)
raw <- paste0(conditions,"_pgs_uncalibrated")
na_remove_cols <- c(raw,paste0("PC",1:15))
d <- select_cohort(d,na_remove_cols)
saved <- list()
optim <- function(...) {
    ans <- stats::optim(...)
    saved[[length(saved)+1L]] <<- ans
    ans
}
d <- calibrate_pgs(d)
stopifnot(length(saved)==6L)
put <- function(tab,file) write.table(tab,file,quote=FALSE,row.names=FALSE,sep="\t",na="NA")
put(d[c("person_id",paste0(conditions,"_pgs"))],"scores.tsv")
models <- do.call(rbind,lapply(seq_along(conditions),function(j) {
    m <- saved[[j]]
    data.frame(trait=conditions[j],used=sum(!is.na(d[[raw[j]]])),loss=m$value,
               fn_count=unname(m$counts[1]),gr_count=unname(m$counts[2]),convergence=m$convergence)
}))
put(models,"models.tsv")
beta <- do.call(rbind,lapply(seq_along(conditions),function(j) {
    a <- saved[[j]]$par
    data.frame(trait=conditions[j],term=c("(Intercept)",paste0("PC",1:10)),
               mean=a[1:11],log_variance=a[12:22])
}))
put(beta,"coefficients.tsv")
bins <- bind_rows(lapply(conditions,function(trait) {
    out <- study_bins(d,trait,paste0(trait,"_pgs"))
    data.frame(trait=trait,out)
}))
put(bins,"deciles.tsv")
# Small exact binary PC reference for the numerical regression test.
binary <- data.frame(PC1=rep(0:1,each=40))
for (col in raw) binary[[col]] <- c(rep(c(6,2),20),rep(c(11,5),20))
saved <- list()
binary <- calibrate_pgs(binary,1)
stopifnot(all.equal(saved[[1]]$value,111.6703791966826,tolerance=1e-11),
          all(saved[[1]]$counts==c(42,14)))
