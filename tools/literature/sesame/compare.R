# Run in the restored four-array directory after the direct and CLI workflows.
args <- commandArgs(trailingOnly=TRUE)
stopifnot(length(args)==2L)
suppressPackageStartupMessages(library(jsonlite))
output <- args[1]
samples <- read.delim(file.path(output,"samples.tsv"))
author <- read.delim("author-betas.tsv.gz",check.names=FALSE)
stopifnot(!anyDuplicated(author$probe))
arrays <- list()
for (i in seq_len(nrow(samples))) {
    id <- samples$sample[i]
    stem <- samples$stem[i]
    fit <- readRDS(file.path(output,paste0(stem,".rds")))
    ref <- readRDS(file.path("original",paste0(id,".beta.rds")))
    direct <- identical(fit$beta,ref) && identical(fit$qc,readRDS(file.path("original",paste0(id,".qc.rds"))))
    export <- read.delim(file.path(output,paste0(stem,".betas.tsv.gz")))
    stopifnot(direct,!anyDuplicated(names(ref)),setequal(names(ref),author$probe),identical(names(ref),export$probe),
              isTRUE(all.equal(unname(ref),export$beta,tolerance=1e-14)))
    x <- ref[author$probe]
    y <- author[[id]]
    finite <- is.finite(x) & is.finite(y)
    arrays[[id]] <- list(probes=length(x),finite_pairs=sum(finite),missing_disagreements=sum(is.na(x)!=is.na(y)),
                         max_abs_difference=max(abs(x[finite]-y[finite])),mean_intensity=fit$qc$mean_intensity,
                         num_na=fit$qc$num_na,num_nondt=fit$qc$num_nondt,direct_qc_and_beta_identical=direct)
}
cn <- readRDS(file.path(output,paste0(samples$stem[samples$sample=="GSM8471743"],".cn.rds")))
same.cn <- identical(cn,readRDS("cn-reference.rds"))
stopifnot(same.cn)
qc <- read.delim(file.path(output,"qc.tsv"))
success <- 1-qc$num_na/qc$num_probes
cutoffs <- c(quantile(qc$num_na,.95),quantile(qc$mean_intensity,.05),quantile(success,.05))
exclude <- qc$num_na>cutoffs[1] & qc$mean_intensity<cutoffs[2] & success<cutoffs[3]
native <- read.delim(file.path(output,"decisions.tsv"))
stopifnot(identical(native$sample,qc$sample),identical(native$decision,ifelse(exclude,"exclude","retain")),
          max(abs(native$num_na_q95-cutoffs[1]),abs(native$intensity_q05-cutoffs[2]),abs(native$success_q05-cutoffs[3]))<1e-10)
na.calls <- read.delim("detection/results/decisions.tsv")
stopifnot(all(is.na(qc$num_nondt)),all(na.calls$decision=="unassessable"))
codes <- read.delim("controls.tsv")
stopifnot(identical(codes$exit,c(3L,3L,3L,2L)))
qualification <- list(arrays=arrays,cn=list(target="GSM8471743",illustrative_controls=c("GSM8471623","GSM8472063"),
                     probes=length(cn$probes),finite_probes=sum(is.finite(cn$probes)),bins=length(cn$signals),
                     segments=nrow(cn$segments),seed=1977L,all_components_identical=same.cn),
                     controls=c(as.list(setNames(codes$exit,codes$case)),list(all_detection_unassessable=TRUE,native_decisions_match_R=TRUE)),
                     scope="Four public arrays. Illustrative copy-number references. Original data and reference membership for the full 548-array experimental cohort were not reconstructed.")
write_json(qualification,args[2],pretty=TRUE,auto_unbox=TRUE,digits=NA,na="null")
