# Restore relocated raw Stan CSVs and rerun the original hypothesis test.
args <- commandArgs(TRUE)
suppressPackageStartupMessages(library(sccomp))
input <- normalizePath(args[1])
result <- normalizePath(args[2])
out <- args[3]
a <- readRDS(file.path(input,"test.rds"))
source(file.path(result,"original/restore.R"))
b <- restore_sccomp(file.path(result,"original"))
assert_same <- function(x,y) {
    if (!isTRUE(all.equal(as.data.frame(x),as.data.frame(y),tolerance=1e-14,check.attributes=FALSE)))
        stop("Direct and packaged scientific objects differ")
}
sa <- as.data.frame(a[vapply(a,is.atomic,logical(1))])
sb <- as.data.frame(b[vapply(b,is.atomic,logical(1))])
assert_same(sa,sb)
assert_same(attr(a,"truncation_df2"),attr(b,"truncation_df2"))
a_mat <- attr(a,"fit")$draws(format="matrix")
b_mat <- attr(b,"fit")$draws(format="matrix")
stopifnot(identical(colnames(a_mat),colnames(b_mat)),identical(dim(a_mat),dim(b_mat)),
          all(a_mat==b_mat | (is.na(a_mat) & is.na(b_mat))))
pb <- read.delim(gzfile(file.path(result,"posterior-draws.tsv.gz")),check.names=FALSE)
get <- function(fun,component) {
    t <- fun(a,NULL)
    if (!"parameter" %in% names(t)) return(NULL)
    data.frame(cell_group=as.character(t$cell_group),parameter=as.character(t$parameter),component=component,
               draw=t$.draw,value=t$.value,chain=t$.chain)
}
pa <- rbind(get(sccomp:::get_abundance_contrast_draws,"composition"),
            get(sccomp:::get_variability_contrast_draws,"variability"))
ids <- as.data.frame(posterior::as_draws_df(attr(a,"fit")$draws(variables="beta[1,1]")))
ix <- match(pa$draw,ids$.draw)
stopifnot(!anyNA(ix),!anyDuplicated(ids$.draw))
pa$chain <- ids$.chain[ix]
pa$iteration <- ids$.iteration[ix]
assert_same(pa,pb)
again <- sccomp_test(b,percent_false_positive=5,test_composition_above_logit_fold_change=.1)
assert_same(sa,again[vapply(again,is.atomic,logical(1))])
obs <- attr(a,"truncation_df2")
write.table(data.frame(table_rows=nrow(sa),scalar_columns=ncol(sa),observations=nrow(obs),
  flagged=if("outlier" %in% names(obs))sum(obs$outlier) else NA_integer_,
  final_stan_csvs=length(attr(b,"fit")$output_files()),draws=nrow(a_mat),
  stan_variables=ncol(a_mat),original_draw_values=length(a_mat),tested_coefficient_draws=nrow(pa),
  retested_after_relocation=TRUE),out,sep="\t",quote=FALSE,row.names=FALSE)
