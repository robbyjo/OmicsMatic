# Independent source-generated beta and mu for precisely the same draws, without reconstructing RNG order.
args <- commandArgs(TRUE)
suppressPackageStartupMessages(library(sccomp))
cmdstanr::set_cmdstan_path(Sys.getenv("CMDSTAN"))
fit <- readRDS(args[1])
d <- read.delim(args[2])
dest <- args[3]
dir.create(dest)
model <- attr(fit,"model_input")
formula <- attr(fit,"formula_composition")
new <- unique(d[c("sample",all.vars(formula))])
x <- model.matrix(formula,new)
groups <- colnames(model$y)
set.seed(917)
rng <- sccomp:::replicate_data(fit,formula_composition=formula,formula_variability=~1,new_data=new,
    number_of_draws=40,mcmc_seed=917L,cores=1L)
beta <- sccomp:::draws_to_tibble_x_y(rng,"my_beta","C","M")
mu <- sccomp:::draws_to_tibble_x_y(rng,"mu","M","N")
write_tsv <- function(x,n) write.table(x,file.path(dest,n),sep="\t",row.names=FALSE,quote=FALSE)
write_tsv(data.frame(sample=new$sample,x,check.names=FALSE),"design.tsv")
write_tsv(data.frame(chain=beta$.chain,draw=beta$.draw,parameter=colnames(x)[beta$C],
    cell_group=groups[beta$M],beta=beta$.value),"coefficients.tsv")
write_tsv(data.frame(sample=new$sample[mu$N],cell_group=groups[mu$M],
    chain=mu$.chain,draw=mu$.draw,proportion=mu$.value),"predictions.tsv")
stopifnot(nrow(beta)==40*ncol(x)*length(groups),nrow(mu)==40*nrow(new)*length(groups))
