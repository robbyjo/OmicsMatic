# Numeric inference and hypothesis testing are performed by unmodified sccomp 2.0.0.
args <- commandArgs(TRUE)
input <- args[1]
opt <- setNames(args[seq(3, length(args), 2)], args[seq(2, length(args), 2)])
options(digits=17, warn=1)
diagnose <- function(message, code=2L) {
    writeLines(message, "diagnosis.txt")
    quit(save="no", status=code)
}
write_tsv <- function(x, path) {
    stream <- if (grepl("\\.gz$", path)) gzfile(path, "wt") else file(path, "wt")
    on.exit(close(stream))
    write.table(as.data.frame(x), stream, sep="\t", quote=FALSE, row.names=FALSE, na="NA")
}
if (!requireNamespace("sccomp", quietly=TRUE) || as.character(packageVersion("sccomp")) != "2.0.0" ||
    !requireNamespace("cmdstanr", quietly=TRUE) || !requireNamespace("posterior", quietly=TRUE))
    diagnose("Install sccomp 2.0.0, cmdstanr and posterior into the selected R library", 3L)
suppressPackageStartupMessages(library(sccomp))
cspath <- Sys.getenv("CMDSTAN")
if (nzchar(cspath)) tryCatch(cmdstanr::set_cmdstan_path(cspath), error=function(e)
    diagnose("The selected CmdStan installation is incomplete. Restore CmdStan and set --cmdstan", 3L))
if (is.null(tryCatch(cmdstanr::cmdstan_version(error_on_NA=TRUE),error=function(e) NULL)))
    diagnose("Install CmdStan and its C++ toolchain, then select --cmdstan", 3L)

d <- read.delim(input, stringsAsFactors=FALSE, check.names=FALSE, colClasses="character", na.strings=character())
proportions <- identical(opt[["input-scale"]],"proportions")
abundance <- if (proportions) "proportion" else "count"
required <- c("sample","cell_group",abundance)
if (!all(required %in% names(d)) || anyDuplicated(names(d)) || !nrow(d))
    diagnose(paste0("Supply a nonempty table with unique sample,cell_group,",abundance," column headers and design fields"))
if (any(!nzchar(trimws(d$sample))) || any(!nzchar(trimws(d$cell_group))) || anyDuplicated(d[c("sample","cell_group")]))
    diagnose("Supply unique, nonempty sample and cell_group pairs. Sum duplicate categories before fitting")
n <- suppressWarnings(as.numeric(d[[abundance]]))
if (proportions) {
    if (any(!is.finite(n) | n<0 | n>1)) diagnose("Supply finite proportions between zero and one")
    d[[abundance]] <- n
} else {
    if (any(!is.finite(n) | n<0 | n!=floor(n) | n>.Machine$integer.max))
        diagnose("Counts must be nonnegative integers within the original Stan integer range")
    if (max(n)<=1) diagnose("sccomp 2.0.0 would treat these zero/one counts as continuous proportions. Supply original multi-cell abundance counts to use the count likelihood")
    d[[abundance]] <- as.integer(n)
}
if (length(unique(d$sample))<2L || length(unique(d$cell_group))<2L ||
    nrow(d)!=length(unique(d$sample))*length(unique(d$cell_group)))
    diagnose("Use at least two samples and groups and supply every sample-group pair. Add zero only when the measured group was genuinely absent")
by_sample <- tapply(n,d$sample,sum)
if (proportions && any(abs(by_sample-1)>sqrt(.Machine$double.eps)))
    diagnose("Proportions must sum to one per sample. Verify denominators and supply all groups from the same sample")
if (any(by_sample<=0 | by_sample>.Machine$integer.max) || any(tapply(n,d$cell_group,sum)==0))
    diagnose("Check totals. Each sample and group needs positive observed abundance, and each count total must fit a Stan integer")

allowed <- c("~","+","-","*",":","/","|","(")
check_term <- function(term, fields) {
    if (is.name(term)) return(as.character(term) %in% fields)
    if (is.numeric(term)) return(length(term)==1L && term %in% c(0,1))
    is.call(term) && as.character(term[[1]]) %in% allowed &&
        all(vapply(as.list(term)[-1],check_term,logical(1),fields=fields))
}
formula_for <- function(name) {
    form <- tryCatch(as.formula(opt[[name]]),error=function(e) NULL)
    if (is.null(form) || length(form)!=2 || !check_term(form,setdiff(names(d),required)))
        diagnose("Use one-sided model formulae containing only named design columns, model operators and intercept 0 or 1")
    form
}
composition <- formula_for("composition")
variability <- formula_for("variability")
for (col in unique(c(all.vars(composition),all.vars(variability)))) {
    if (any(d[[col]] %in% c("","NA")) || any(vapply(split(d[[col]],d$sample),function(x) length(unique(x))!=1L,logical(1))))
        diagnose("Each model covariate must be present and constant within each sample. Correct sample metadata and retry")
    d[[col]] <- type.convert(d[[col]],as.is=TRUE)
}
# Fixed-effect designs model samples. Random-effect terms are validated by the original package.
for (f in list(composition,variability)) if (!("|" %in% all.names(f))) {
    x <- tryCatch(model.matrix(f,d[!duplicated(d$sample),,drop=FALSE]),error=function(e) NULL)
    if (is.null(x) || ncol(x)==0L || qr(x)$rank<ncol(x))
        diagnose("The fixed-effect design is empty or rank deficient. Check condition levels and confounded covariates")
}
settings <- list(cores=as.integer(opt[["cores"]]), mcmc_seed=as.integer(opt[["seed"]]),
    inference_method=opt[["method"]], max_sampling_iterations=as.integer(opt[["max-sampling-iterations"]]),
    percent_false_positive=100*as.numeric(opt[["false-positive-rate"]]), verbose=FALSE)
set.seed(settings$mcmc_seed)
dir.create("original")
if (proportions && any(n==1)) writeLines("The original beta analysis received exact unit proportions and did not finish. Inspect caller.log for sampler initialization or boundary conditions. Supply actual counts when they are available.","diagnosis.txt")
warning_total <- 0L
capture_warnings <- function(expr) withCallingHandlers(expr,warning=function(w) {
    warning_total <<- warning_total+1L
})
estimate <- capture_warnings(do.call(sccomp_estimate,c(list(.data=d,formula_composition=composition,
    formula_variability=variability,.sample=quote(sample),.cell_group=quote(cell_group),.abundance=as.name(abundance),
    output_directory="original/estimate"),settings)))
remove <- identical(opt[["remove-outliers"]],"true")
if (remove) estimate <- capture_warnings(do.call(sccomp_remove_outliers,
    c(list(.estimate=estimate,output_directory="original/outlier-refit"),settings)))
result <- capture_warnings(sccomp_test(estimate, percent_false_positive=settings$percent_false_positive,
    test_composition_above_logit_fold_change=as.numeric(opt[["threshold"]])))
scalar <- result[vapply(result,is.atomic,logical(1))]
if (!nrow(scalar) || !all(c("cell_group","parameter","c_effect","c_pH0","c_FDR") %in% names(scalar)) ||
    !any(is.finite(scalar$c_effect))) diagnose("The original fit produced no reportable composition effects. Check data and model diagnostics")
write_tsv(scalar,"results.tsv")
obs <- as.data.frame(attr(result,"truncation_df2"))
if (nrow(obs)!=nrow(d) || anyDuplicated(obs[c("sample","cell_group")]))
    diagnose("The original output did not retain all measured sample-group observations. Check the model inputs")
write_tsv(obs[vapply(obs,is.atomic,logical(1))],"observations.tsv")
draw_table <- function(x,component) {
    if (!all(c("parameter",".draw",".chain",".value") %in% names(x))) return(NULL)
    data.frame(cell_group=x$cell_group,parameter=x$parameter,component=component,draw=x$.draw,value=x$.value,chain=x$.chain)
}
draws <- rbind(draw_table(sccomp:::get_abundance_contrast_draws(result,NULL),"composition"),
               draw_table(sccomp:::get_variability_contrast_draws(result,NULL),"variability"))
if (is.null(draws) || !nrow(draws) || any(!is.finite(draws$value)))
    diagnose("The original model provided missing or nonfinite coefficient draws. Inspect private caller.log before interpreting effects")
stan <- attr(result,"fit")
raw_ids <- as.data.frame(posterior::as_draws_df(stan$draws(variables="beta[1,1]")))[c(".draw",".chain",".iteration")]
indices <- match(draws$draw,raw_ids$.draw)
if (anyDuplicated(raw_ids$.draw) || anyNA(indices) || anyNA(raw_ids))
    diagnose("Original coefficient draws could not be matched to unique raw Stan chains and iterations. Retain the raw fit and inspect the sampler output")
draws$chain <- raw_ids$.chain[indices]
draws$iteration <- raw_ids$.iteration[indices]
write_tsv(draws,"posterior-draws.tsv.gz")
csv <- normalizePath(stan$output_files(),mustWork=TRUE)
base <- paste0(normalizePath("original"),.Platform$file.sep)
if (any(!startsWith(csv,base))) diagnose("Expected original Stan CSVs are missing from the analysis directory")
write_tsv(data.frame(path=substring(csv,nchar(base)+1L)),"original/stan-files.tsv")
# Original R6 objects refer to fit-time CSV locations. Rebuild the fit from its matching relative CSVs after relocation.
invisible(stan$draws())
saveRDS(result,"original/fit.rds")
writeLines(c("restore_sccomp <- function(directory) {",
    "  x <- readRDS(file.path(directory, 'fit.rds'))",
    "  files <- read.delim(file.path(directory, 'stan-files.tsv'), stringsAsFactors=FALSE)$path",
    "  attr(x,'fit') <- cmdstanr::as_cmdstan_fit(file.path(directory,files))",
    "  x","}"), "original/restore.R")
notes <- character()
if (proportions && any(n==0)) notes <- c(notes,sprintf("The original continuous beta fit replaced %d zero input proportions with the smallest positive proportion (%.12g). observations.tsv retains the input values. Review the model at this boundary.",sum(n==0),min(n[n>0])))
if (proportions && any(n==1)) notes <- c(notes,sprintf("The original beta likelihood received %d exact unit proportions. Inspect convergence and read caller.log before interpreting boundary estimates.",sum(n==1)))
if (warning_total>0L) notes <- c(notes,sprintf("The original R workflow raised %d warning conditions. Inspect private caller.log for package and inference diagnostics.",warning_total))
if (settings$inference_method!="hmc") notes <- c(notes,
    paste("The fitted posterior uses the original",settings$inference_method,"approximation. Inspect tail diagnostics and use HMC for sensitivity where needed."))
if (inherits(stan,"CmdStanMCMC")) {
    diagnostics <- stan$diagnostic_summary(quiet=TRUE)
    write_tsv(as.data.frame(diagnostics),"sampler-diagnostics.tsv")
    if (any(diagnostics$num_divergent>0)) notes <- c(notes,sprintf("HMC reported %d divergent transitions. Check model geometry and refit before interpreting posterior summaries.",sum(diagnostics$num_divergent)))
    if (any(diagnostics$num_max_treedepth>0)) notes <- c(notes,sprintf("HMC reached maximum tree depth %d times. Examine sampling diagnostics and model complexity.",sum(diagnostics$num_max_treedepth)))
    if (any(diagnostics$ebfmi<0.3,na.rm=TRUE)) notes <- c(notes,"HMC reported E-BFMI below 0.3 for at least one chain. Inspect energy mixing and consider a separate fit.")
    rhat <- unlist(scalar[intersect(c("c_rhat","v_rhat"),names(scalar))],use.names=FALSE)
    if (!any(is.finite(rhat)) || any(rhat>1.01,na.rm=TRUE)) notes <- c(notes,"Some HMC coefficient R-hat values are unavailable or above 1.01. Inspect effective sample sizes and consider longer independent chains.")
}
if (remove && "outlier" %in% names(obs)) notes <- c(notes,sprintf("The original outlier refit flagged %d of %d sample-group observations. Inspect observations.tsv and compare with the initial fit.",sum(obs$outlier,na.rm=TRUE),nrow(obs)))
writeLines(notes,"warnings.txt")
if (file.exists("diagnosis.txt")) unlink("diagnosis.txt")
write_tsv(data.frame(samples=length(unique(d$sample)),cell_groups=length(unique(d$cell_group)),observations=nrow(d),
    tested_rows=nrow(result),draws=length(unique(draws$draw)),method=settings$inference_method,likelihood=if(proportions)"beta" else "beta_binomial",outlier_refit=remove,
    flagged=if (remove) sum(obs$outlier,na.rm=TRUE) else NA_integer_), "fit-status.tsv")
write_tsv(data.frame(component=c("R","sccomp","cmdstanr","CmdStan"),version=c(as.character(getRversion()),"2.0.0",
    as.character(packageVersion("cmdstanr")),as.character(cmdstanr::cmdstan_version()))),"runtime.tsv")
