# Inspect the original optimizer on the measured Pasilla likelihood, including
# the actual matrix used and its last SQP states. Optional native prior is diagnostic.
args <- commandArgs(trailingOnly=TRUE)
stopifnot(length(args) %in% c(3L,4L))
library(ashr)
input <- args[1]
out <- args[2]
scratch <- args[3]
stopifnot(dir.create(scratch,recursive=TRUE))
capture <- new.env(parent=emptyenv())
options(ashr.qual.capture=capture)
trace("mixsqp",where=asNamespace("mixsqp"),print=FALSE,
      tracer=quote({e<-getOption("ashr.qual.capture");e$input<-list(L=L,w=w,x0=x0,control=control)}),
      exit=quote({e<-getOption("ashr.qual.capture");e$output<-returnValue()}))
d <- read.delim(input)
fit <- ash(d$betahat,d$sebetahat,mixcompdist="normal",method="shrink",outputlevel=3)
untrace("mixsqp",where=asNamespace("mixsqp"))
a <- capture$input; b <- capture$output
stopifnot(identical(unname(b$x),unname(fit$fitted_g$pi)))
Lnorm <- mixsqp:::normalize.rows(a$L)$A
decomp <- mixsqp:::tsvd(Lnorm,if (is.null(a$control$tol.svd)) 1e-6 else a$control$tol.svd)
sv <- svd(Lnorm,0,0)$d
objective <- function(p) sum(a$w*log(a$L %*% p))
score <- function(p) drop(crossprod(a$L,a$w/(a$L %*% p)))/sum(a$w)
write.table(b$progress,file.path(scratch,"sqp-progress.tsv"),sep="\t",quote=FALSE,row.names=FALSE)
result <- list(status="PASS",source_package=as.character(packageVersion("ashr")),optimizer=as.character(packageVersion("mixsqp")),
               observed_estimates=nrow(a$L),components=ncol(a$L),all_initial_values_one=all(a$x0==1),
               original_options=a$control,library_defaults=mixsqp:::mixsqp_control_default(),
               reduced_matrix_used=!is.null(decomp) && ncol(decomp$U)<ncol(Lnorm),
               singular_values=sv,solver_status=b$status,
               fit_details_niter_is_null=is.null(fit$fit_details$optreturn$niter),progress=b$progress,
               parameters=as.numeric(b$x),exact_scaled_likelihood_scores=score(b$x),
               exact_sum_log_row_scaled_likelihood=objective(b$x))
if (length(args)==4) {
    native <- read.delim(args[4])$weight
    result$diagnostic_native <- list(exact_sum_log_row_scaled_likelihood=objective(native),
                                    score=score(native),weight=native)
}
saveRDS(a,file.path(scratch,"sqp-input.rds"));saveRDS(b,file.path(scratch,"sqp-output.rds"))
writeLines(jsonlite::toJSON(result,pretty=TRUE,auto_unbox=TRUE,digits=17,null="null"),out)
