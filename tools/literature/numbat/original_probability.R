# Run the packaged boundary check verbatim, including a genuine empirical probability outside [0,1].
a <- commandArgs(trailingOnly=TRUE)
root <- normalizePath(a[1])
source_expr <- parse(a[2])
selector <- vapply(source_expr,function(x) is.call(x) && length(x)>=3L && identical(x[[2]],as.name("check_posterior")),logical(1))
stopifnot(sum(selector)==1)
env <- new.env(parent=globalenv());env$warnings <- character()
env$warn <- function(x) env$warnings <- c(env$warnings,x)
eval(source_expr[[which(selector)]],envir=env)
check <- env$check_posterior
v <- data.table::fread(file.path(root,"direct-full/clone_post_2.tsv"))$p_cnv
w <- data.table::fread(file.path(root,"direct-full/joint_post_2.tsv"))$p_cnv
raw <- v
check(v,"clone");check(w,"cell-segment")
stopifnot(identical(v,raw),sum(v>1)==40L,sum(v>1+1e-12)==3L,length(env$warnings)==1L,grepl("40 original clone",env$warnings))
check(c(0,1,NA_real_),"missing control")
stopifnot(length(env$warnings)==2L)
cases <- list(c(0,1.001),c(-0.0001,1),Inf,c(NA_real_,NA_real_))
rejected <- vapply(cases,function(x) inherits(try(check(x,"control"),silent=TRUE),"try-error"),logical(1))
stopifnot(all(rejected))
write.table(data.frame(clone_probabilities=length(v),joint_probabilities=length(w),values_outside=sum(v>1 | v<0),
    exceeding_original_guard=sum(v>1+1e-12 | v< -1e-12),max_excursion=sprintf("%.17g",max(v-1,-v)),threshold=sprintf("%.17g",sqrt(.Machine$double.eps)),
    invalid_controls_rejected=sum(rejected),original_values_preserved=identical(v,raw)),file=file.path(root,"bounds.tsv"),
    sep="\t",row.names=FALSE,quote=FALSE)
