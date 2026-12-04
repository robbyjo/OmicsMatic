a <- commandArgs(trailingOnly=TRUE)
stopifnot(length(a)==8L)
version <- a[1]
dest <- a[2]
if (nzchar(a[8])) {
    if (!dir.exists(a[8])) { message("Selected R library does not exist: ",a[8]); quit(status=3L) }
    .libPaths(c(a[8],.libPaths()))
}
expected <- if (version=="0.99.6") "1.33.11" else "1.36.3"
ok <- tryCatch({loadNamespace("variancePartition");TRUE},error=function(e){message(conditionMessage(e));FALSE})
if (!ok || as.character(packageVersion("variancePartition"))!=expected) {
    message("This profile requires variancePartition ",expected," and compatible limma.")
    quit(status=3L)
}
suppressPackageStartupMessages(library(variancePartition))
options(digits=17)
read_tsv <- function(path) read.delim(path,check.names=FALSE,colClasses="character",quote="",comment.char="",
                                      fill=FALSE,na.strings=character(),row.names=NULL)
write_tsv <- function(x,file) write.table(x,file.path(dest,file),sep="\t",quote=FALSE,row.names=FALSE,na="NA")
read_matrix <- function(name) {
    d <- read_tsv(file.path(dest,name))
    m <- as.matrix(d[-1L]);storage.mode(m) <- "double"
    rownames(m) <- d[[1]]
    m
}
E <- read_matrix("clr.tsv")
W <- read_matrix("weights.tsv")
meta <- read_tsv(a[3])
ids <- meta[[1]]
if (names(meta)[1]!="sample" || anyDuplicated(names(meta)) || anyDuplicated(ids) || !setequal(ids,colnames(E))) stop("Require unique matching sample IDs in counts and metadata.")
rownames(meta) <- ids
meta <- meta[colnames(E),-1,drop=FALSE]
ref <- if (nzchar(a[6])) strsplit(strsplit(a[6],",",fixed=TRUE)[[1]],"=",fixed=TRUE) else list()
if (any(lengths(ref)!=2L)) stop("References must be column=level pairs.")
factors <- vapply(ref,"[","",1)
if (anyDuplicated(factors) || any(!factors %in% names(meta))) stop("Unknown or duplicate reference columns.")
for (name in names(meta)) {
    v <- meta[[name]]
    v[v %in% c("","NA")] <- NA_character_
    n <- suppressWarnings(as.numeric(v))
    meta[[name]] <- if (name %in% factors || any(!is.na(v) & !is.finite(n))) factor(v) else n
}
for (r in ref) meta[[r[1]]] <- relevel(meta[[r[1]]],ref=r[2])

check <- function(x) {
    operators <- list("~"=1L,"("=1L,"+"=1:2,"-"=1:2,"*"=2L,":"=2L,"|"=2L,scale=1L,log2=1L,log=1L)
    if (is.symbol(x)) {
        if (!as.character(x) %in% names(meta) || as.character(x) %in% c(".","...")) stop("Unknown model variable: ",x)
    } else if (is.call(x)) {
        if (!is.symbol(x[[1]])) stop("Invalid model operator.")
        op <- as.character(x[[1]])
        terms <- as.list(x)[-1L]
        if (!(op %in% names(operators)) || !length(terms) %in% operators[[op]] || !is.null(names(terms))) stop("Unsupported formula operation: ",op)
        lapply(terms,check)
    } else if (!(is.numeric(x) && length(x)==1L && is.finite(x))) stop("Invalid formula term.")
    invisible(NULL)
}
expr <- parse(text=a[4],keep.source=FALSE)
if (length(expr)!=1L || !is.call(expr[[1]]) || !identical(expr[[1]][[1]],as.name("~"))) stop("Use a single right-hand model formula.")
check(expr[[1]])
f <- as.formula(expr[[1]],env=new.env(parent=globalenv()))
terms <- all.vars(f)
if (length(terms) && anyNA(meta[,terms,drop=FALSE])) stop("Missing model covariate. Define a complete-case cohort before transforming counts and fitting.")
notices <- character()
notice <- function(s) notices <<- unique(c(notices,s))
fit_model <- function() {
    obj <- new("EList",list(E=E,weights=W))
    fit <- dream(obj,f,meta,BPPARAM=BiocParallel::SerialParam())
    if (is.null(fit$residuals)) stop("Upstream did not return residuals.")
    resid <- fit$residuals
    write_tsv(data.frame(population=rownames(resid),resid,check.names=FALSE),"residuals.tsv")
    mixed <- inherits(fit,"MArrayLM2")
    fit <- if (mixed) variancePartition::eBayes(fit) else limma::eBayes(fit)
    coef <- a[5]
    if (!coef %in% colnames(fit$coefficients)) stop("Unknown coefficient ",coef,". Available: ",paste(colnames(fit$coefficients),collapse=", "))
    table_method <- if (mixed) variancePartition::topTable else limma::topTable
    tab <- table_method(fit,coef=coef,number=Inf,sort.by="none")
    if (!nrow(tab)) stop("No reportable population effects.")
    write_tsv(data.frame(population=rownames(tab),tab,check.names=FALSE),"coefficients.tsv")
    missing <- setdiff(rownames(E),rownames(tab)[is.finite(tab$P.Value)])
    if (length(missing)) notice(paste("No reportable tests for",paste(missing,collapse=", "),". Inspect fit.rds."))
    saveRDS(fit,file.path(dest,"fit.rds"))
    if (nzchar(a[7])) {
        age <- meta[[a[7]]]
        if (is.null(age) || !is.numeric(age) || any(!is.finite(age)) || any(age<0) || length(unique(age))<2) stop("Age must be finite, nonnegative and variable.")
        age <- age[match(colnames(resid),rownames(meta))]
        trends <- lapply(seq_len(nrow(resid)),function(i) {
            y <- as.numeric(resid[i,])
            m1 <- lm(y~age); m2 <- lm(y~log2(age+1))
            s <- coef(summary(m2))[2,]
            data.frame(population=rownames(resid)[i],linear_BIC=BIC(m1),log_BIC=BIC(m2),
                       log_age_slope=unname(s[1]),P.Value=unname(s[4]))
        })
        trends <- do.call(rbind,trends)
        trends$adj.P.Val <- p.adjust(trends$P.Value,"BH")
        write_tsv(trends,"age-trends.tsv")
    }
}
withCallingHandlers(fit_model(),warning=function(w)notice(conditionMessage(w)))
if (length(notices)) writeLines(c("Review the original model warnings before interpreting any effects.",notices),file.path(dest,"warnings.txt"))
writeLines(capture.output(sessionInfo()),file.path(dest,"session.txt"))
