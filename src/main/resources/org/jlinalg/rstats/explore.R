args <- commandArgs(trailingOnly=TRUE)
op <- args[1L]
path <- args[2L]
out <- args[3L]
opts <- list()
if (length(args) > 3L) {
  for (i in seq.int(4L,length(args),by=2L)) opts[[args[i]]] <- args[i+1L]
}
options(digits=17)
option <- function(name, default=NULL) {
  if (!is.null(opts[[name]])) return(opts[[name]])
  if (!is.null(default)) return(default)
  stop(paste("Supply --", name, sep=""),call.=FALSE)
}
choice <- function(name, choices) match.arg(option(name,choices[1L]),choices)
flag <- function(name, default) {
  value <- option(name,default)
  if (!value %in% c("true","false")) stop(paste("Expected true or false for",name))
  value == "true"
}
number <- function(name, default=NULL) {
  v <- as.numeric(option(name,default))
  if (length(v) != 1L || !is.finite(v)) stop(paste("Expected finite",name))
  v
}
integer_opt <- function(name, default=NULL, smallest=1L) {
  v <- number(name,default)
  if (v != floor(v) || v < smallest || v > .Machine$integer.max) stop(paste("Invalid integer",name))
  as.integer(v)
}
restrict <- function(allowed) {
  unexpected <- setdiff(names(opts),c(allowed,"expected-version"))
  if (length(unexpected)) stop(paste("Unexpected options for this method:",paste(unexpected,collapse=", ")))
}
version <- as.character(utils::packageVersion("stats"))
if (!is.null(opts[["expected-version"]]) && opts[["expected-version"]] != version) {
  message("Requested R stats ",opts[["expected-version"]],", found ",version,". Supply the required R installation.")
  quit(status=3L)
}
dat <- utils::read.delim(path,check.names=FALSE,colClasses="character",na.strings=c("NA","NaN","","."),
                         comment.char="",quote="\"",fill=FALSE,stringsAsFactors=FALSE)
if (!nrow(dat) || anyDuplicated(names(dat)) || any(!nzchar(names(dat)))) stop("Supply nonempty data with unique column names")
column <- function(name) {
  if (!name %in% names(dat)) stop(paste("Missing column",name))
  dat[[name]]
}
numeric_col <- function(name) {
  raw <- column(name)
  val <- suppressWarnings(as.numeric(raw))
  if (any(!is.na(raw) & !is.finite(val))) stop(paste("Nonnumeric or infinite value in",name))
  val
}
write_result <- function(x,file="results.tsv") {
  utils::write.table(x,file.path(out,file),sep="\t",quote=TRUE,row.names=FALSE,na="NA",qmethod="double")
}
single <- function(v,i=1L) if (length(v)>=i) unname(v[i]) else NA_real_
xy_test <- function() {
  x <- numeric_col(option("x")); y <- if (!is.null(opts[["y"]])) numeric_col(option("y")) else NULL
  alternative <- choice("alternative",c("two.sided","less","greater"))
  confidence <- number("confidence","0.95")
  if (confidence <= 0 || confidence >= 1) stop("Confidence must be between zero and one")
  if (op == "cor-original") {
    if (is.null(y)) stop("Supply --y for correlation")
    method <- choice("method",c("pearson","spearman","kendall"))
    allowed <- c("x","y","method","alternative","confidence")
    if (method != "pearson") allowed <- c(allowed,"exact")
    restrict(allowed)
    exact <- choice("exact",c("auto","true","false"))
    call <- list(x=x,y=y,method=method,alternative=alternative,conf.level=confidence)
    if (exact != "auto") call$exact <- exact=="true"
    fit <- do.call(stats::cor.test,call)
    n1 <- n2 <- sum(complete.cases(x,y))
  } else {
    method <- choice("method",c("welch","pooled","wilcoxon","one-sample-t"))
    if (is.null(y) != (method=="one-sample-t")) stop("Supply --y for a two-sample comparison and omit it for one-sample-t")
    paired <- flag("paired","false")
    allowed <- c("x","y","method","alternative","confidence","mu")
    if (method!="one-sample-t") allowed <- c(allowed,"paired")
    if (method=="wilcoxon") allowed <- c(allowed,"exact","correct")
    restrict(allowed)
    call <- list(x=x,y=y,alternative=alternative,paired=paired,mu=number("mu","0"),conf.level=confidence)
    if (method=="wilcoxon") {
      exact <- choice("exact",c("auto","true","false"))
      if (exact!="auto") call$exact <- exact=="true"
      call$correct <- flag("correct","true")
      call$conf.int <- !is.null(opts[["confidence"]])
      fit <- do.call(stats::wilcox.test,call)
    } else {
      call$var.equal <- method=="pooled"
      fit <- do.call(stats::t.test,call)
    }
    n1 <- if (paired) sum(complete.cases(x,y)) else sum(!is.na(x))
    n2 <- if (is.null(y)) NA_integer_ else if (paired) n1 else sum(!is.na(y))
  }
  write_result(data.frame(method=fit$method,alternative=fit$alternative,n_x=n1,n_y=n2,
        estimate_1=single(fit$estimate),estimate_2=single(fit$estimate,2L),
        statistic=single(fit$statistic),df=single(fit$parameter),p=fit$p.value,
        conf_low=single(fit$conf.int),conf_high=single(fit$conf.int,2L)))
}
matrix_fit <- function() {
  cols <- strsplit(option("columns"),",",fixed=TRUE)[[1L]]
  ids <- column(option("id-column"))
  if (anyNA(ids) || anyDuplicated(ids) || anyDuplicated(cols) || option("id-column") %in% cols)
    stop("Expected distinct row IDs and analysis columns")
  mat <- do.call(cbind,lapply(cols,numeric_col))
  dimnames(mat) <- list(ids,cols)
  method <- choice("method",c("pca","euclidean","kmeans","factor","correlation","hclust"))
  allowed <- c("columns","id-column","method")
  args <- switch(method,pca=c("center","scale"),euclidean=character(),correlation=c("cor-method","use"),
                 kmeans=c("clusters","seed","starts"),hclust=c("linkage","distance","data-kind"),factor=c("factors","rotation","data-kind","observations"))
  restrict(c(allowed,args))
  if (!method %in% c("euclidean","correlation") && anyNA(mat)) stop("Missing observations in matrix. Supply the study’s declared complete matrix.")
  if (method=="pca") {
    fit <- stats::prcomp(mat,center=flag("center","true"),scale.=flag("scale","false"))
    write_result(data.frame(id=ids,fit$x,check.names=FALSE))
    write_result(data.frame(variable=cols,fit$rotation,check.names=FALSE),"loadings.tsv")
    write_result(data.frame(component=colnames(fit$rotation),sdev=fit$sdev),"components.tsv")
  } else if (method=="correlation") {
    m <- choice("cor-method",c("pearson","spearman","kendall"))
    use <- choice("use",c("everything","all.obs","complete.obs","pairwise.complete.obs","na.or.complete"))
    fit <- stats::cor(mat,method=m,use=use)
    write_result(data.frame(variable=cols,fit,check.names=FALSE))
  } else if (method=="euclidean") {
    n <- nrow(mat)
    if (n < 2L) stop("At least two rows are needed for distances")
    d <- stats::dist(mat,method="euclidean")
    f <- file(file.path(out,"results.tsv"),open="wt")
    on.exit(close(f))
    writeLines("first\tsecond\tdistance",f)
    offset <- 0
    for (i in seq_len(n-1L)) {
      j <- seq.int(i+1L,n)
      ix <- seq_along(j)+offset
      utils::write.table(data.frame(first=ids[i],second=ids[j],distance=unclass(d)[ix]),f,
                         row.names=FALSE,col.names=FALSE,sep="\t",quote=TRUE,qmethod="double",na="NA")
      offset <- offset+length(j)
    }
  } else if (method=="hclust") {
    link <- choice("linkage",c("complete","single","average","ward.D","ward.D2","mcquitty","median","centroid"))
    if (choice("data-kind",c("observations","dissimilarity"))=="dissimilarity") {
      if (!is.null(opts[["distance"]]) || !identical(ids,cols) || !isSymmetric(unname(mat)) ||
          any(diag(mat)!=0) || any(mat<0)) stop("Supply a symmetric dissimilarity matrix with zero diagonal and matching axes")
      dissimilarity <- stats::as.dist(mat)
    } else {
      distance <- choice("distance",c("euclidean","maximum","manhattan","canberra","binary","minkowski"))
      dissimilarity <- stats::dist(mat,method=distance)
    }
    fit <- stats::hclust(dissimilarity,method=link)
    write_result(data.frame(step=seq_along(fit$height),left=fit$merge[,1],right=fit$merge[,2],height=fit$height))
    write_result(data.frame(position=seq_along(fit$order),original_row=fit$order,id=ids[fit$order]),"leaves.tsv")
  } else if (method=="kmeans") {
    set.seed(integer_opt("seed",smallest=0L))
    fit <- stats::kmeans(mat, centers=integer_opt("clusters"),nstart=integer_opt("starts","1"))
    write_result(data.frame(id=ids,cluster=fit$cluster))
    write_result(data.frame(cluster=seq_along(fit$size),size=fit$size,withinss=fit$withinss,
                            fit$centers,check.names=FALSE),"centers.tsv")
  } else {
    factors <- integer_opt("factors")
    rotation <- choice("rotation",c("varimax","promax","none"))
    kind <- choice("data-kind",c("observations","covariance"))
    if (kind=="covariance") {
      if (!identical(ids,cols) || !isSymmetric(unname(mat))) stop("Expected symmetric covariance matrix with matching axes")
      fit <- stats::factanal(factors=factors,covmat=mat,n.obs=integer_opt("observations"),rotation=rotation)
    } else {
      if (!is.null(opts[["observations"]])) stop("--observations is for covariance input")
      fit <- stats::factanal(mat,factors=factors,rotation=rotation)
    }
    write_result(data.frame(variable=cols,uniqueness=fit$uniquenesses,unclass(fit$loadings),check.names=FALSE))
    write_result(data.frame(factors=factors,df=fit$dof,statistic=single(fit$STATISTIC),p=single(fit$PVAL)),
                 "model.tsv")
  }
}

curve_fit <- function() {
  x <- numeric_col(option("x")); y <- numeric_col(option("y"))
  if (any(xor(is.na(x),is.na(y)))) stop("Each knot or observed point needs both x and y")
  keep <- !is.na(x); x <- x[keep]; y <- y[keep]
  if (op=="spline-original") {
    at <- numeric_col(option("at")); at <- at[!is.na(at)]
    if (!length(at) || length(x)<2L || anyDuplicated(x)) stop("Supply unique knots and at least one evaluation position")
    f <- stats::splinefun(x,y,method="monoH.FC")
    write_result(data.frame(at=at,value=f(at)))
  } else {
    if (length(x)<3L || any(y<0 | y>100)) stop("Supply at least three points with response percentages in [0,100]")
    gain <- number("gain-start","0.1")
    mid <- if (is.null(opts[["midpoint-start"]])) 100-mean(y) else number("midpoint-start")
    fit <- stats::nls(y ~ 100/(1+exp(-gain*(x-midpoint))),start=list(gain=gain,midpoint=mid))
    est <- coef(fit)
    write_result(data.frame(gain=est[["gain"]],midpoint=est[["midpoint"]],width_25_to_75=2*log(3)/est[["gain"]],
                            n=length(x),residual_sum_squares=stats::deviance(fit)))
    write_result(data.frame(x=x,y=y,fitted=as.numeric(stats::fitted(fit))),"fitted.tsv")
  }
}

notes <- character()
withCallingHandlers({
  if (op %in% c("cor-original","compare-original")) xy_test()
  else if (op=="matrix-original") matrix_fit()
  else if (op=="poly-original") {
    x <- numeric_col(option("x")); x <- x[!is.na(x)]
    fit <- stats::poly(x,degree=integer_opt("degree"))
    at <- if (is.null(opts[["at"]])) x else numeric_col(option("at"))
    at <- at[!is.na(at)]
    if (!length(at)) stop("Supply nonmissing evaluation values")
    design <- stats::predict(fit,at)
    write_result(data.frame(x=at,design,check.names=FALSE))
  } else if (op %in% c("growth-original","spline-original")) curve_fit()
  else stop("Unknown R stats operation")
},warning=function(w) {
  notes <<- unique(c(notes,conditionMessage(w)))
  invokeRestart("muffleWarning")
})
if (length(notes)) writeLines(notes,file.path(out,"upstream-warnings.txt"))
writeLines(version,file.path(out,"stats-version.txt"))
