# Compare every original result field and its two public tabular views against direct R.
args <- commandArgs(trailingOnly=TRUE)
work <- normalizePath(args[1L]); runs <- normalizePath(args[2L])
read_tab <- function(p,...) read.delim(p,check.names=FALSE,stringsAsFactors=FALSE,quote="",comment.char="",...)
scenarios <- read_tab(file.path(work,"scenarios.tsv"))
checks <- list()
equal_num <- function(x,y) {
    stopifnot(length(x)==length(y),identical(is.finite(x),is.finite(y)),identical(is.na(x),is.na(y)),
              identical(is.nan(x),is.nan(y)))
    i <- is.infinite(x)
    if (any(i)) stopifnot(identical(sign(x[i]),sign(y[i])))
    f <- is.finite(x)
    if (!any(f)) return(c(abs=0,rel=0))
    delta <- abs(x[f]-y[f])
    rel <- delta/pmax(1,abs(x[f]),abs(y[f]))
    stopifnot(all(rel <= 1e-9))
    c(abs=max(delta),rel=max(rel))
}
for (i in seq_len(nrow(scenarios))) {
    sc <- scenarios[i,]; if (sc$direct_status!=0) next
    original <- readRDS(file.path(work,sc$name,"direct.rds"))
    output <- file.path(runs,sc$name)
    got <- readRDS(file.path(output,"original.rds"))
    stopifnot(identical(names(original),names(got)),identical(names(original$resultall),names(got$resultall)))
    t <- read_tab(file.path(output,"temr.tsv"))
    pop <- read_tab(file.path(output,"population-estimates.tsv"))
    stopifnot(identical(names(t),c("population","beta","stat","p_value")),
              identical(names(pop),c("population","method","beta","se","statistic","p_value")),
              identical(as.character(t$population),names(original$resultall)))
    delta <- matrix(0,nrow=0,ncol=2)
    for (k in seq_len(nrow(t))) {
        a <- original$resultall[[k]]
        b <- got$resultall[[k]]
        stopifnot(identical(names(a),names(b)),identical(names(a),c("beta","stat","pvalue")))
        delta <- rbind(delta,equal_num(as.numeric(unlist(a)),as.numeric(unlist(b))),
                       equal_num(as.numeric(unlist(a)),as.numeric(t[k,-1L])))
    }
    methods <- c(IVW="betaXY_IVW",Egger="betaXY_Egger",Final="betaXY_Final")
    for (label in names(methods)) {
        f <- methods[[label]]; m <- original[[f]]
        p <- pop[pop$method==label,,drop=FALSE]
        stopifnot(identical(dimnames(m),dimnames(got[[f]])),identical(as.character(p$population),rownames(m)))
        delta <- rbind(delta,equal_num(as.numeric(m),as.numeric(got[[f]])),
                       equal_num(as.numeric(m),as.numeric(as.matrix(p[,c("beta","se","statistic","p_value")]))))
    }
    n <- nrow(original$betaXY_IVW)
    checks[[length(checks)+1L]] <- data.frame(scenario=sc$name,targets=nrow(t),populations=n,
        numeric_fields=nrow(t)*3L+n*3L*4L,
        R_object_identical=identical(original,got),max_absolute_error=max(delta[,1]),max_scaled_error=max(delta[,2]))
}
write.table(do.call(rbind,checks),file.path(runs,"all-fields.tsv"),sep="\t",row.names=FALSE,quote=FALSE)
