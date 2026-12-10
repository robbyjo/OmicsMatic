# Independent original TEMR calls and pinned author-simulation controls.
args <- commandArgs(trailingOnly=TRUE)
lib <- normalizePath(args[1L]); source_dir <- normalizePath(args[2L]); work <- normalizePath(args[3L])
.libPaths(c(lib,.libPaths()))
library(TEMR,lib.loc=lib)
library(MASS)
fmt <- function(x) sprintf("%.17g",x)
write_tsv <- function(data,path) write.table(data,path,sep="\t",row.names=FALSE,quote=FALSE,na="NA")
load_helpers <- function(file) {
    env <- new.env(parent=globalenv())
    for (expr in parse(file,encoding="UTF-8")) {
        if (is.call(expr) && identical(expr[[1]],as.name("<-")) && is.symbol(expr[[2]]) &&
            as.character(expr[[2]]) %in% c("DataGeneration","MLikelihood")) eval(expr,envir=env)
    }
    stopifnot(exists("DataGeneration",env,inherits=FALSE),exists("MLikelihood",env,inherits=FALSE))
    env
}
scenarios <- list()
known <- list()
test <- function(name,bx,by,sx,sy,rho=NULL,method="BFGS",seed=177L) {
    dir <- file.path(work,name)
    stopifnot(dir.create(dir))
    labels <- colnames(bx)
    stopifnot(length(labels)==ncol(bx))
    for (m in list(by,sx,sy)) stopifnot(identical(dim(m),dim(bx)))
    colnames(by) <- colnames(sx) <- colnames(sy) <- labels
    ids <- paste0("instrument",seq_len(nrow(bx)))
    idx <- rep(seq_len(nrow(bx)),each=ncol(bx))
    pop <- rep(seq_len(ncol(bx)),times=nrow(bx))
    pos <- cbind(idx,pop)
    write_tsv(data.frame(snp=ids[idx],population=labels[pop],effect_allele="A",other_allele="G",
                         beta_x=fmt(bx[pos]),se_x=fmt(sx[pos]),beta_y=fmt(by[pos]),se_y=fmt(sy[pos])),
              file.path(dir,"instruments.tsv"))
    if (!is.null(rho)) {
        colnames(rho) <- rownames(rho) <- labels
        tab <- cbind(data.frame(population=labels),as.data.frame(apply(rho,2,fmt),check.names=FALSE))
        write_tsv(tab,file.path(dir,"rho.tsv"))
    }
    notes <- character()
    set.seed(seed)
    z <- tryCatch(withCallingHandlers(TEMR::TEMR(bx,by,sx,sy,rho,method),
        warning=function(w) {notes<<-unique(c(notes,conditionMessage(w)));invokeRestart("muffleWarning")}),
        error=function(e)e)
    is_error <- inherits(z,"error")
    if (!is_error) {
        saveRDS(z,file.path(dir,"direct.rds"),version=3)
        trows <- do.call(rbind,lapply(names(z$resultall),function(k){
            row <- z$resultall[[k]]
            data.frame(population=k,beta=fmt(row$beta),stat=fmt(row$stat),p_value=fmt(row$pvalue))
        }))
        write_tsv(trows,file.path(dir,"direct-temr.tsv"))
    }
    note <- if(is_error) conditionMessage(z) else ""
    scenarios[[length(scenarios)+1L]] <<- data.frame(name=name,method=method,seed=seed,n=nrow(bx),
        populations=paste(labels,collapse=","),rho=if(is.null(rho)) "estimated" else "supplied",
        direct_status=if(is_error) 2L else 0L,direct_error=gsub("[\r\n\t]"," ",note),
        direct_warnings=gsub("[\r\n\t]"," ",paste(notes,collapse=" | ")))
}

# Use the package's actual documented example to obtain its original inputs. The direct call below owns the result.
example_code <- parse(text=utils::example("TEMR",package="TEMR",character.only=TRUE,give.lines=TRUE))
e <- new.env(parent=globalenv())
set.seed(177L)
for (expr in example_code) {
    if (is.call(expr) && identical(expr[[1L]],as.name("TEMR"))) next
    eval(expr,envir=e)
}
test("package-example",e$betaXG,e$betaYG,e$sebetaXG,e$sebetaYG,method="CG")

two <- load_helpers(file.path(source_dir,"two ancestries","code202401200830.R"))
set.seed(17702L)
d <- two$DataGeneration(40,0.18,0.25,0.45,0,0)
q <- two$MLikelihood(d$betat1,d$betat2,0.25,d$sebeta1mrtp,d$sebeta2mrtp,0.45,d$gamma1,d$gamma2)
known[[1L]] <- data.frame(scenario="two-population",seed=17702L,n=40L,generating_target_effect=.18,
                           beta=fmt(q[1]),p_value=fmt(q[2]))
bx <- as.matrix(d[,c("betaX1G","betaX2G")]); colnames(bx)<-c("target","auxiliary")
by <- as.matrix(d[,c("betaY1G","betaY2G")]); sy <- as.matrix(d[,c("sebeta1","sebeta2")])
# The authors' simulations do not produce exposure SE; explicitly supply a fixed SE for package comparisons.
sx <- matrix(.02,nrow(bx),ncol(bx)); rho <- matrix(c(1,.45,.45,1),2,2)
test("two-simulation-supplied",bx,by,sx,sy,rho)
test("two-simulation-estimated",bx,by,sx,sy)
test("two-instruments",bx[1:2,],by[1:2,],sx[1:2,],sy[1:2,],rho)
constant <- bx[1:6,]; constant[,1] <- .2
test("constant-exposure",constant,by[1:6,],sx[1:6,],sy[1:6,],rho)
test("singular-rho",bx[1:8,],by[1:8,],sx[1:8,],sy[1:8,],matrix(1,2,2))
for (method in c("Nelder-Mead","L-BFGS-B","SANN","Brent"))
    test(paste0("optimizer-",method),bx[1:6,],by[1:6,],sx[1:6,],sy[1:6,],rho,method)
# Exercise the Egger intercept branch deliberately in the observed outcome summary coefficients.
pleio <- by
pleio[,1] <- .05+.2*bx[,1]+.0005*sin(seq_len(nrow(bx)))
test("directional-intercept",bx,pleio,sx,sy,rho)

four <- load_helpers(file.path(source_dir,"multiple ancestries","code20240227_0902.R"))
set.seed(17704L)
b <- c(.15,.2,.25,.3); correlations <- c(.2,.3,.4,.25,.35,.3)
r <- diag(4L);r[lower.tri(r)] <- correlations;r[upper.tri(r)] <- t(r)[upper.tri(r)]
d <- four$DataGeneration(100L,b,correlations,0,0,4L)
f <- d$data_sum
q <- four$MLikelihood(t(f["betat1"]),f[paste0("betat",2:4)],b[2:4],d$sigma_matrices,correlations,4L,100L,b)
stopifnot(length(q)==2L,all(is.finite(q)))
known[[2L]] <- data.frame(scenario="four-population",seed=17704L,n=100L,generating_target_effect=b[1],
                           beta=fmt(q[1]),p_value=fmt(q[2]))
bx <- as.matrix(f[paste0("betaXG",1:4)]);colnames(bx)<-c("target1","target2","target3","auxiliary")
by <- as.matrix(f[paste0("betaY",1:4)]);sy <- as.matrix(f[paste0("sebeta",1:4)]);sx <- matrix(.02,100L,4L)
test("four-simulation-supplied",bx,by,sx,sy,r)
test("four-simulation-estimated",bx,by,sx,sy)
write_tsv(do.call(rbind,scenarios),file.path(work,"scenarios.tsv"))
write_tsv(do.call(rbind,known),file.path(work,"simulation-likelihoods.tsv"))
