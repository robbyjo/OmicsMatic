# Independent check of the numerical tables. Run via check.py.
args <- commandArgs(trailingOnly=TRUE)
stopifnot(length(args)==3L, args[1] %in% c("create","compare"))
create <- args[1]=="create"
root <- normalizePath(args[2])
fixture <- normalizePath(args[3])
setwd(root)
suppressPackageStartupMessages(library(limma))
stopifnot(as.character(packageVersion("limma"))=="3.68.5",
          packageDescription("MASS", fields="Version")=="7.3-65")
invisible(Sys.setlocale("LC_COLLATE","C"))
options(warn=1, digits=17)
legacy <- new.env()
sys.source("limma-3.46.0.R", legacy)
read_tsv <- function(path) {
    read.delim(path, check.names=FALSE, colClasses="character",
               na.strings=NULL, quote="", comment.char="")
}
numeric_tsv <- function(path) {
    d <- read_tsv(path)
    x <- as.matrix(d[-1])
    rownames(x) <- d[[1]]
    x[x=="NA"] <- NA_character_
    storage.mode(x) <- "double"
    x
}
table_out <- function(file,x,id="feature_id") {
    values <- lapply(seq_len(ncol(x)),function(i) {
        v <- x[,i]
        if(is.numeric(v)) sprintf("%.17g", v) else v
    })
    lines <- do.call(paste,c(list(rownames(x)),values,sep="\t"))
    writeLines(c(paste(c(id,colnames(x)),collapse="\t"),lines),file,useBytes=TRUE)
}
sum_code <- function(x) {
    if(is.null(x)) return(NULL)
    f <- factor(x)
    model.matrix(~f,contrasts.arg=list(f="contr.sum"))[,-1,drop=FALSE]
}
results <- list()
check <- function(name, x, batch=NULL, batch2=NULL, covariates=NULL, design=NULL,
                  group=NULL, weights=NULL, method="ls", historical=FALSE) {
    sample_ids <- colnames(x)
    stopifnot(!is.null(sample_ids),!anyDuplicated(sample_ids),!is.null(rownames(x)))
    if(create) {
        dir.create(name)
        table_out(file.path(name,"matrix.tsv"),x)
        for (key in c("batch","batch2","group","design","covariates","weights")) {
            data <- get(key)
            if(is.null(data)) next
            if(!is.matrix(data)) data <- matrix(data,ncol=1,
                    dimnames=list(sample_ids,if(key=="weights") "weight" else key))
            mat <- key=="weights" && ncol(data)==ncol(x)
            if(!mat) rownames(data) <- sample_ids
            table_out(file.path(name,paste0(key,".tsv")),data,if(mat) "feature_id" else "sample_id")
        }
        return(invisible(NULL))
    }
    keep <- if(!is.null(group)) model.matrix(~factor(group)) else design
    if(is.null(keep)) keep <- matrix(1,ncol(x),1)
    adjust <- if(historical) legacy$removeBatchEffect else limma::removeBatchEffect
    actual <- if(historical) {
        adjust(x,batch,batch2,covariates,keep,weights=weights,method=method)
    } else {
        adjust(x,batch,batch2,covariates,design,group,weights=weights,method=method)
    }
    cov <- covariates
    if(!historical && !is.null(cov)) cov <- scale(cov,scale=FALSE)
    model <- cbind(keep,sum_code(batch),sum_code(batch2),cov)
    coefs <- lmFit(x,model,weights=weights,method=method)$coefficients
    path <- function(file) file.path(name,"out",paste0(file,".tsv"))
    error <- function(file,expected,ids) {
        z <- numeric_tsv(path(file))
        stopifnot(identical(dim(z),dim(expected)),identical(rownames(z),ids),
                  identical(unname(is.na(z)),unname(is.na(expected))))
        if(file=="adjusted") stopifnot(identical(colnames(z),sample_ids))
        diff <- max(c(0,abs(z-expected)),na.rm=TRUE)
        if(!is.finite(diff) || diff > 1e-9) stop(name," ",file," discrepancy ",diff)
        diff
    }
    diagnostics <- read_tsv(path("fit"))
    stopifnot(identical(diagnostics$feature_id,rownames(x)),
              all(as.integer(diagnostics$rank)==rowSums(!is.na(coefs))))
    answer <- data.frame(case=name,features=nrow(x),samples=ncol(x),terms=ncol(model),
        rank=qr(model)$rank,adjusted=length(actual),coefficients=length(coefs),
        missing_coefficients=sum(is.na(coefs)),aliased=sum(diagnostics$status=="rank_deficient"),
        no_fit=sum(diagnostics$status=="no_fit"),iteration_limit=sum(diagnostics$status=="iteration_limit"),
        max_adjusted=error("adjusted",actual,rownames(x)),
        max_beta=error("coefficients",coefs,rownames(x)),
        max_model=error("model",model,sample_ids))
    if(name=="pooled") stopifnot(answer$rank==9,answer$terms==10,answer$aliased==nrow(x))
    if(name %in% c("radial","glia")) stopifnot(answer$rank==answer$terms)
    if(method=="robust") {
        precision <- if(is.null(weights)) rep(1,ncol(x)) else weights
        expected <- apply(x,1,function(series) {
            use <- is.finite(series) & is.finite(precision) & precision>0
            if(sum(use)<=ncol(model)) return("no_fit")
            m <- suppressWarnings(MASS::rlm(model[use,],series[use],weights=precision[use]))
            if(m$converged) "ok" else "iteration_limit"
        })
        stopifnot(answer$iteration_limit>0,identical(unname(expected),diagnostics$status))
    }
    results[[name]] <<- answer
    print(answer)
}

# Retain cell type, remove the paired donor term. All 14 libraries share one
# blind transformation. The pooled analysis deliberately exposes aliasing.
r <- read_tsv("roster.tsv")
z <- numeric_tsv("P046.tsv")
stopifnot(identical(r$sample_id,colnames(z)),identical(dim(z),c(59526L,14L)))
pair <- function(label,types) {
    i <- r$cell_type %in% types
    keep <- model.matrix(~factor(r$cell_type[i]))
    check(label,z[,i],batch=r$donor[i],design=keep,historical=TRUE)
}
pair("radial",c("oRG","vRG"))
pair("glia",c("MG","OPC"))
pair("pooled",unique(r$cell_type))

# A second public study tests observation-level precision weights.
load("airway.RData")
counts <- attr(attr(attr(airway,"assays"),"data"),"listData")[[1]]
coldata <- attr(airway,"colData")
dimnames(counts) <- list(attr(attr(attr(airway,"rowRanges"),"partitioning"),"NAMES"),
                         attr(coldata,"rownames"))
roster <- read.csv("sample_table.csv",row.names=1)
stopifnot(identical(dim(counts),c(63677L,8L)),sum(counts)==175516423,
          identical(colnames(counts),rownames(roster)),!anyDuplicated(rownames(counts)))
v <- voom(counts,model.matrix(~cell+dex,roster))
dimnames(v$weights) <- dimnames(counts)
check("airway",v$E,batch=roster$cell,group=roster$dex,weights=v$weights)

a <- numeric_tsv(file.path(fixture,"matrix.tsv"))
b <- read_tsv(file.path(fixture,"batch.tsv"))
d <- numeric_tsv(file.path(fixture,"design.tsv"))
stopifnot(identical(colnames(a),b$sample_id),identical(rownames(d),b$sample_id))
check("fixture",a,batch=b$batch,design=d)

# Deterministic method controls. These are not P168 or P201 measurements.
set.seed(19041)
x <- matrix(rnorm(160L*24L,8,1.1),160,24,
            dimnames=list(paste0("f",1:160),paste0("s",1:24)))
x[1:40,3] <- x[1:40,3]+12
x[51:70,2] <- NA
x[71,] <- NA
batch <- rep(c("p2","p1","p3"),each=8)
batch2 <- rep(c("b","a"),each=4,times=3)
group <- rep(c("A","B"),12)
covariates <- cbind(rin=runif(24,4,10),age=sample(23:76,24),fraction=runif(24))
w <- runif(24,.3,1.8)
w[c(4,8,13)] <- c(NA,0,-1)
check("crossed",x,batch,batch2,covariates,group=group,weights=w)
check("legacy",x,batch,covariates=covariates,historical=TRUE)
check("current",x,batch,covariates=covariates)
check("robust",x,batch,covariates=covariates,method="robust")
check("weighted",x,batch,weights=w,method="robust")
if(!create) write.table(do.call(rbind,results),"comparison.tsv",quote=FALSE,sep="\t",row.names=FALSE)
