# SPDX-License-Identifier: GPL-3.0-or-later
# Rscript --vanilla ordinal.R NEWDIR [MASS_7.3-60.tar.gz]
# P128 reports MASS 7.3-60 for ordered neuropathology, doi:10.1038/s41588-026-02722-8.
# All data, coding, model terms, thresholds and effect sizes here are synthetic.
# No cohort-level estimates or original study results are used to construct this control.
args <- commandArgs(trailingOnly=TRUE)
if (!length(args) %in% 1:2) stop("Use ordinal.R NEWDIR [MASS_7.3-60.tar.gz]")
if (file.exists(args[1])) stop("Supply a new benchmark directory")
options(digits=17,contrasts=c("contr.treatment","contr.poly"),warn=1)
installed <- asNamespace("MASS")
version <- packageDescription("MASS")$Version
methods <- c("polr","polr.fit","vcov.polr","predict.polr","logLik.polr")
archive.hash <- "b802410feab01464d112b27b3501176eb8e68511d4ba9d052ac4db1f2a72f0c2"
source.hash <- "1fbb579c62ee3c613e2192237dc948872457905d9803acba75da6b006c629eac"

load.archive <- function(path) {
    if (!"sha256sum" %in% getNamespaceExports("tools"))
        stop("Archive verification requires tools::sha256sum. Use R 4.6 or later.")
    # Use a private copy so the bytes checked are the ones unpacked.
    work <- tempfile("polr-")
    stopifnot(dir.create(work))
    local <- file.path(work,"MASS.tar.gz")
    if (!file.copy(path,local) || !identical(as.character(tools::sha256sum(local)),archive.hash))
        stop("Supply the original CRAN MASS_7.3-60.tar.gz with the verified SHA-256")
    member <- "MASS/R/polr.R"
    utils::untar(local,files=member,exdir=work,tar="internal")
    file <- file.path(work,member)
    if (!identical(as.character(tools::sha256sum(file)),source.hash))
        stop("MASS/R/polr.R source integrity check failed")
    env <- new.env(parent=installed)
    sys.source(file,envir=env)
    stopifnot(all(methods %in% ls(env)))
    warning("Only the archived MASS 7.3-60 R/polr.R routines are loaded. Other functions use the installed MASS ",
            version," namespace and current R libraries. This is not a full historical installation.",
            call.=FALSE)
    env
}
if (length(args)==2L) archived <- load.archive(args[2])
if (!dir.create(args[1])) stop("Could not create the output directory")
save.table <- function(x,name,dir=args[1]) {
    write.table(x,file.path(dir,paste0(name,".tsv")),sep="\t",quote=FALSE,row.names=FALSE,na="NA")
}

# Age is in decades relative to 75, education in years relative to 12.
# The score is standardized once over the generated population before exclusion.
RNGkind("Mersenne-Twister","Inversion","Rejection")
set.seed(1282026)
n <- 1600L
pc <- paste0("pc",1:10)
# This nonalphabetic order is required for the ordered factor and CLI --levels.
stages <- c("none","sparse","moderate","frequent")
ancestry <- sample(c("g1","g2","g3"),n,replace=TRUE,prob=c(.25,.5,.25))
sex <- sample(c("F","M"),n,replace=TRUE)
apoe <- rmultinom(n,2L,c(.14,.08,.78))
x <- data.frame(id=sprintf("synthetic%04d",seq_len(n)),
                prs=as.numeric(scale(rnorm(n))),age=round(pmax(-2.1,pmin(2.2,rnorm(n,.28,.81))),2),
                sex=sex,education=pmin(9L,pmax(-5L,round(rnorm(n,2,3)))),
                e4=apoe[1,],e2=apoe[2,],ancestry=ancestry)
x[pc] <- matrix(rnorm(n*length(pc)),nrow=n)
x$pc1 <- x$pc1+.65*(ancestry=="g1")-.5*(ancestry=="g3")
eta <- with(x,.42*prs+.31*age+.13*(sex=="M")-.05*education+.5*e4-.23*e2+
               .15*(ancestry=="g1")-.24*(ancestry=="g3")+.11*pc1-.07*pc8)
x$stage <- as.character(cut(eta+rlogis(n),c(-Inf,-1,.27,1.54,Inf),labels=stages))
x$age[9] <- NA
x$pc3[12] <- NA
x$sex[17] <- NA
x$stage[27] <- NA
x$prs[31] <- x$ancestry[31] <- NA
save.table(x,"inputs")

# Fit the same serialized input used by the Java CLI.
data <- read.delim(file.path(args[1],"inputs.tsv"),stringsAsFactors=FALSE)
terms <- c("prs","age","sex","education","e4","e2","ancestry",pc)
form <- reformulate(terms,response="stage")
data$stage <- ordered(data$stage,levels=stages)
data$sex <- factor(data$sex,levels=c("F","M"))
data$ancestry <- factor(data$ancestry,levels=c("g2","g1","g3"))
missing <- is.na(data[c(terms,"stage")])
keep <- complete.cases(data[c(terms,"stage")])
excluded <- data.frame(row=which(!keep),id=data$id[!keep],
                       missing_fields=apply(missing[!keep,,drop=FALSE],1,function(z)
                           paste(colnames(missing)[z],collapse=",")))
d <- data[keep,]
design <- model.matrix(form,d)
slope.names <- colnames(design)[-1L]
source <- terms[attr(design,"assign")[-1L]]
is.factor.term <- source %in% c("sex","ancestry")
contrast <- data.frame(column=seq_along(source),term=slope.names,source=source,
                       level=ifelse(is.factor.term,substring(slope.names,nchar(source)+1L),""),
                       reference=ifelse(source=="sex","F",ifelse(source=="ancestry","g2","")))
counts <- as.integer(table(d$stage))
stopifnot(nrow(d)==1595L,all(counts>0),length(slope.names)==18L,!identical(sort(stages),stages))

benchmark <- function(key,package,release,scope) {
    path <- file.path(args[1],key)
    stopifnot(dir.create(path))
    # Direct method calls ensure archived predictions and covariance use archived R code.
    fit <- package$polr(form,data=d,method="logistic",Hess=TRUE,na.action=na.fail,
                        control=list(reltol=1e-13,maxit=2000L))
    b <- fit$coefficients
    cuts <- fit$zeta
    V <- package$vcov.polr(fit)
    probs <- package$predict.polr(fit,newdata=d,type="probs")
    ll <- package$logLik.polr(fit)
    size <- length(b)+length(cuts)
    stopifnot(fit$convergence==0L,identical(names(b),slope.names),
              identical(colnames(probs),stages),identical(rownames(V),c(names(b),names(cuts))),
              all(diff(cuts)>0),all(is.finite(V)),all(diag(V)>0),all(probs>=0),all(probs<=1),
              max(abs(rowSums(probs)-1))<1e-12,is.finite(ll),attr(ll,"df")==size)
    se <- sqrt(diag(V))
    s <- se[names(b)]
    z <- b/s
    ci <- qnorm(.975)*s
    save.table(data.frame(term=names(b),estimate=b,se=s,z=z,p=2*pnorm(abs(z),lower.tail=FALSE),
                          odds_ratio=exp(b),lower=exp(b-ci),upper=exp(b+ci)),"coefficients",path)
    save.table(data.frame(threshold=names(cuts),estimate=cuts,se=se[names(cuts)]),"thresholds",path)
    save.table(data.frame(category=stages,count=counts,proportion=counts/nrow(d)),"observed",path)
    ix <- rep(seq_len(nrow(d)),each=length(stages))
    save.table(data.frame(row=which(keep)[ix],id=d$id[ix],observed=d$stage[ix],
                          category=rep(stages,nrow(d)),probability=as.vector(t(probs))),"estimates",path)
    # optim reports function and gradient evaluations, not the number of Newton iterations.
    save.table(data.frame(rows=nrow(d),parameters=size,log_likelihood=as.numeric(ll),aic=AIC(ll),
                          iterations=NA_integer_),"fit",path)
    save.table(contrast,"design",path)
    save.table(excluded,"excluded",path)
    data.frame(reference=key,R=as.character(getRversion()),MASS=release,installed_MASS=version,
               scope=scope,archive_sha256=if (key=="archive") archive.hash else NA_character_,
               polr_source_sha256=if (key=="archive") source.hash else NA_character_,
               function_evaluations=unname(fit$niter[1]),gradient_evaluations=unname(fit$niter[2]))
}
v <- benchmark("installed",installed,version,"Installed MASS namespace")
if (length(args)==2L)
    v <- rbind(v,benchmark("archive",archived,"7.3-60","Archived R/polr.R with installed MASS dependencies"))
save.table(v,"versions")
print(v[c("reference","R","MASS","installed_MASS","scope")],row.names=FALSE)
