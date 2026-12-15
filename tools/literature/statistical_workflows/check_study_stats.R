# Run in an empty directory with Rscript check_study_stats.R /path/to/omicsmatic.jar /path/to/source
# Source files come from the CRAN Git mirrors and are verified by verify_study_stats.py.
args <- commandArgs(trailingOnly=TRUE)
stopifnot(length(args)==2)
library(MASS)
# Read the named functions only. No package initialization or dependency installation.
load_functions <- function(path, names) {
    for (expr in parse(file=file.path(args[2],path))) {
        if (is.call(expr) && identical(expr[[1]],as.name("<-")) &&
            is.symbol(expr[[2]]) && as.character(expr[[2]]) %in% names &&
            is.call(expr[[3]]) && identical(expr[[3]][[1]],as.name("function"))) eval(expr,globalenv())
    }
    stopifnot(all(vapply(names,exists,logical(1),envir=globalenv(),inherits=FALSE)))
}
load_functions("metap12-sumz.R","sumz")
load_functions("RNOmni-RN.R","RankNorm")
load_functions("hscovar-powercalc.R","simpleM")
load_functions("ppcor-ppcor_v1.01.R","pcor")
load_functions("auctestr-auc_compare.R","se_auc")
load_functions("lmtest-lrtest.R",c("lrtest","lrtest.default"))
load_functions("rsq-rsq.R",c("rsq","rsq.partial"))
options(digits=17)
run <- function(op, input, opts, name=op) {
    file <- paste0(name,".tsv")
    write.table(input,file,sep="\t",quote=FALSE,row.names=FALSE)
    rc <- system2("java",c("-jar",shQuote(args[1]),"study-stats",op,
              "--input",file,"--out",name,opts,"--no-config","--no-log"))
    stopifnot(rc==0)
    read.delim(file.path(name,"results.tsv"),check.names=FALSE)
}
delta <- function(a,b,tol=1e-10) {
    stopifnot(length(a)==length(b), all(is.finite(a)), all(is.finite(b)))
    error <- max(abs(a-b))
    stopifnot(error<tol)
    error
}
set.seed(7315)
n <- 170
d <- data.frame(x=rnorm(n),y=rnorm(n),z=rnorm(n),g=rep(1:2,each=n/2))
d$test <- 0.15*d$x+0.5*d$z+0.8*d$g+rnorm(n)
d$event <- rbinom(n,1,plogis(d$x+0.5*d$y-0.3*d$g))
errors <- list()

rn <- run("ranknorm",data.frame(v=round(d$x,1),g=d$g),c("--values","v","--by","g"))
errors$ranknorm <- delta(rn$z,ave(round(d$x,1),d$g,FUN=RankNorm))
probs <- data.frame(p=runif(n),n=sample(20:999,n),g=d$g)
sw <- run("sumz",probs,c("--p","p","--sample-size","n","--by","g"))
for (i in 1:2) {
    a <- subset(probs,g==i)
    oracle <- sumz(a$p, weights=sqrt(a$n))
    errors[[paste0("sumz",i)]] <- delta(c(sw$z[i],sw$p[i]),c(oracle$z,oracle$p))
}
for (method in c("pearson","spearman","kendall")) {
    u <- round(d[c("x","y","z","test")],1)
    v <- run("pcor",u,c("--values","x,y,z,test","--method",method),method)
    expected <- pcor(u,method=method)
    idx <- t(combn(1:4,2))
    errors[[method]] <- delta(c(v$estimate,v$statistic,v$p),
        c(expected$estimate[idx],expected$statistic[idx],expected$p.value[idx]))
}
m <- cor(d)
results <- run("simplem",data.frame(id=colnames(m),m),c("--quant","0.94"))
stopifnot(results$effective_tests==simpleM(m,0.94))
errors$simplem <- 0
tr <- data.frame(child=d$x,mother=d$z,father=d$y)
pt <- run("ptdt",tr,c("--child","child","--mother","mother","--father","father"))
mid <- (d$z+d$y)/2
ref <- t.test((d$x-mid)/sd(mid))
errors$ptdt <- delta(c(pt$mean,pt$t,pt$p,pt$lower95,pt$upper95),
                    c(ref$estimate,ref$statistic,ref$p.value,ref$conf.int))
a <- data.frame(auc=runif(n,.1,.99),positive=sample(40:500,n),negative=sample(70:800,n))
se <- run("auc-se",a,c("--auc","auc","--positive","positive","--negative","negative"))
errors$se_auc <- delta(se$se,se_auc(a$auc,a$positive,a$negative))

for (family in c("gaussian","binomial")) {
    trait <- if (family=="gaussian") "test" else "event"
    stats <- run("compare",d,c("--outcome",trait,"--adjust","x,z","--add","y,g","--family",family),family)
    if (family=="gaussian") {
        m0 <- lm(test~x+z,d)
        m1 <- lm(test~x+z+y+g,d)
        errors$partial <- delta(c(stats$partial_r2,stats$adjusted_partial_r2),
                c(rsq.partial(m1,m0)$partial.rsq,rsq.partial(m1,m0,adj=TRUE)$partial.rsq))
    } else {
        m0 <- glm(event~x+z,d,family=binomial())
        m1 <- glm(event~x+z+y+g,d,family=binomial())
    }
    lr <- lrtest(m0,m1)
    errors[[paste0("lr_",family)]] <- delta(c(stats$lr,stats$p),as.numeric(lr[2,4:5]),1e-8)
}
tables <- data.frame(a=sample(0:100,n,TRUE),b=sample(0:100,n,TRUE),
                     c=sample(0:100,n,TRUE),d=sample(0:100,n,TRUE))
pv <- run("fisher",tables,c("--counts","a,b,c,d"))
errors$fisher <- delta(pv$p,apply(tables,1,function(x) fisher.test(matrix(x,2))$p.value))
print(unlist(errors))
write.table(data.frame(method=names(errors),max_delta=unname(unlist(errors))),"comparison.tsv",
            sep="\t",row.names=FALSE,quote=FALSE)
