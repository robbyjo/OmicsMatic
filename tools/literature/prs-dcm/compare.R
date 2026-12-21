# Independent P088 checks with base R. No study records are required.
args <- commandArgs(trailingOnly=TRUE)
d <- read.delim(args[1], stringsAsFactors=FALSE)
aou <- args[2] == "aou"
out <- args[3]
models <- if(aou) c("PGS004946","PGS004947") else c("PGS004950","PGS004951")
pcs <- paste0("PC",1:10)
for(m in models) {
    r <- residuals(lm(reformulate(pcs,m), d))
    scale <- if(args[4]=="sample") sd(r) else sqrt(mean((r-mean(r))^2))
    d[[m]] <- (r-mean(r))/scale
}
d <- d[!is.na(d$outcome),]
common <- c(if(aou) c("age","I(age^2)"),"sex",pcs)
e <- d$ancestry=="EUR"
sexF <- d$sex=="F"
pos <- d$outcome==0 | (!is.na(d$carrier) & d$carrier==1)
neg <- d$outcome==0 | (!is.na(d$carrier) & d$carrier==0)
groups <- list(ALL=rep(TRUE,nrow(d)),EUR=e)
if(aou) {
    groups <- c(groups,list(AFR=d$ancestry=="AFR", AMR=d$ancestry=="AMR"))
} else {
    groups <- c(groups,list(NON_EUR=!e,FEMALE=sexF,MALE=!sexF,EUR_FEMALE=e&sexF,
        EUR_MALE=e&!sexF, POSITIVE=pos, EUR_POSITIVE=e&pos, NEGATIVE=neg, EUR_NEGATIVE=e&neg))
}
fit <- function(vars,df) glm(reformulate(vars,"outcome"),df,family=binomial(),
                            control=glm.control(epsilon=1e-12, maxit=100))
odds <- function(f,term) {
    beta <- unname(coef(f)[term])
    # Recompute information at the returned MLE.
    x <- model.matrix(f)
    w <- fitted(f)*(1-fitted(f))
    se <- sqrt(unname(solve(crossprod(x,x*w))[term,term]))
    data.frame(beta=beta,se=se,p=2*pnorm(-abs(beta/se)),or=exp(beta),
               low=exp(beta-1.96*se),high=exp(beta+1.96*se))
}
metrics <- function(y,score) {
    pairs <- outer(score[y==1],score[y==0],"-")
    credits <- (pairs>0)+0.5*(pairs==0)
    auc <- mean(credits)
    delta <- qnorm(.975)*sqrt(var(rowMeans(credits))/nrow(credits)+var(colMeans(credits))/ncol(credits))
    tp <- cumsum(y[order(-score)])
    last <- !duplicated(sort(-score),fromLast=TRUE)
    recall <- c(0,tp[last]/sum(y))
    precision <- c(1,tp[last]/which(last))
    data.frame(auc=auc,low=max(0,auc-delta),high=min(1,auc+delta),
               pr_trapezoid=sum(diff(recall)*(head(precision,-1)+tail(precision,-1))/2),
               average_precision=sum(diff(recall)*precision[-1]))
}
write <- function(tab,file) write.table(tab,file.path(out,file),sep="\t",row.names=FALSE,quote=FALSE)
options(digits=17)
assoc <- disc <- NULL
for(g in names(groups)) for(m in models) {
    s <- d[which(groups[[g]]),]
    cov <- if(length(unique(s$sex))==1) setdiff(common,"sex") else common
    rr <- fit(c(m,cov),s)
    assoc <- rbind(assoc,data.frame(model=m,group=g,n=nrow(s),cases=sum(s$outcome),
        controls=sum(1-s$outcome),odds(rr,m)))
    for(method in c("score","adjusted")) {
        v <- if(method=="score") s[[m]] else fitted(rr)
        disc <- rbind(disc,data.frame(model=m,group=g,prediction=method,metrics(s$outcome,v)))
    }
}
write(assoc,"associations.tsv")
write(disc,"discrimination.tsv")

extra <- NULL
for(g in c("ALL","EUR")) {
    s <- d[which(groups[[g]] & !is.na(d$carrier)),]
    if(aou) {
        m <- if(args[6]=="gwas") models[1] else models[2]
        pool <- if(args[5]=="within") s else d[!is.na(d$carrier),]
        cuts <- unname(quantile(pool[[m]],c(1/3,2/3),type=7))
        s$joint <- factor(cut(s[[m]],c(-Inf,cuts,Inf),labels=FALSE) + 3*s$carrier)
        for(ref in c(1,2)) {
            s$joint <- relevel(s$joint,as.character(ref))
            rr <- fit(c("joint",if(args[7]=="covariates") common),s)
            for(j in 1:6) {
                inCell <- as.integer(as.character(s$joint))==j
                cases <- sum(s$outcome[inCell])
                b <- if(j==ref) data.frame(beta=0,se=NA,p=NA,or=1,low=NA,high=NA) else odds(rr,paste0("joint",j))
                extra <- rbind(extra,data.frame(model=m,group=g,reference=ref,carrier=as.integer(j>3),
                    tertile=1+(j-1)%%3,n=sum(inCell),cases=cases,controls=sum(inCell)-cases,cut1=cuts[1],cut2=cuts[2],b))
            }
        }
    } else {
        s <- s[s$outcome==1,]
        rr <- lm(reformulate(c("carrier",common), models[2]),s)
        b <- summary(rr)$coefficients["carrier",]
        extra <- rbind(extra,data.frame(model=models[2],group=g,n=nrow(s),positive=sum(s$carrier),
            negative=sum(1-s$carrier),beta=b[1],se=b[2],df=df.residual(rr),p=b[4]))
    }
}
write(extra, if(aou) "carrier.tsv" else "case-only.tsv")
