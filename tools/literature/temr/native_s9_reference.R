# Independent conditional Gaussian fits and direct original TEMR on P177 S9.
args <- commandArgs(trailingOnly=TRUE);stopifnot(length(args)==2L)
work <- normalizePath(args[1]);.libPaths(c(normalizePath(args[2]),.libPaths()))
stopifnot(as.character(packageVersion("TEMR"))=="0.1.0")
inputs <- read.delim(file.path(work,"s9.tsv"),check.names=FALSE);stopifnot(nrow(inputs)==79)
pop <- c("EAS","AFR","HIS","EUR");n <- 32;i <- seq_len(n)
x <- sapply(seq_along(pop),function(j) .05+.008*i+.002*j+.005*sin(.3*i*j))
sx <- sapply(seq_along(pop),function(j) .007+.0007*(i%%7)+.0004*j)
sy <- sapply(seq_along(pop),function(j) .026+.006*(i%%4)+.002*j)
y <- sapply(seq_along(pop),function(j) ifelse(j==1,.11,0)+(.07*j-.15)*x[,j]+.035*sin(i*(j+1)))
for(v in c("x","y","sy","sx")) {z <- get(v);colnames(z)<-pop;assign(v,z)}
write_tsv <- function(x,path) write.table(x,path,sep="\t",quote=FALSE,row.names=FALSE,na="NA")
panel <- do.call(rbind,lapply(seq_len(n),function(k) data.frame(snp=paste0("generated",k),population=pop,effect_allele="A",other_allele="G",
    beta_x=x[k,],se_x=sx[k,],beta_y=y[k,],se_y=sy[k,])))
options(digits=17);write_tsv(panel,file.path(work,"instruments.tsv"))
pop_fit <- lapply(seq_along(pop),function(j) {
    eg <- summary(lm(y[,j] ~ x[,j],weights=1/sy[,j]^2))$coefficients
    iv <- summary(lm(y[,j] ~ 0 + x[,j],weights=1/sy[,j]^2))$coefficients
    c(ivw=iv[1,1],slope=eg[2,1],intercept=eg[1,1],pleio=as.numeric(eg[1,4]<.05))
})
est <- vapply(pop_fit,function(a) if(a["pleio"]==1) a["slope"] else a["ivw"],numeric(1))
write_tsv(data.frame(population=pop,do.call(rbind,pop_fit)),file.path(work,"regressions.tsv"))
prep <- function(mode) {
    ratio <- y/x
    for(j in seq_along(pop)) if(pop_fit[[j]]["pleio"]==1)
        ratio[,j]<-pop_fit[[j]][if(mode=="paper") "slope" else "intercept"]
    variance <- (sy^2+ratio^2*sx^2)/x^2
    list(r=ratio,scale=if(mode=="paper") sqrt(variance) else variance)
}
moments <- lapply(c("paper","package-0.1.0"),prep);names(moments) <- c("paper","package-0.1.0")
results <- list();original <- list()
for(h in seq_len(nrow(inputs))) {
    rec <- inputs[h,]
    corr <- diag(4);dimnames(corr) <- list(pop,pop)
    q <- 0L
    for(ab in list(c(4,1),c(4,2),c(4,3),c(1,2),c(1,3),c(2,3))) {
        q <- q+1L
        corr[ab[1],ab[2]] <- corr[ab[2],ab[1]] <- rec[[paste0("r",q)]]
    }
    dest <- file.path(work,sprintf("s9-%02d",h));dir.create(dest,showWarnings=FALSE)
    write_tsv(data.frame(population=pop,corr),file.path(dest,"rho.tsv"))
    eig <- min(eigen(corr,symmetric=TRUE,only.values=TRUE)$values)
    regular <- eig>1.5e-9+4e-12
    for(mode in names(moments)) for(t in 1:3) {
        p <- moments[[mode]]
        row <- data.frame(id=h,population=pop[t],mode=mode,min_eigenvalue=eig,eligible=regular,beta=NA,se=NA,lr=NA,log_p=NA)
        if(regular) {
            z <- vapply(seq_len(n),function(s) {
                cov <- outer(p$scale[s,],p$scale[s,])*corr
                a <- -t
                inv <- if(mode=="paper") solve(cov[a,a]) else MASS::ginv(cov[a,a])
                projection <- cov[t,a,drop=FALSE] %*% inv
                c(p$r[s,t]-projection %*% (p$r[s,a]-est[a]),cov[t,t]-projection%*%cov[a,t])
            },numeric(2))
            stopifnot(all(z[2,]>0))
            weights <- 1/z[2,]
            row$beta <- lm.wfit(matrix(1,n,1),z[1,],weights)$coefficients[[1]]
            row$se <- sqrt(1/sum(weights))
            row$lr <- (row$beta/row$se)^2
            row$log_p <- pchisq(row$lr,df=1,lower.tail=FALSE,log.p=TRUE)
        }
        results[[length(results)+1L]] <- row
    }
    conditions <- character()
    actual <- tryCatch(withCallingHandlers(TEMR::TEMR(x,y,sx,sy,corr,"BFGS"),warning=function(w){
        conditions <<- c(conditions,conditionMessage(w));invokeRestart("muffleWarning")}),error=identity)
    for(t in 1:3) {
        row <- data.frame(id=h,population=pop[t],status="returned",beta=NA,signed=NA,p=NA,diagnostic=paste(unique(conditions),collapse=" | "))
        if(inherits(actual,"error")) {
            row$status <- "error";row$diagnostic <- conditionMessage(actual)
        } else {
            values <- actual$resultall[[t]]
            row$beta <- unname(values$beta);row$signed <- values$stat;row$p <- values$pvalue
        }
        original[[length(original)+1L]] <- row
    }
}
write_tsv(do.call(rbind,results),file.path(work,"gaussian.tsv"))
write_tsv(do.call(rbind,original),file.path(work,"direct-original.tsv"))
