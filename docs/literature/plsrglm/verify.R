# Synthetic controls for R037. Run in a new directory. See docs/plsrglm.md.
stopifnot(packageVersion("plsRglm")=="1.7.1")
set.seed(78102)
for (scenario in c("strong","weak","binary","confounded")) {
    dir.create(scenario)
    n <- 420
    z <- matrix(rnorm(n*9),n)
    x <- z + 0.6*z[,1]
    colnames(x) <- paste0("score",1:9)
    age <- rnorm(n)
    sex <- rbinom(n,1,0.51)
    hospital <- sample(1:3,n,replace=TRUE)
    C <- model.matrix(~age+sex+factor(hospital))[,-1]
    colnames(C) <- c("age","sex","site2","site3")
    if (scenario=="confounded") x[,1] <- x[,1]+age
    g <- switch(scenario, strong=x[,1]-0.6*x[,4]+0.4*x[,9], weak=0,
                binary=0.7*x[,2], confounded=0.45*x[,2]+1.1*age)
    y <- rbinom(n,1,plogis(g + 0.3*age-0.2*sex+0.4*C[,4]))
    id <- sprintf("ID%04d",1:n)
    tab <- function(x,file) write.table(x,file.path(scenario,file),quote=FALSE,row.names=FALSE,sep="\t")
    tab(data.frame(id,outcome=y,x),"scores.tsv")
    tab(data.frame(id,C)[sample(n),],"covariates.tsv")
    # Refit each prefix individually and use the final GLM AIC from that prefix.
    fits <- lapply(1:6,function(k) {
        plsRglm::PLS_glm(dataY=y,dataX=x,nt=k,modele="pls-glm-logistic",verbose=FALSE)
    })
    aic <- c(AIC(glm(y~1,family=binomial())),sapply(fits,function(f) AIC(f$FinalModel)))
    k <- which.min(aic)-1L
    tt <- as.matrix(fits[[6]]$tt)
    null <- glm(y ~ .,data=as.data.frame(C),family=binomial())
    full <- if (k==0) null else glm(y ~ .,data=as.data.frame(cbind(C,tt[,seq_len(k),drop=FALSE])),family=binomial())
    lr <- deviance(null)-deviance(full)
    p <- if (k==0) 1 else anova(null,full,test="LRT")[2,"Pr(>Chi)"]
    tab(data.frame(components=0:6,aic),"path.tsv")
    tab(data.frame(id,tt),"reference.tsv")
    tab(data.frame(n,components=k,null_loglik=as.numeric(logLik(null)),full_loglik=as.numeric(logLik(full)),
                   lr,df=k,p_value=p,partial_cox_snell_r2=1-exp(-lr/n)),"expected.tsv")
}
