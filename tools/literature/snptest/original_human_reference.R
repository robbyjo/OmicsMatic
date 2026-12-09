# Independent ordinary logistic regression for observed public human genotypes under a seeded synthetic outcome.
args <- commandArgs(trailingOnly=TRUE)
stopifnot(length(args) == 2L, !file.exists(args[2L]))
p <- args[1L]
sample <- read.table(file.path(p,"cohort.sample"),header=TRUE,stringsAsFactors=FALSE)
sample <- sample[-1L,,drop=FALSE]
g <- read.table(file.path(p,"cohort.gen"),header=FALSE,stringsAsFactors=FALSE)
y <- as.integer(sample$synthetic_case)
sex <- as.numeric(sample$sex_cov)
modifier <- as.numeric(sample$modifier)
stopifnot(ncol(g)==6L+3L*length(y),length(unique(y))==2L)
result <- list()
j <- 0L
for (i in seq_len(nrow(g))) {
    probs <- matrix(as.numeric(g[i,-seq_len(6L)]),byrow=TRUE,ncol=3L)
    stopifnot(all(rowSums(probs)==1),all(probs %in% c(0,1)))
    dose <- drop(probs %*% 0:2)
    for (design in c("additive","hierarchical","interaction_only_modifier")) {
        formulas <- switch(design,
            additive=list(null=y~sex, additive=y~sex+dose, full=y~sex+dose),
            hierarchical=list(null=y~sex+modifier, additive=y~sex+modifier+dose, full=y~sex+modifier+dose+I(dose*modifier)),
            interaction_only_modifier=list(null=y~sex, additive=y~sex+dose, full=y~sex+dose+I(dose*modifier)))
        null <- glm(formulas$null,family=binomial())
        add <- glm(formulas$additive,family=binomial())
        fit <- glm(formulas$full,family=binomial())
        stopifnot(null$converged,add$converged,fit$converged)
        tab <- coef(summary(fit))
        lrt <- max(0,2*(as.numeric(logLik(fit))-as.numeric(logLik(null))))
        interaction_lrt <- max(0,2*(as.numeric(logLik(fit))-as.numeric(logLik(add))))
        int <- design!="additive"
        j <- j+1L
        result[[j]] <- data.frame(rsid=g[i,3L],design=design,beta=unname(coef(fit)["dose"]),se=tab["dose",2L],
            interaction_beta=if(int) tab["I(dose * modifier)",1L] else NA_real_,
            interaction_se=if(int) tab["I(dose * modifier)",2L] else NA_real_,
            p_joint=pchisq(lrt,if(int) 2L else 1L,lower.tail=FALSE),
            p_interaction=if(int) pchisq(interaction_lrt,1L,lower.tail=FALSE) else NA_real_)
    }
}
options(digits=17)
write.table(do.call(rbind,result),args[2L],sep="\t",quote=FALSE,row.names=FALSE)
