# SPDX-License-Identifier: GPL-3.0-or-later
# Model terms and rows are validated by MixedCountsDesign.
options(digits=17,warn=1,contrasts=c("contr.treatment","contr.poly"))
skip <- function(text) {
  message(text)
  quit(save="no",status=3)
}
need <- function(package) {
  if (!requireNamespace(package,quietly=TRUE))
    skip(paste("Install or repair the R package",package,"and its dependencies for this Rscript."))
}
need("jsonlite")
cfg <- jsonlite::read_json("request.json",simplifyVector=TRUE)
vec <- function(x) as.character(unlist(x,use.names=FALSE))
fixed <- vec(cfg$terms)
dropped <- vec(cfg$test)
groups <- vec(cfg$random)
factors <- vec(cfg$factors)
margins <- vec(cfg$emmeans)
packages <- c("glmmTMB","TMB","jsonlite",if (length(margins)) "emmeans",if (cfg$diagnostics) "DHARMa")
for (pkg in packages) need(pkg)
if (cfg$diagnostics && !"simulateREs" %in% names(formals(DHARMa::simulateResiduals)))
  skip("Update DHARMa to a version with explicit simulateREs support.")
if (cfg$coding=="sum") options(contrasts=c("contr.sum","contr.poly"))
out <- function(file,x) {
  if (!nrow(x)) stop("Empty output: ",file)
  write.table(x,file=paste0(file,".tsv"),sep="\t",row.names=FALSE,
              quote=TRUE,qmethod="double",fileEncoding="UTF-8")
}
d <- read.delim("selected.tsv",check.names=FALSE,colClasses="character",na.strings=NULL,
                quote='"',comment.char="",fileEncoding="UTF-8")
stopifnot(nrow(d)==cfg$rows,!anyDuplicated(d$id))
for (k in c(groups,factors)) d[[k]] <- factor(d[[k]],levels=unique(d[[k]]))
for (k in c(cfg$response,vec(cfg$numeric),if (nzchar(cfg$offset)) cfg$offset)) {
  d[[k]] <- as.numeric(d[[k]])
  if (any(!is.finite(d[[k]]))) stop("Invalid numeric input in ",k)
}
family <- switch(cfg$family,compois=glmmTMB::compois(link="log"),
                 beta=glmmTMB::beta_family(link="logit"),nbinom1=glmmTMB::nbinom1(link="log"),
                 nbinom2=glmmTMB::nbinom2(link="log"),stop("Unknown family"))

fit <- function(terms) {
  rhs <- c("1",terms,if (length(groups)) paste0("(1|",groups,")"),
           if (nzchar(cfg$offset)) paste0("offset(",cfg$offset,")"))
  formula <- reformulate(rhs,response=cfg$response)
  obj <- glmmTMB::glmmTMB(formula,data=d,family=family,na.action=na.fail,REML=FALSE,
                         control=glmmTMB::glmmTMBControl(rank_check="stop",parallel=1L))
  if (!isTRUE(obj$fit$convergence==0) || !isTRUE(obj$sdr$pdHess) ||
      !is.finite(logLik(obj)) || nobs(obj)!=nrow(d))
    stop("Unreliable model fit. Check convergence, the Hessian, scaling and estimability before inference.")
  obj
}
run <- function() {
  models <- list(full=fit(fixed))
  if (length(dropped)) models$reduced <- fit(setdiff(fixed,dropped))
  stats <- coefs <- random <- list()
  for (k in names(models)) {
    model <- models[[k]]
    ll <- logLik(model)
    stats[[k]] <- data.frame(model=k,n=nobs(model),parameters=attr(ll,"df"),loglik=as.numeric(ll),
                            aic=AIC(model),bic=BIC(model),dispersion=sigma(model))
    mat <- summary(model)$coefficients$cond
    coefs[[k]] <- data.frame(model=k,term=rownames(mat),estimate=mat[,1],se=mat[,2],z=mat[,3],p=mat[,4])
    if (length(groups)) {
      var <- glmmTMB::VarCorr(model)$cond
      for (g in groups) {
        sd <- as.numeric(attr(var[[g]],"stddev"))
        if (sd<1e-4) warning("Near-zero random intercept SD for ",g," in ",k,". Review the grouping structure.")
        random[[length(random)+1L]] <- data.frame(model=k,group=g,levels=nlevels(d[[g]]),sd=sd)
      }
    }
  }
  out("models",do.call(rbind,stats))
  out("coefficients",do.call(rbind,coefs))
  if (length(groups)) out("random",do.call(rbind,random))
  if (length(dropped)) {
    a <- anova(models$reduced,models$full)
    out("lrt",data.frame(statistic=a[2,"Chisq"],df=a[2,"Chi Df"],p=a[2,"Pr(>Chisq)"]))
  }
  selected <- models[[cfg$report]]
  out("fitted",data.frame(id=d$id,link=predict(selected,type="link"),
                          response=predict(selected,type="response")))
  if (length(margins)) {
    means <- pairs <- list()
    for (m in margins) {
      by <- if (cfg$stratify) setdiff(margins,m) else NULL
      grid <- emmeans::emmeans(selected,specs=m,by=by,weights="equal",type="link")
      est <- as.data.frame(summary(grid,type="link"))
      cmp <- emmeans::contrast(grid,method="pairwise",adjust="none")
      tests <- as.data.frame(emmeans::test(cmp,by=if (cfg$pool) NULL else by,adjust=cfg$adjust))
      means[[m]] <- data.frame(factor=m,stratum=if (length(by)) as.character(est[[by]]) else "",
                               level=as.character(est[[m]]),estimate=est$emmean,se=est$SE,df=est$df)
      pairs[[m]] <- data.frame(factor=m,stratum=if (length(by)) as.character(tests[[by]]) else "",
                               contrast=tests$contrast,estimate=tests$estimate,se=tests$SE,df=tests$df,
                               statistic=tests[[if ("z.ratio" %in% names(tests)) "z.ratio" else "t.ratio"]],
                               adjusted=tests$p.value)
    }
    out("means",do.call(rbind,means))
    out("pairs",do.call(rbind,pairs))
  }
  if (cfg$diagnostics) {
    sim <- DHARMa::simulateResiduals(selected,n=cfg$nsim,seed=cfg$seed,plot=FALSE,
                                   simulateREs=cfg$simulate,refit=FALSE,method="PIT")
    stopifnot(sim$nObs==nrow(d),sim$nSim==cfg$nsim,length(sim$scaledResiduals)==nrow(d))
    out("residuals",data.frame(id=d$id,scaled=sim$scaledResiduals))
    u <- DHARMa::testUniformity(sim,plot=FALSE)
    s <- DHARMa::testDispersion(sim,plot=FALSE)
    out("diagnostics",data.frame(test=c("uniformity","dispersion"),
                                 statistic=c(as.numeric(u$statistic),as.numeric(s$statistic)),
                                 p=c(u$p.value,s$p.value)))
  }
}
notes <- character()
note <- function(x) notes <<- unique(c(notes,trimws(conditionMessage(x))))
withCallingHandlers(run(),warning=function(x) {
  note(x)
  invokeRestart("muffleWarning")
},message=function(x) {
  note(x)
  invokeRestart("muffleMessage")
})
versions <- vapply(packages,function(k) as.character(packageVersion(k)),character(1))
out("versions",data.frame(package=c("R",packages),version=c(as.character(getRversion()),versions)))
jsonlite::write_json(list(notes=notes,rows=nrow(d)),"done.json",auto_unbox=FALSE)
