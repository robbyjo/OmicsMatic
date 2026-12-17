# SPDX-License-Identifier: GPL-3.0-or-later
# Independent explicit formula fits on the same complete numerical tables.
options(digits=17)
pkgs <- c("glmmTMB","TMB","DHARMa","emmeans","jsonlite")
for (p in pkgs) {
  if (!requireNamespace(p, quietly=TRUE)) {
    message("SKIP3. Install or repair ",p," in the Rscript library.")
    quit(status=3)
  }
}
if (!"simulateREs" %in% names(formals(DHARMa::simulateResiduals))) {
  message("SKIP3. Update DHARMa for explicit simulation mode support.")
  quit(status=3)
}
writeLines(c(R.version.string, vapply(pkgs,function(p)
  paste(p,as.character(packageVersion(p))),character(1))),"runtime.txt")
suppressPackageStartupMessages(library(glmmTMB))
suppressPackageStartupMessages(library(emmeans))
save_table <- function(tag,suffix,x) {
  write.table(x,paste0(tag,"-",suffix,".tsv"),sep="\t",row.names=FALSE,quote=FALSE)
}
table_in <- function(tag) read.delim(paste0(tag,".tsv"),stringsAsFactors=FALSE)
references <- function(tag,models,selected) {
  stats <- do.call(rbind,lapply(models,function(m)
    data.frame(n=nobs(m),parameters=attr(logLik(m),"df"),loglik=as.numeric(logLik(m)),
               aic=AIC(m),bic=BIC(m),dispersion=sigma(m))))
  save_table(tag,"models",stats)
  save_table(tag,"coefficients",do.call(rbind,lapply(models,function(m) {
    z <- summary(m)$coefficients$cond
    data.frame(term=rownames(z),estimate=z[,1],se=z[,2],z=z[,3],p=z[,4])
  })))
  save_table(tag,"random",do.call(rbind,lapply(models,function(m) {
    v <- VarCorr(m)$cond
    data.frame(group=names(v),sd=vapply(v,function(x) sqrt(x[1,1]),numeric(1)))
  })))
  save_table(tag,"fitted",data.frame(response=fitted(selected)))
  if (length(models)==2) {
    delta <- 2*(stats$loglik[1]-stats$loglik[2])
    k <- stats$parameters[1]-stats$parameters[2]
    save_table(tag,"lrt",data.frame(statistic=delta,df=k,p=pchisq(delta,k,lower.tail=FALSE)))
  }
}
pair_table <- function(p) {
  data.frame(contrast=as.character(p$contrast),estimate=p$estimate,se=p$SE,
             statistic=p$z.ratio,adjusted=p$p.value)
}
for (tag in c("panel1","panel2","panel3","literal")) {
  x <- table_in(tag)
  x$group <- factor(x$group,levels=c("cKO","WT"))
  x$time <- factor(x$time,levels=c("07d","28d","90d"))
  x$subject <- factor(x$subject,levels=unique(x$subject))
  fit0 <- glmmTMB(value ~ group + time + (1|subject), family=compois(link="log"),data=x)
  fit1 <- glmmTMB(value ~ group*time + (1|subject), family=compois(link="log"),data=x)
  references(tag,list(fit1,fit0),fit0)
  group <- summary(pairs(emmeans(fit0,~group)),adjust="tukey")
  time <- summary(pairs(emmeans(fit0,~time)),adjust="tukey")
  save_table(tag,"pairs",rbind(pair_table(group),pair_table(time)))
}

options(contrasts=c("contr.sum","contr.poly"))
for (tag in c("six","nine")) {
  x <- table_in(tag)
  for (col in c("Segment","Group","Mouse")) x[[col]] <- factor(x[[col]],levels=unique(x[[col]]))
  m <- glmmTMB(percent ~ Segment*Group+(1|Mouse),data=x,family=beta_family(link="logit"))
  references(tag,list(m),m)
  a <- test(pairs(emmeans(m,~Segment|Group)),by=NULL,adjust="sidak")
  b <- test(pairs(emmeans(m,~Group|Segment)),by=NULL,adjust="sidak")
  save_table(tag,"pairs",rbind(pair_table(a),pair_table(b)))
  sim <- DHARMa::simulateResiduals(m,seed=123,n=250,simulateREs="conditional",plot=FALSE)
  save_table(tag,"residuals",data.frame(scaled=residuals(sim)))
  u <- DHARMa::testUniformity(sim,plot=FALSE)
  v <- DHARMa::testDispersion(sim,plot=FALSE)
  save_table(tag,"diagnostics",data.frame(statistic=as.numeric(c(u$statistic,v$statistic)),
                                          p=c(u$p.value,v$p.value)))
}

# A controlled joint two-term test. No P170 original study rows are used.
options(contrasts=c("contr.treatment","contr.poly"))
set.seed(102)
d <- expand.grid(block=paste0("b",seq_len(6)),person=paste0("p",seq_len(28)),visit=1:3)
n <- nrow(d)
d$id <- sprintf("n%03d",seq_len(n))
d$x <- rnorm(n)
d$w <- rnorm(n)
d$u <- rnorm(n)
d$off <- runif(n,-.2,.2)
mu <- exp(2+.3*d$x-.1*d$w+.05*d$u+.08*d$x*d$u+.06*d$x*d$w+d$off+
          rnorm(6,sd=.35)[d$block]+rnorm(28,sd=.5)[d$person])
d$count <- rnbinom(n,mu=mu,size=4)
save_table("nb","data",d)
d <- read.delim("nb-data.tsv")
for (g in c("person","block")) d[[g]] <- factor(d[[g]],levels=unique(d[[g]]))
for (type in c("nbinom1","nbinom2")) {
  family <- if (type=="nbinom1") nbinom1() else nbinom2()
  f <- glmmTMB(count ~ x+w+u+x:w+x:u+(1|block)+(1|person)+offset(off),data=d,family=family)
  r <- glmmTMB(count ~ x+w+u+(1|block)+(1|person)+offset(off),data=d,family=family)
  references(type,list(f,r),f)
}
a <- c(.0001,.005,.009,.025,.0031,.05)
b <- c(.001,.005,.001,.034,.003,.038)
save_table("test","data",data.frame(id=seq_along(a),reference_p=a,alternative_p=b))
z <- cor.test(a,b)
save_table("test","correlation",data.frame(n=length(a),pearson_r=unname(z$estimate),p=z$p.value))
