# SPDX-License-Identifier: GPL-3.0-or-later
# Independent base R checks of the R052 carrier-count models (AJHG 2025,
# doi:10.1016/j.ajhg.2025.02.013, supplemental methods pp. 3–10).
args <- commandArgs(trailingOnly=TRUE)
if (length(args)!=1L || !dir.create(args[1])) stop("Usage: Rscript reference.R NEW_DIRECTORY")
out <- args[1]
options(warn=2, digits=17)
save.table <- function(name, x) {
  for (i in seq_along(x)) if (is.double(x[[i]])) {
    stopifnot(all(is.finite(x[[i]])))
    x[[i]] <- sprintf("%.17g",x[[i]])
  }
  write.table(x,file.path(out,paste0(name,".tsv")),row.names=FALSE,quote=FALSE,sep="\t")
}

# Separate populations for the two traits. Conditional on carrier total, draw
# their four counts independently in each sex. No individual records are used.
set.seed(52025)
genes <- sprintf("G%03d",1:100)
state <- sample(rep(c("00","10","01","11"),c(57,18,13,12)))
u <- (0:3)/2
simulate <- function(trait, active, rate, sizes) {
  beta <- numeric(length(genes))
  beta[active] <- sample(.16+qexp(seq(.04,.88,length.out=sum(active)),rate))
  do.call(rbind,lapply(seq_along(genes),function(i) {
    n <- sizes
    car <- t(vapply(seq_len(nrow(n)),function(s) {
      prob <- n[s,]*(1+u*expm1(beta[i]))
      as.vector(rmultinom(1L,sample(90:150,1L),prob))
    },integer(4)))
    colnames(n) <- paste0("n",0:3)
    colnames(car) <- paste0("c",0:3)
    data.frame(trait=trait,gene=genes[i],stratum=c("F","M"),n,car)
  }))
}
A <- simulate("A",substr(state,1,1)=="1",2.1,
              rbind(c(120000,29000,14000,4000),c(100000,22000,9000,3500)))
B <- simulate("B",substr(state,2,2)=="1",2.7,
              rbind(c(96000,25000,12500,3500),c(110000,30000,12000,5000)))
save.table("counts",rbind(A,B))

# Each evidence calculation integrates over positive log-odds ratio b. Dividing
# every weight by exp(b) cancels the common factor in the multinomial ratio.
# In particular log(w0 / exp(b)) = -b even far into the integration tail.
evidence <- function(dat) {
  models <- lapply(split(dat,dat$gene),function(x) {
    n <- as.matrix(x[paste0("n",0:3)])
    car <- as.matrix(x[paste0("c",0:3)])
    a <- drop(n %*% u)/rowSums(n)
    totals <- rowSums(car)
    csum <- colSums(car)
    stopifnot(x$stratum[1]=="F")
    cases <- n[1,3]+n[1,4]
    size <- sum(n[1,])
    function(b, frr=FALSE) {
      d <- -expm1(-b)
      if (frr) {
        # Female contribution divided by exp(b) to keep the improper integral finite.
        q <- totals[1]/(2*(size*exp(-b)+cases*d))
        return(q*(d/(1+2*q*d))^2)
      }
      -csum[1]*b + csum[2]*log1p(-.5*d) + csum[4]*log1p(.5*d) -
        totals[1]*log1p((a[1]-1)*d) - totals[2]*log1p((a[2]-1)*d)
    }
  })
  stopifnot(identical(names(models),genes))
  memo <- new.env(parent=emptyenv())
  function(eta, rr=FALSE) {
    key <- paste(sprintf("%.17g",eta),rr)
    if (exists(key,memo,inherits=FALSE)) return(memo[[key]])
    integral <- function(f) integrate(f,0,Inf,rel.tol=2e-11,abs.tol=1e-13,
                                     subdivisions=300L,stop.on.error=TRUE)$value
    vals <- vapply(models,function(L) {
      density <- function(b) eta*exp(L(b)-eta*b)
      bf <- integral(density)
      m <- integral(function(b) b*density(b))/bf
      ratio <- if (rr) integral(function(b) eta*exp(L(b)+(1-eta)*b))/bf else 0
      inc <- if (rr) integral(function(b) eta*exp(L(b)+(1-eta)*b)*L(b,TRUE))/bf else 0
      c(bf,m,ratio,inc)
    },numeric(4))
    stopifnot(all(is.finite(vals)),all(vals[1,]>0),all(vals[2,]>0))
    memo[[key]] <- list(bf=unname(vals[1,]),mean=unname(vals[2,]),rr=unname(vals[3,]),inc=unname(vals[4,]))
    memo[[key]]
  }
}
ea <- evidence(A)
eb <- evidence(B)

# Differentiate the exponential density under the integral. The derivative
# of log B with respect to log eta is 1 - eta * E[b | data, associated].
opt <- function(f, start, lower, upper) {
  fit <- optim(start,function(x) -f(x)$ll,function(x) -f(x)$score,method="L-BFGS-B",
               lower=lower,upper=upper,control=list(factr=100,pgtol=1e-8,maxit=200))
  result <- f(fit$par)
  stopifnot(fit$convergence==0L,max(abs(result$score))<2e-5,
            all(fit$par>lower),all(fit$par<upper))
  result
}
single <- function(trait, ev) {
  f <- function(par) {
    alpha <- plogis(par[1])
    eta <- exp(par[2])
    z <- ev(eta)
    mix <- (1-alpha)+alpha*z$bf
    pp <- alpha*z$bf/mix
    list(ll=sum(log(mix)),alpha=alpha,eta=eta,
         score=c(sum(pp-alpha),sum(pp*(1-eta*z$mean))))
  }
  z <- opt(f,c(qlogis(.25),log(2)),c(-9,log(.35)),c(9,log(8)))
  data.frame(trait=trait,alpha=z$alpha,eta=z$eta,logLik=z$ll)
}
singles <- rbind(single("A",ea),single("B",eb))
save.table("single",singles)
moments <- function(fit, trait, ev, alpha, eta) {
  z <- ev(eta,TRUE)
  pp <- alpha*z$bf/(1-alpha+alpha*z$bf)
  lambda <- 1+pp*z$inc
  data.frame(fit=fit,trait=trait,gene=genes,alpha=alpha,eta=eta,logBF=log(z$bf),
             posterior=pp,Ebeta=z$mean,ERR=z$rr,lambda=lambda,percentFRR=100*log2(lambda))
}
save.table("genes",rbind(moments("fixed","A",ea,.12,2.4),moments("fixed","B",eb,.12,2.4),
                         moments("mle","A",ea,singles$alpha[1],singles$eta[1]),
                         moments("mle","B",eb,singles$alpha[2],singles$eta[2])))

joint <- function(pi, rates) {
  a <- ea(rates[1])
  b <- eb(rates[2])
  w <- sweep(cbind(1,a$bf,b$bf,a$bf*b$bf),2,pi,"*")
  mix <- rowSums(w)
  pp <- w/mix
  score <- c(colSums(pp)[2:4]-nrow(pp)*pi[2:4],
             sum((pp[,2]+pp[,4])*(1-rates[1]*a$mean)),
             sum((pp[,3]+pp[,4])*(1-rates[2]*b$mean)))
  list(ll=sum(log(mix)),pi=pi,rates=rates,pp=pp,score=score)
}
a <- singles$alpha[1]
b <- singles$alpha[2]
independent <- c((1-a)*(1-b),a*(1-b),(1-a)*b,a*b)
null <- sum(singles$logLik)
stopifnot(abs(joint(independent,singles$eta)$ll-null)<1e-10)

# Refit both rates and all three independent mixing logits in the full model.
full <- opt(function(par) {
  w <- c(1,exp(par[1:3]))
  joint(w/sum(w),exp(par[4:5]))
},c(log(independent[2:4]/independent[1]),log(singles$eta)),
  c(rep(-14,3),rep(log(.35),2)),c(rep(14,3),rep(log(8),2)))

# Holding marginal prevalences and rates fixed leaves only the shared mass.
fixed.at <- function(s) joint(c(1-a-b+s,a-s,b-s,s),singles$eta)
bounds <- c(max(0,a+b-1),min(a,b))
best <- optimize(function(x) fixed.at(x)$ll,bounds,maximum=TRUE,tol=1e-12)
points <- c(best$maximum,bounds,a*b)
fixed <- fixed.at(points[which.max(vapply(points,function(s) fixed.at(s)$ll,0))])
# Supplementary method 2 fixes only the two marginal prevalences. Refit
# both exponential rates together with the probability of association in both.
width <- diff(bounds)
marginal <- opt(function(par) {
  frac <- plogis(par[1])
  s <- bounds[1]+width*frac
  z <- joint(c(1-a-b+s,a-s,b-s,s),exp(par[2:3]))
  ds <- sum(c(1,-1,-1,1)*colSums(z$pp)/z$pi)
  z$score <- c(ds*width*frac*(1-frac),z$score[4:5])
  z
},c(qlogis((a*b-bounds[1])/width),log(singles$eta)),
  c(-14,rep(log(.35),2)),c(14,rep(log(8),2)))
stopifnot(full$ll+1e-8>=marginal$ll,marginal$ll+1e-8>=fixed$ll,
          fixed$ll+1e-8>=null,abs(sum(marginal$pi[c(2,4)])-a)<1e-12,
          abs(sum(marginal$pi[c(3,4)])-b)<1e-12)
summary.row <- function(fit,z) {
  statistic <- max(0,2*(z$ll-null))
  data.frame(fit=fit,eta1=z$rates[1],eta2=z$rates[2],pi00=z$pi[1],pi10=z$pi[2],
             pi01=z$pi[3],pi11=z$pi[4],logLik=z$ll,nullLogLik=null,
             statistic=statistic,p=pchisq(statistic,1,lower.tail=FALSE))
}
posteriors <- function(fit,z) {
  data.frame(fit=fit,gene=genes,p00=z$pp[,1],p10=z$pp[,2],p01=z$pp[,3],p11=z$pp[,4])
}
save.table("joint",rbind(summary.row("full",full),summary.row("fixed",fixed),
                         summary.row("marginal",marginal)))
save.table("posteriors",rbind(posteriors("full",full),posteriors("fixed",fixed),
                              posteriors("marginal",marginal)))
cat("Validated reference calculations with",R.version.string,"\n")
