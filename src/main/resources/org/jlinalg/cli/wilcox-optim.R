# SPDX-License-Identifier: GPL-3.0-or-later
# Independent base R check of Wilcox et al. (AJHG 2025), supplementary methods pp. 3-10.
args <- commandArgs(trailingOnly=TRUE)
if (length(args)!=2L || !(args[2] %in% c("single","full","marginal","fixed")))
    stop("Usage: Rscript --vanilla wilcox-optim.R counts.tsv single|full|marginal|fixed")
mode <- args[2]
read <- function(path) read.delim(path,check.names=FALSE,quote="",na.strings=NULL,
    comment.char="",colClasses="character",fileEncoding="UTF-8")
counts <- read(args[1])
singles <- read("single.tsv")
traits <- unique(counts$trait)
if (!length(traits) || !identical(traits,singles$trait) || (mode!="single" && length(traits)!=2L))
    stop("Check the trait order in counts.tsv and single.tsv")
num <- function(x) {
    v <- as.numeric(x)
    if (any(!is.finite(v))) stop("Check numeric inputs and Java starting estimates")
    v
}
for (name in c(paste0("n",0:3),paste0("c",0:3))) counts[[name]] <- num(counts[[name]])
for (name in c("alpha","eta","logLik")) singles[[name]] <- num(singles[[name]])
limits <- log(c(.05,50))

# Divide all four weights by exp(beta). This common factor cancels in the
# multinomial likelihood. Integrate relative to the maximum log density.
model <- function(group) {
    n <- as.matrix(group[paste0("n",0:3)])
    cts <- as.matrix(group[paste0("c",0:3)])
    avg <- drop(n %*% ((0:3)/2))/rowSums(n)
    keep <- rowSums(cts)>0 & is.finite(avg) & avg>0
    if (!any(keep)) return(function(rate) c(0,0))
    avg <- avg[keep]
    totals <- rowSums(cts)[keep]
    k <- colSums(cts[keep,,drop=FALSE])
    likelihood <- function(beta) {
        d <- -expm1(-beta)
        t <- exp(-beta)
        ll <- -k[1]*beta + k[2]*log1p(-.5*d) + k[4]*log1p(.5*d)
        for (i in seq_along(avg)) {
            den <- ifelse(beta<.5,log1p((avg[i]-1)*d),log(avg[i]+(1-avg[i])*t))
            ll <- ll-totals[i]*den
        }
        ll
    }
    # Beyond last, the positive part of the derivative is bounded by
    # bound*exp(-beta), below one percent of even the smallest prior rate.
    bound <- k[4]/2+sum(totals*pmax(1-avg,0)/avg)
    last <- max(1,ceiling(log1p(100*bound/.05)))
    grid <- seq(0,last,by=.25)
    ll <- likelihood(grid)
    function(rate) {
        logf <- function(b) likelihood(b)-rate*b
        y <- ll-rate*grid
        # Split distinct modes before centering. Include a tail of at least
        # fifty exponential scale lengths beyond the decreasing region.
        minima <- which(diff(sign(diff(y)))>0)+1L
        edges <- c(0,grid[minima],last+52/(rate+k[1]))
        parts <- lapply(seq_len(length(edges)-1L),function(i) {
            lo <- edges[i]
            hi <- edges[i+1L]
            span <- c(lo,min(hi,last))
            pos <- optimize(logf,span,maximum=TRUE,tol=1e-11)$maximum
            candidates <- c(lo,pos,min(hi,last))
            center <- candidates[which.max(logf(candidates))]
            peak <- logf(center)
            radius <- function(x) {
                if (logf(x)>peak-48) return(x)
                uniroot(function(b) logf(b)-peak+48,sort(c(x,center)),tol=1e-13)$root
            }
            # Rescale each side to a unit interval so narrow boundary
            # spikes are visible to the first pass of adaptive quadrature.
            moments <- c(0,0)
            for (end in c(radius(lo),radius(hi))) {
                width <- end-center
                if (width==0) next
                for (j in 0:1) {
                    f <- function(u) {
                        b <- center+width*u
                        exp(logf(b)-peak)*b^j
                    }
                    v <- integrate(f,0,1,rel.tol=1e-9,abs.tol=1e-13,subdivisions=300L)
                    moments[j+1L] <- moments[j+1L]+abs(width)*v$value
                }
            }
            if (!all(is.finite(moments)) || moments[1]<=0) stop("Unresolved peak or nonfinite integral")
            c(peak+log(moments[1]),moments[2]/moments[1])
        })
        m <- do.call(rbind,parts)
        scale <- max(m[,1])
        w <- exp(m[,1]-scale)
        # d log B / d log(rate) = 1 - rate * conditional mean log odds.
        c(log(rate)+scale+log(sum(w)),1-rate*sum(w*m[,2])/sum(w))
    }
}

evidence <- function(data) {
    ids <- unique(data$gene)
    groups <- split(data,factor(data$gene,levels=ids))
    models <- lapply(groups,model)
    previous <- NULL
    value <- NULL
    function(rate) {
        if (!identical(rate,previous)) {
            value <<- tryCatch(vapply(models,function(f) f(rate),numeric(2)),error=function(e)
                stop("R quadrature failed. Inspect extreme counts or narrow likelihood peaks. ",conditionMessage(e)))
            if (!all(is.finite(value))) stop("Nonfinite R evidence. Review counts and rates")
            previous <<- rate
        }
        value
    }
}
by.trait <- lapply(traits,function(trait) counts[counts$trait==trait,,drop=FALSE])
if (mode!="single" && !identical(unique(by.trait[[1]]$gene),unique(by.trait[[2]]$gene)))
    stop("Align gene identifiers and ordering across traits")
ev <- lapply(by.trait,evidence)

# Use log-sum-exp throughout. Clip extreme one-sided derivatives only at
# the optimization step, leaving likelihoods and posterior weights intact.
mixture <- function(logs,weights) {
    z <- sweep(logs,2,log(weights),"+")
    mx <- apply(z,1,max)
    denom <- mx+log(rowSums(exp(z-mx)))
    list(ll=sum(denom),pp=exp(z-denom),
         gradient=colSums(exp(pmin(logs-denom,200))))
}

refine <- function(target,f,start,lower,upper,java) {
    start <- pmax(lower,pmin(upper,start))
    opt <- optim(start,function(x) -f(x)$ll,function(x) -f(x)$score,
                 method="L-BFGS-B",lower=lower,upper=upper,
                 control=list(factr=1e4,pgtol=1e-6,maxit=200L))
    if (!is.finite(opt$value)) stop("Nonfinite objective for ",target,". Inspect counts and fit boundaries")
    if (opt$convergence!=0L) warning(target," optimizer did not converge. ",opt$message)
    data.frame(target=target,logLik=-opt$value,difference=-opt$value-java,convergence=opt$convergence)
}

rows <- lapply(seq_along(traits),function(i) {
    fit <- function(x) {
        a <- x[1]
        h <- ev[[i]](exp(x[2]))
        z <- mixture(cbind(0,h[1,]),c(1-a,a))
        list(ll=z$ll,score=c(diff(z$gradient),sum(z$pp[,2]*h[2,])))
    }
    if (singles$alpha[i]==0) warning("No positive mixture weight for single",i,". Its rate is unidentified")
    refine(paste0("single",i),fit,c(singles$alpha[i],log(singles$eta[i])),
           c(0,limits[1]),c(1,limits[2]),singles$logLik[i])
})

if (mode!="single") {
    joint <- read("joint.tsv")
    if (nrow(joint)!=1L || joint$fit!=mode) stop("Check joint.tsv and selected model")
    pi <- num(unlist(joint[c("pi00","pi10","pi01","pi11")]))
    rates <- num(c(joint$eta1,joint$eta2))
    x <- singles$alpha[1]
    y <- singles$alpha[2]
    if (mode=="full") {
        # Three independent conditional probabilities cover the closed simplex.
        init <- c(sum(pi[3:4]),if (sum(pi[1:2])>0) pi[2]/sum(pi[1:2]) else x,
                  if (sum(pi[3:4])>0) pi[4]/sum(pi[3:4]) else x)
        table.at <- function(q) {
            b <- q[1]
            s <- q[2]
            t <- q[3]
            list(w=c((1-b)*(1-s),(1-b)*s,b*(1-t),b*t),
                 jac=rbind(c(s-1,-s,1-t,t),c(b-1,1-b,0,0),c(0,0,-b,b)))
        }
    } else {
        # A convex combination of the two extremal tables keeps both
        # marginal prevalences fixed even when one prevalence is zero.
        left <- c(max(0,(1-x)-y),min(x,1-y),min(y,1-x),max(0,x-(1-y)))
        right <- c(1-max(x,y),max(0,x-y),max(0,y-x),min(x,y))
        init <- if (right[4]>left[4]) (pi[4]-left[4])/(right[4]-left[4]) else .5
        table.at <- function(q) list(w=(1-q[1])*left+q[1]*right,jac=rbind(right-left))
    }
    lower <- rep(0,length(init))
    upper <- rep(1,length(init))
    if (mode!="fixed") {
        init <- c(init,log(rates))
        lower <- c(lower,rep(limits[1],2))
        upper <- c(upper,rep(limits[2],2))
    }
    fit <- function(q) {
        rate <- if (mode=="fixed") singles$eta else exp(tail(q,2))
        a <- ev[[1]](rate[1])
        b <- ev[[2]](rate[2])
        tab <- table.at(q)
        z <- mixture(cbind(0,a[1,],b[1,],a[1,]+b[1,]),tab$w)
        score <- drop(tab$jac %*% z$gradient)
        if (mode!="fixed") score <- c(score,sum((z$pp[,2]+z$pp[,4])*a[2,]),
                                      sum((z$pp[,3]+z$pp[,4])*b[2,]))
        list(ll=z$ll,score=score)
    }
    rows[[3]] <- refine("joint",fit,init,lower,upper,num(joint$logLik))
}
result <- do.call(rbind,rows)
for (name in c("logLik","difference")) result[[name]] <- sprintf("%.17g",result[[name]])
write.table(result,"optim.tsv",sep="\t",quote=FALSE,row.names=FALSE)
