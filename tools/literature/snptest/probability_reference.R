# Generate a reproducible binary-trait challenge and fit the observed-data likelihood.
# The two uncertain variants have identical dosage per person and different GP vectors.
args <- commandArgs(trailingOnly=TRUE)
if (length(args) != 1L || file.exists(args[1])) stop("Supply one new output directory")
dir.create(args[1], recursive=FALSE)
dest <- normalizePath(args[1])
set.seed(811619)
n <- 960L
age <- round(rnorm(n), 5)
female <- rbinom(n, 1L, 0.52)
carrier <- rbinom(n, 1L, 0.27)
# d/32 is the dosage. The genotype probabilities below are exact binary fractions.
d <- sample(2:62, n, replace=TRUE)
p2_min <- pmax(d-32L, 0L)/32
p2_max <- d/64
gp <- function(p2) cbind(1-d/32+p2, d/32-2*p2, p2)
a <- gp((3*p2_min+p2_max)/4)
b <- gp((p2_min+3*p2_max)/4)
g <- 0:2
u <- runif(n)
latent <- as.integer(u > a[,1]) + as.integer(u > rowSums(a[,1:2]))
y <- rbinom(n,1L,plogis(-1.60 + .30*age - .25*female + .42*carrier +
                               .90*latent + 1.25*latent*carrier))
stopifnot(all(rowSums(a)==1),all(rowSums(b)==1),all(drop(a%*%g)==drop(b%*%g)))
hard <- sapply(g, function(k) as.numeric(latent==k))
variants <- list(GP_A=a, GP_B=b, GP_A_FLIP=a[,3:1], CERTAIN=hard)
unavailable <- c(7L,118L,299L,481L,739L)
for (id in names(variants)) variants[[id]][unavailable,] <- 0
participants <- sprintf("S%04d",seq_len(n))
sample_file <- file.path(dest,"challenge.sample")
cat("ID_1 ID_2 missing age female carrier outcome\n0 0 0 C C C B\n",file=sample_file)
write.table(data.frame(id1=participants,id2=participants,missing=0,age=age,
                       female=female,carrier=carrier,y=y), file=sample_file,append=TRUE,
            col.names=FALSE,row.names=FALSE,quote=FALSE,sep=" ")
gen <- file(file.path(dest,"challenge.gen"),"w")
for (i in seq_along(variants)) {
    id <- names(variants)[i]
    alleles <- if (id=="GP_A_FLIP") c("C","A") else c("A","C")
    # Include chromosome, two IDs, GRCh38 position, A/B alleles and probabilities.
    fields <- c("1",id,id,as.character(i*100),alleles,
                format(as.vector(t(variants[[i]])), scientific=FALSE, trim=TRUE, digits=16))
    writeLines(paste(fields,collapse=" "),gen)
}
close(gen)

fit <- function(prob, design, outcome) {
    # Enumerate G=0,1,2 and marginalize the Bernoulli likelihood for each sample.
    objective <- function(par) {
        eta <- sapply(design, function(x) drop(x%*%par))
        sign <- 2*outcome-1
        p <- rowSums(prob * plogis(sign*eta))
        if (any(p<=0)) return(1e100)
        -sum(log(p))
    }
    score <- function(par) {
        eta <- sapply(design,function(x) drop(x%*%par))
        pin <- plogis((2*outcome-1)*eta)
        # The conditional genotype weights depend on phenotype and covariates.
        weights <- prob*pin/rowSums(prob*pin)
        -Reduce("+",lapply(seq_len(3),function(k) {
            drop(crossprod(design[[k]],weights[,k]*(outcome-plogis(eta[,k]))))
        }))
    }
    k <- ncol(design[[1]])
    starts <- list(rep(0,k),seq(-.50,.50,length.out=k),seq(.25,-.25,length.out=k))
    fits <- lapply(starts, function(start) optim(start,objective,score,method="BFGS",
                    control=list(maxit=800,reltol=1e-13)))
    if (any(sapply(fits,function(f) f$convergence!=0)) ||
        diff(range(sapply(fits,function(f) f$value)))>1e-7) stop("Starts disagreed")
    best <- fits[[which.min(sapply(fits,function(f) f$value))]]
    if (max(abs(score(best$par)))>5e-4) stop("Likelihood score did not converge")
    # Central differences of the analytic score supply the observed information.
    # An independent objective-only finite-difference Hessian checks its inverse.
    h <- optimHess(best$par, objective, score, control=list(ndeps=rep(2e-5,k)))
    h2 <- optimHess(best$par, objective, control=list(ndeps=rep(4e-4,k)))
    if (min(eigen(h,symmetric=TRUE,only.values=TRUE)$values)<=0) stop("Singular information")
    variance <- solve(h)
    if(max(abs(variance-solve(h2)))>5e-5) stop("Independent inverse Hessians disagree")
    list(beta=best$par,vcov=variance,ll=-best$value,score=max(abs(score(best$par))))
}

answers <- list()
for (id in names(variants)) {
    probs <- variants[[id]]
    use <- rowSums(probs)>0
    probs <- probs[use,,drop=FALSE]
    x <- cbind(1,age[use],female[use],carrier[use])
    cy <- y[use]; e <- carrier[use]
    null <- fit(probs,replicate(3,x,simplify=FALSE),cy)
    add <- fit(probs,lapply(g,function(v) cbind(x,rep(v,nrow(x)))),cy)
    full <- fit(probs,lapply(g,function(v) cbind(x,rep(v,nrow(x)),v*e)),cy)
    dos <- drop(probs%*%g)
    dosage <- glm(cy~age[use]+female[use]+e+dos+dos:e,family=binomial())
    if(!dosage$converged) stop("Dosage regression did not converge")
    lr <- function(big,small) 2*(big$ll-small$ll)
    answers[[id]] <- data.frame(id=id,n=sum(use),cases=sum(cy),controls=sum(1-cy),
      loglik_null=null$ll,loglik_additive=add$ll,loglik_full=full$ll,
      beta_add=add$beta[5],se_add=sqrt(add$vcov[5,5]),lrt_add=lr(add,null),
      p_add=pchisq(lr(add,null),1,lower.tail=FALSE),beta_g_ref=full$beta[5],
      se_g_ref=sqrt(full$vcov[5,5]),beta_gxe=full$beta[6],se_gxe=sqrt(full$vcov[6,6]),
      cov_g_gxe=full$vcov[5,6],lrt_interaction=lr(full,add),p_interaction=pchisq(lr(full,add),1,lower.tail=FALSE),
      lrt_joint=lr(full,null),p_joint=pchisq(lr(full,null),2,lower.tail=FALSE),
      dosage_beta_g_ref=coef(dosage)[5],dosage_beta_gxe=coef(dosage)[6],
      largest_abs_gradient=max(null$score,add$score,full$score))
}
stopifnot(identical(answers$GP_A$dosage_beta_gxe,answers$GP_B$dosage_beta_gxe),
          abs(answers$GP_A$beta_gxe-answers$GP_B$beta_gxe)>2e-5,
          abs(answers$GP_A$beta_gxe+answers$GP_A_FLIP$beta_gxe)<2e-5,
          abs(answers$CERTAIN$beta_gxe-answers$CERTAIN$dosage_beta_gxe)<2e-5)
options(digits=16)
write.table(do.call(rbind,answers),file.path(dest,"reference.tsv"),quote=FALSE,row.names=FALSE,sep="\t")
cat("Generated",n,"samples,",sum(!seq_len(n)%in%unavailable),"complete genotype rows;",R.version.string,"\n")
