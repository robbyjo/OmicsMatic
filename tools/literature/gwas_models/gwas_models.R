# Compare the packaged Java CLI with the original R implementations.
args <- commandArgs(TRUE)
stopifnot(length(args)==3)
java <- normalizePath(args[1],mustWork=TRUE)
jar <- normalizePath(args[2],mustWork=TRUE)
stopifnot(dir.create(args[3],recursive=TRUE))
setwd(args[3])
packages <- c("bigsnpr","bigsparser","genpwr","winnerscurse")
versions <- setNames(lapply(packages,function(p)as.character(packageVersion(p))),packages)
stopifnot(versions$bigsnpr=="1.12.21", versions$genpwr=="1.0.4", versions$winnerscurse=="0.1.1")
options(digits=17)
tsv <- function(x,name) write.table(x,name,sep="\t",col.names=TRUE,row.names=FALSE,quote=FALSE)
run <- function(name,op,input,...,expected=0) {
    status <- system2(java,shQuote(c("-jar",jar,"study-stats",op,"--input",input,"--out",name,
                                    ...,"--no-config","--no-log")),stdout=paste0(name,".log"),stderr=paste0(name,".log"))
    result <- file.path(name,"results.tsv")
    if (status!=expected || file.exists(result)!=(expected==0))
        stop(paste(name,status,paste(readLines(paste0(name,".log")),collapse="\n")))
    if (expected==0) return(read.delim(result,check.names=FALSE))
    stopifnot(any(grepl(if(expected==3) "SKIP3" else "FAIL2", readLines(file.path(name,"WARNINGS.md")))))
}
set.seed(763)
m <- 60
ids <- sprintf("v%03d",seq_len(m))
# Alternating directions, many zeros, different effective sample sizes.
ld <- outer(seq_len(m),seq_len(m),function(x,y) (-0.47)^abs(x-y)*(ceiling(x/10)==ceiling(y/10)))
stat <- data.frame(variant=ids,beta=rnorm(m,0,0.017),beta_se=runif(m,0.005,0.021),
                   n_eff=sample(c(6500,12500,58000),m,replace=TRUE))
tsv(stat,"gwas.tsv")
pairs <- which(lower.tri(ld,diag=TRUE)&ld!=0,arr.ind=TRUE)
tsv(data.frame(variant1=ids[pairs[,1]],variant2=ids[pairs[,2]],r=ld[pairs]),"ld.tsv")
weights <- run("scores","lassosum2","gwas.tsv","--ld","ld.tsv")
grid <- read.delim("scores/grid.tsv")
sfbm <- bigsparser::as_SFBM(Matrix::Matrix(ld,sparse=TRUE),backingfile=file.path(getwd(),"corr"))
ref <- bigsnpr::snp_lassosum2(sfbm,stat[c("beta","beta_se","n_eff")],ncores=1)
g <- attr(ref,"grid_param")
stopifnot(nrow(grid)==120,nrow(weights)==length(ref),all(weights$variant==rep(ids,nrow(grid))),
          all(weights$model==rep(seq_len(nrow(grid)),each=m)),identical(is.na(weights$weight),is.na(as.vector(ref))),
          identical(grid$num_iter,as.integer(g$num_iter)),max(abs(g$lambda-grid$lambda))<1e-12,
          max(abs(g$delta-grid$delta))<1e-12,all(grid$sparsity==g$sparsity,na.rm=TRUE))
err <- max(abs(weights$weight-as.vector(ref)),na.rm=TRUE)
print(c(lasso_error=err))
stopifnot(err<1e-12)
ldCheck <- list(weights=length(ref),models=nrow(grid),status=as.list(table(grid$status)),max_abs_error=err)

bootstrap <- data.frame(variant=sprintf("rs%04d",1:1500),beta=rnorm(1500,0,0.12),se=runif(1500,0.02,0.08))
tsv(bootstrap,"discovery.tsv")
x <- read.delim("discovery.tsv")
names(x)[1] <- "rsid"
rscript <- file.path(R.home("bin"),if (.Platform$OS.type=="windows") "Rscript.exe" else "Rscript")
checks <- lapply(c(1998,963),function(seed) {
    adj <- run(paste0("bootstrap",seed),"winnerscurse","discovery.tsv","--seed",seed,"--rscript",rscript)
    direct <- winnerscurse::BR_ss(x,seed_opt=TRUE,seed=seed)
    e <- max(abs(direct$beta_BR_ss-adj$corrected_beta))
    stopifnot(identical(adj$variant,direct$rsid),e<1e-12)
    list(rows=nrow(adj),seed=seed,max_abs_error=e)
})
run("missing","winnerscurse","discovery.tsv","--rscript",file.path(getwd(),"absent"),expected=3)
print(checks)

one <- function(kind,n,maf,effect,alpha,par) {
    direct <- if (kind=="linear")
        genpwr::power.calc.linear(N=n,MAF=maf,ES=effect,Alpha=alpha,sd_y=par) else
        genpwr::power.calc(N=n,MAF=maf,OR=effect,Alpha=alpha,Case.Rate=par)
    stopifnot(nrow(direct)==12)
    data.frame(family=kind,n=n,maf=maf,effect=effect,alpha=alpha,
               true_model=tolower(direct$True.Model),test_model=tolower(direct$Test.Model),
               sd_y=if(kind=="linear")par else NA_real_,
               case_rate=if(kind=="logistic")par else NA_real_,
               reference=direct[[ncol(direct)]])
}
tests <- do.call(rbind,lapply(c("linear","logistic"),function(k) do.call(rbind,lapply(c(0.03,0.25,0.44),function(m)
    do.call(rbind,lapply(c(0.05,0.001,5e-8),function(alpha)
        rbind(one(k,1000,m,if (k=="linear")0.15 else 1.55,alpha,if(k=="linear")1.1 else 0.22),
              one(k,8200,m,if (k=="linear")-0.06 else 0.70,alpha,if(k=="linear")0.8 else 0.4))))))))
tests$id <- paste0("x",seq_len(nrow(tests)))
tsv(subset(tests,select=-reference),"power.tsv")
estimate <- run("power","genpwr","power.tsv")
stopifnot(identical(estimate$id,tests$id))
dif <- abs(estimate$power-tests$reference)
tests$actual <- estimate$power
tests$diff <- dif
tsv(tests,"diagnostics.tsv")
summary <- aggregate(diff ~ family + true_model + test_model,tests,max)
print(summary)
# Separate the expected likelihood calculation from accuracy of the optimizer in genpwr.
# Fit grouped expected counts with R's standard IRLS, with a fresh response at each intercept.
checkLogistic <- function(data) {
    m <- data$maf
    p <- dbinom(0:2,size=2,prob=m)
    x <- list(dominant=c(0,1,1),recessive=c(0,0,1),additive=0:2,"2df"=factor(0:2))
    rate <- data$case_rate
    shift <- x[[data$true_model]]*log(data$effect)
    a <- uniroot(function(a)sum(p*plogis(a+shift))-rate,c(-50,50),tol=1e-14)$root
    y <- plogis(a+shift)
    z <- x[[data$test_model]]
    fit <- glm(y~z,family=quasibinomial(),weights=p*data$n,
               control=glm.control(epsilon=1e-10,maxit=100))
    stopifnot(fit$converged)
    pchisq(qchisq(data$alpha,fit$rank-1,lower.tail=FALSE),df=fit$rank-1,
           ncp=max(0,fit$null.deviance-fit$deviance),lower.tail=FALSE)
}
ix <- which(tests$family=="logistic")
irls <- vapply(ix,function(i)checkLogistic(tests[i,]),numeric(1))
errors <- abs(estimate$power[ix]-irls)
print(c(max_irls=max(errors),n_larger=sum(dif>1e-6)))
# Keep direct disagreements visible. Test all logistic scenarios independently as well.
add <- tests$family=="logistic" & tests$test_model=="additive"
stopifnot(all(is.finite(dif)), max(dif[!add])<1e-6, max(errors)<1e-7)
detail <- tests[dif>1e-6,]
stopifnot(nrow(detail)==10, max(dif)<8.18e-4)
tsv(detail,"genpwr-discrepancies.tsv")
result <- list(R=R.version.string,versions=versions,lassosum2=ldCheck,bootstrap=checks,
               power=list(rows=nrow(tests),max_abs_error=max(dif),comparisons=summary,discrepancies=detail,logistic_glm_checked=length(ix),max_abs_error_against_glm=max(errors)))
jsonlite::write_json(result,"comparison.json",pretty=TRUE,auto_unbox=TRUE,digits=17)
