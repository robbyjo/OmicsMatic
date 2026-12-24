# SPDX-License-Identifier: GPL-3.0-or-later
# Independent inverse-variance and DerSimonian-Laird calculations in base R.
args <- commandArgs(trailingOnly=TRUE)
if (length(args) != 3) stop("Usage: Rscript compare.R JAVA JAR NEW_OUTPUT")
java <- args[1]
jar <- normalizePath(args[2], mustWork=TRUE)
stopifnot(!file.exists(args[3]), dir.create(args[3]))
setwd(args[3])
options(digits=17, scipen=80)
set.seed(2741)
make <- function(k) {
    n <- 2L + k %% 7L
    i <- seq_len(n)
    flip <- i %% 3L == 0L
    data.frame(trait="example", stratum=if (k <= 42L) "east" else "west",
        marker=sprintf("v%03d",k), cohort=paste0("panel",i),
        ea=ifelse(flip,"G","A"), nea=ifelse(flip,"A","G"),
        beta=rnorm(n,0.05,if (k %% 2L) 0.4 else 0.04),
        se=runif(n,.08,.28), ldsc_intercept=c(.85,1,1.21,1.44)[1L + i %% 4L],
        maf=c(.0008,.001,.02)[1L + k %% 3L], lead_q=c(NA,.0001,.0002)[1L + k %% 3L],
        imputation_quality=ifelse(i==2L & k %% 4L == 0L,.3,.95),
        mac=ifelse(i==1L & k %% 5L == 0L,9,10))
}
data <- do.call(rbind,lapply(1:84,make))
write.table(data,"cohort.tsv",quote=FALSE,sep="\t",row.names=FALSE)
by_marker <- split(data,data$marker)
run <- function(model) {
    flags <- if (model=="both") c("--ldsc","true") else c("--study-qc","true")
    code <- system2(java,c("-jar",shQuote(jar),"gwama-native","--model",model,"--scale","log-or",
        "--input","cohort.tsv","--sorted","true",flags,"--out",model),
        stdout=paste0(model,".stdout"),stderr=paste0(model,".stderr"))
    stopifnot(code==0)
    read <- function(file) read.delim(file.path(model,paste0(file,".tsv")),stringsAsFactors=FALSE)
    results <- read("results")
    choices <- read("decisions")
    audit <- read("contributions")
    stopifnot(nrow(choices)==length(by_marker), nrow(audit)==nrow(data))
    errors <- numeric()
    p.diff <- 0
    comparisons <- rows <- dropped <- 0L
    for (group in by_marker) {
        v <- group$marker[1]
        rows.at <- results[results$marker==v,]
        d <- choices[choices$marker==v,]
        a <- audit[audit$marker==v,]
        keep <- if (model=="both") rep(TRUE,nrow(group)) else group$imputation_quality>.3 & group$mac>=10
        dropped <- dropped + sum(!keep)
        stopifnot(nrow(d)==1L, d$studies==sum(keep), all(a$cohort==group$cohort))
        include <- model=="both" || sum(keep) >= if (group$maf[1] >= .001) 2L else 4L
        extra <- model!="both" && include && !is.na(group$lead_q[1]) && group$lead_q[1] < .05/261
        stopifnot(as.logical(d$retained)==include,as.logical(d$sensitivity)==extra)
        if (!include) {
            stopifnot(nrow(rows.at)==0L)
            next
        }
        fit <- group[keep,]
        b <- ifelse(fit$ea==fit$ea[1],fit$beta,-fit$beta)
        s <- fit$se * sqrt(pmax(1,fit$ldsc_intercept))
        w <- 1/s^2
        m <- weighted.mean(b,w)
        q <- sum(w*(b-m)^2)
        df <- length(b)-1L
        tau <- max(0,(q-df)/(sum(w)-sum(w^2)/sum(w)))
        models <- if (model=="both" || extra) c("fixed","random") else "fixed"
        stopifnot(identical(rows.at$model,models))
        for (type in models) {
            r <- rows.at[rows.at$model==type,]
            t2 <- if (type=="random") tau else 0
            weights <- 1/(s^2+t2)
            beta <- weighted.mean(b,weights)
            se <- 1/sqrt(sum(weights))
            z <- beta/se
            expected <- c(studies=length(b),beta=beta,se=se,lower95_beta=beta-1.96*se,
                upper95_beta=beta+1.96*se,z=z,q=q,q_p=pchisq(q,df,lower.tail=FALSE),
                i2=if (q<=df) 0 else 1-df/q,tau2=t2,or=exp(beta),
                lower95_or=exp(beta-1.96*se),upper95_or=exp(beta+1.96*se),normal_p=2*pnorm(-abs(z)),
                normal_neg_log10_p=-(log(2)+pnorm(-abs(z),log.p=TRUE))/log(10),
                chi2_neg_log10_q_p=-pchisq(q,df,lower.tail=FALSE,log.p=TRUE)/log(10))
            stopifnot(r$ea==fit$ea[1],r$nea==fit$nea[1])
            e <- abs(as.numeric(r[1,names(expected)])-expected)
            errors <- if (length(errors)) pmax(errors,e) else e
            comparisons <- comparisons + length(expected)
            rows <- rows+1L
            # Record the difference from the exact normal tail. The original GWAMA
            # polynomial is checked against saved C++ calculations separately.
            p.diff <- max(p.diff,abs(r$p-2*pnorm(-abs(z))))
        }
    }
    stopifnot(rows==nrow(results), max(errors)<1e-10)
    data.frame(model=model,groups=length(by_marker),inputs=nrow(data),excluded_rows=dropped,
        excluded_groups=sum(!as.logical(choices$retained)),fits=rows,random=sum(results$model=="random"),
        numeric_comparisons=comparisons,max_abs=max(errors),max_abs_p_vs_normal=p.diff)
}
summary <- rbind(run("both"),run("p074"))
write.table(summary,"checked.tsv",sep="\t",quote=FALSE,row.names=FALSE)
print(summary)
