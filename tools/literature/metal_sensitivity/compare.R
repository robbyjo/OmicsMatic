# SPDX-License-Identifier: GPL-3.0-or-later
# Independent fixed-effect and signed weighted-Z calculations after cohort removal.
args <- commandArgs(TRUE)
setwd(args[1])
options(digits=17)
cohorts <- read.delim("cohorts.tsv", colClasses="character")
scheme <- args[2]
stopifnot(scheme %in% c("stderr","samplesize"))
output <- list()
for (trait in unique(cohorts$analysis)) {
    roster <- cohorts[cohorts$analysis==trait,]
    raw <- do.call(rbind, lapply(seq_len(nrow(roster)), function(i) {
        input <- read.delim(roster$file[i],colClasses="character")
        input$cohort <- roster$cohort[i]
        input$lambda <- max(1,as.numeric(roster$gc[i]))
        input
    }))
    for (omitted in c("",roster$cohort)) {
        label <- if (omitted=="") "full" else paste0("without-",omitted)
        kept <- raw[raw$cohort!=omitted,]
        for (marker in unique(kept$MARKER)) {
            x <- kept[kept$MARKER==marker,]
            # All test rows count A or its alternative C on the forward strand.
            orientation <- ifelse(x$ALLELE1=="A",1,-1)
            f <- as.numeric(x$FREQ)
            f <- ifelse(orientation==1,f,1-f)
            if (scheme=="stderr") {
                w <- 1/(as.numeric(x$STDERR)^2*x$lambda)
                b <- orientation*as.numeric(x$EFFECT)
                se <- sqrt(1/sum(w))
            } else {
                w <- as.numeric(x$N)
                u <- ifelse(x$EFFECT=="+",1,-1)
                b <- orientation*u*qnorm(as.numeric(x$PVALUE)/2,lower.tail=FALSE)/sqrt(x$lambda*w)
                se <- NA_real_
            }
            mean <- weighted.mean(b,w)
            q <- sum(w*(b-mean)^2)
            df <- nrow(x)-1
            i2 <- if (df>0 && q>df) 100*(1-df/q) else 0
            z <- sum(w*b)/sqrt(sum(w))
            lp <- (log(2)+pnorm(-abs(z),log.p=TRUE))/log(10)
            effect <- if (scheme=="stderr") mean else NA_real_
            output[[length(output)+1L]] <- data.frame(analysis=trait,panel=label,MarkerName=marker,
                Effect=effect,StdErr=se,Freq1=weighted.mean(f,w),Zscore=z,log10P=lp,
                HetChiSq=q,HetDf=df,HetISq=i2,DeclaredN=sum(as.numeric(x$N)))
        }
    }
}
write.table(do.call(rbind,output), "reference.tsv", sep="\t", quote=FALSE, row.names=FALSE)
