# Descriptive numerical check of single-signal P values using the printed beta and SE.
# Input from study_compare.py via --single-export. Write one row per source and cohort.
args <- commandArgs(trailingOnly=TRUE)
stopifnot(length(args)==2, !file.exists(args[2]))
tab <- read.delim(args[1],colClasses=c("character","numeric","numeric","numeric","numeric","numeric"))
inferred <- c("1"=275L,"2"=682L,"1,2"=957L)
result <- list()
for(studies in names(inferred)){
    x <- tab[tab$studies==studies,]
    for(source in c("joint","marginal")){
        d <- inferred[[studies]] - as.integer(source=="marginal")
        obs <- x[[source]]
        valid <- is.finite(obs) & obs>0 & is.finite(x$beta) & x$se>0
        b <- x$beta[valid];se <- x$se[valid];o <- log(obs[valid])
        # A tolerance of 0.001 on the natural-log scale accommodates rounded beta and SE inputs.
        logp <- function(df) log(2)+pt(-abs(b/se),df=df,log.p=TRUE)
        diag <- abs(logp(d)-o)
        result[[length(result)+1]] <- data.frame(studies=studies,source=source,empirical_df=d,finite_positive=length(o),
            within_logp_0.001=sum(diag<.001),maximum_absolute_logp_error=max(diag),
            median_absolute_logp_error=median(diag),closer_than_adjacent_df=sum(diag<abs(logp(d-1)-o) & diag<abs(logp(d+1)-o)))
    }
}
write.table(do.call(rbind,result),args[2],sep="\t",quote=FALSE,row.names=FALSE)
