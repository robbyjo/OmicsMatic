args <- commandArgs(trailingOnly=TRUE)
fractions <- read.csv(args[1],check.names=FALSE)
meta <- read.delim(args[2],check.names=FALSE)
contrasts <- read.delim(args[3],check.names=FALSE)
set.seed(1)
group <- meta$group[match(fractions$Mixture,meta$mixture)]
stopifnot(!anyNA(group))
cells <- setdiff(names(fractions),c("Mixture","P-value","Correlation","RMSE"))
compare <- list()
omnibus <- list()
options(digits=17)
for(i in seq_along(cells)){
    ct <- cells[i]
    x <- fractions[[ct]]
    keep <- is.finite(x) & fractions[["P-value"]]<0.05
    x <- x[keep]
    g <- group[keep]
    for(k in seq_len(nrow(contrasts))){
        c <- contrasts[k,]
        a <- x[g==c$first]
        b <- x[g==c$second]
        ex <- length(a)<50 && length(b)<50 && !anyDuplicated(c(a,b))
        test <- suppressWarnings(wilcox.test(a,b,alternative=c$alternative,exact=ex,correct=TRUE))
        compare[[length(compare)+1L]] <- data.frame(cell_type=ct,c,W=unname(test$statistic),p_value=test$p.value)
    }
    tested <- kruskal.test(x,g)
    omnibus[[i]] <- data.frame(cell_type=ct,chi_squared=unname(tested$statistic),df=unname(tested$parameter),p_value=tested$p.value)
}
d <- do.call(rbind,compare)
strata <- if(args[4]=="cell-type") d$cell_type else interaction(d$first,d$second,d$alternative,drop=TRUE)
d$q_bh <- ave(d$p_value,strata,FUN=function(p)p.adjust(p,method="BH"))
write.table(d,file.path(args[5],"contrasts.tsv"),sep="\t",row.names=FALSE,quote=FALSE,na="NA")
write.table(do.call(rbind,omnibus),file.path(args[5],"omnibus.tsv"),sep="\t",row.names=FALSE,quote=FALSE,na="NA")
