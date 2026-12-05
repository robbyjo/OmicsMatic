# Controlled changes to the released data exercise input alternatives and no-result behavior.
a <- commandArgs(TRUE)
stopifnot(length(a)==2L, !file.exists(a[2L]), dir.create(a[2L]))
library(Matrix)
source(file.path(a[1L],"R/burdenTest.R"))
original <- file.path(a[1L],"inst/extdata")
gene <- "ENSG00000070831"
m <- readRDS(file.path(original,paste0(gene,"_isoTWAS.RDS")))
m <- m[m$Feature==m$Feature[1],,drop=FALSE]
g <- read.delim(gzfile(file.path(original,"tutorial_SCZ_2022.hm3_filter.sumstats.gz")),stringsAsFactors=FALSE)
g <- g[g$SNP %in% m$SNP,,drop=FALSE]
m <- m[m$SNP %in% g$SNP,,drop=FALSE]
v <- as.matrix(readRDS(file.path(original,paste0(gene,"_LDMatrix.RDS"))))[m$SNP,m$SNP,drop=FALSE]
idx <- match(g$SNP,m$SNP)
g$Chromosome <- m$Chromosome[idx]
g$Position <- m$Position[idx]
m$R2 <- unlist(m$R2)
put <- function(x,dest) {
    for (n in names(x)) if (is.double(x[[n]])) x[[n]] <- sprintf("%.17g",x[[n]])
    write.table(x,dest,sep="\t",row.names=FALSE,quote=FALSE,na="NA")
}
for (test in c("position-beta","duplicate","R2-equality","no-overlap")) {
    out <- file.path(a[2L],test)
    dir.create(out)
    model <- m[,c("Feature","SNP","Weight","R2","ALT","REF","Chromosome","Position")]
    trait <- g
    ld <- v
    bypos <- test=="position-beta"
    if (bypos) {
        # Exact, controlled beta/SE representation of the original Z.
        trait$SE <- 0.125
        trait$Beta <- trait$Z*trait$SE
        trait$Z <- trait$SNP <- model$SNP <- NULL
        dimnames(ld) <- rep(list(paste(m$Chromosome,m$Position,sep=":")),2)
    }
    if (test=="duplicate") trait <- rbind(trait,trait[1,,drop=FALSE])
    if (test=="R2-equality") model$R2 <- 0.01
    if (test=="no-overlap") trait$SNP <- paste0("unmatched_",trait$SNP)
    set.seed(1789)
    result <- burdenTest(model,ld,gene,trait,"Chromosome","Position","A1","A2",
                         Z=if (!bypos) "Z" else NULL,beta=if (bypos) "Beta" else NULL,
                         se=if (bypos) "SE" else NULL,alpha=1,nperms=37L,usePos=bypos)
    put(model,file.path(out,"model.tsv"))
    put(trait,file.path(out,"gwas.tsv"))
    put(data.frame(SNP=rownames(ld),as.data.frame(ld,check.names=FALSE),check.names=FALSE),file.path(out,"ld.tsv"))
    if (is.data.frame(result)) put(result,file.path(out,"original.tsv"))
    else writeLines(result,file.path(out,"original-message.txt"))
}
