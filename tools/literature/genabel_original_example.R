# SPDX-License-Identifier: GPL-3.0-or-later
# Run in a new output directory with R_LIBS_USER set to the archived test environment.
suppressPackageStartupMessages(library(GenABEL))
options(digits=17)
data(ge03d2ex.clean,package="GenABEL.data")
x <- ge03d2ex.clean
kin <- ibs(x,w="freq")
ph <- phdata(x)
df <- data.frame(id=as.character(ph$id),height=ph$height,age=ph$age,sex=ph$sex)
write_exact <- function(tab,path) {
    tab[] <- lapply(tab,function(v) {
        if (!is.numeric(v)) return(v)
        s <- sprintf("%.17g",v); s[is.na(v)] <- "NA"; s
    })
    write.table(tab,path,sep="\t",row.names=FALSE,quote=FALSE)
}
write_exact(df,"phenotypes.tsv")
write_exact(data.frame(id=rownames(kin),kin,check.names=FALSE),"source-ibs.tsv")
symmetric <- kin
symmetric[upper.tri(symmetric)] <- t(symmetric)[upper.tri(symmetric)]
write_exact(data.frame(id=rownames(kin),symmetric,check.names=FALSE),"kinship.tsv")
manual <- polygenic(height~sex+age,kinship.matrix=kin,data=x,quiet=TRUE)
saveRDS(manual,"manual-data-class.rds")
cat("GenABEL.data version",packageDescription("GenABEL.data")[["Version"]],"rows",nids(x),"markers",nsnps(x),"\n")
