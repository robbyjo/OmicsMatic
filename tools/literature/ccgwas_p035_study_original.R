#!/usr/bin/env Rscript
# Compare the original two-trait effect expression and Fst helper with published
# quantities that are already transformed to the 50/50 case-control scale.
args <- commandArgs(trailingOnly=TRUE)
stopifnot(length(args)==3L)
.libPaths(c(args[1], .libPaths()))
stopifnot(as.character(packageVersion("CCGWAS"))=="0.1.0")
source_body <- body(CCGWAS::CCGWAS)
scope <- new.env(parent=asNamespace("CCGWAS"))
for (node in as.list(source_body)[-1]) {
    if (is.call(node) && identical(node[[1]], quote(`<-`)) &&
        is.symbol(node[[2]]) && as.character(node[[2]]) %in% c("h2l_to_h2o","get_Fst")) {
        eval(node, scope)
    }
}
stopifnot(exists("get_Fst", scope, inherits=FALSE), exists("h2l_to_h2o", scope, inherits=FALSE))
# Use the exact RHS from the two-trait branch. The separate three-input branch
# includes A1B1_beta and is ineligible for the published two-input comparison.
find_effects <- function(node) {
    if (!is.call(node)) return(list())
    op <- as.character(node[[1]])[1]
    if (op=="<-") {
        rhs <- node[[3]]
        used <- all.names(rhs)
        if (all(c("weights","A1A0_beta","B1B0_beta") %in% used) &&
            !("A1B1_beta" %in% used) &&
            is.call(node[[2]]) && any(grepl('"_beta"', deparse(node[[2]]), fixed=TRUE))) return(list(rhs))
        return(list())
    }
    if (!op %in% c("{","if","for","while")) return(list())
    result <- list()
    for (child in as.list(node)[-1]) result <- c(result,find_effects(child))
    result
}
expr <- find_effects(source_body)
stopifnot(length(expr)==1L)
tables <- args[2]
out <- args[3]
stopifnot(!file.exists(out), dir.create(out))
lead <- read.delim(file.path(tables, "contrast-input.tsv"),check.names=FALSE)
values <- matrix(NA_real_,nrow(lead),2,dimnames=list(NULL,c("OLS_beta","Exact_beta")))
for (i in seq_len(nrow(lead))) {
    row <- lead[i,]
    scope$stats <- row
    scope$weights <- c(A1A0=row$OLS_weight_A,B1B0=row$OLS_weight_B)
    values[i,1] <- eval(expr[[1]],scope)
    scope$weights <- c(A1A0=1-row$K_A1A0,B1B0=-(1-row$K_B1B0))
    values[i,2] <- eval(expr[[1]],scope)
}
options(digits=17)
write.table(cbind(lead[c("pair","SNP")],values), file.path(out,"effects.tsv"),sep="\t",quote=FALSE,row.names=FALSE)
src <- read.delim(file.path(tables,"fst-input.tsv"))
src$Fst_at_m_10000 <- vapply(seq_len(nrow(src)),function(i) {
    r <- src[i,];scope$get_Fst(r$h2_a,r$k_a,r$h2_b,r$k_b,r$rg,10000,show_info=FALSE)$Fst_A1B1
},numeric(1))
write.table(src,file.path(out,"fst.tsv"),sep="\t",quote=FALSE,row.names=FALSE)
message("Original CCGWAS ",packageVersion("CCGWAS")," effect expression, ",nrow(lead)," rows. Original get_Fst, m=10000 sensitivity, ",nrow(src)," pairs.")
