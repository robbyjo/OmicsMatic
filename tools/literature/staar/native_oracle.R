# Direct STAAR 0.9.6 comparison for measured public GEUVADIS gene expression and matched genotypes.
# Rscript native_oracle.R PACKAGE_LIBRARY INPUT_DIR NEW_OUTPUT_DIR
args <- commandArgs(TRUE)
stopifnot(length(args)==3L, !dir.exists(args[3]))
.libPaths(c(args[1],.libPaths()))
stopifnot(as.character(packageVersion("STAAR"))=="0.9.6")
suppressPackageStartupMessages(library(STAAR))
dir.create(args[3],recursive=TRUE)
options(digits=17)
read <- function(name) read.delim(file.path(args[2],paste0(name,".tsv")),check.names=FALSE)
write <- function(x,path) write.table(x,path,quote=FALSE,row.names=FALSE,sep="\t",na="NA")
g <- read("genotypes")
s <- read("samples")
a <- read("annotations")
sets <- read("sets")
stopifnot(identical(g$sample_id,s$sample_id),!anyDuplicated(a$variant_id))
components <- c("results_STAAR_S_1_25","results_STAAR_S_1_1","results_STAAR_B_1_25","results_STAAR_B_1_1","results_STAAR_A_1_25","results_STAAR_A_1_1")
cases <- list()
for (family in c("gaussian","binomial","mixed")) {
    phenotype <- if (family=="binomial") "detected" else "expression"
    fit <- fit_null_glm(reformulate("log_library",phenotype),s,if(family=="binomial") binomial() else gaussian())
    X <- model.matrix(fit)
    var <- summary(fit)$dispersion
    resid <- as.numeric(fit$y-fit$fitted.values)
    wx <- X * sqrt(fit$weights)
    proj <- diag(fit$weights) - (X*fit$weights) %*% solve(crossprod(wx),t(X*fit$weights))
    original <- fit
    if (family=="mixed") {
        # Exact supplied projection for the known independent Gaussian covariance; exercises
        # the original dense SMMAT path without claiming an estimated donor kinship matrix.
        original <- list(relatedness=TRUE,sparse_kins=FALSE,P=proj/var,scaled.residuals=resid/var)
    }
    for (mask in unique(sets$mask)) for(cutoff in c(.05,.12)) for(useAnno in c(FALSE,TRUE)) {
        ids <- as.character(sets$variant_id[sets$mask==mask]); raw <- as.matrix(g[,ids,drop=FALSE])
        flipped <- STAAR:::matrix_flip(raw)
        G <- as.matrix(flipped$Geno)
        maf <- as.numeric(flipped$MAF)
        annot <- a[match(ids,a$variant_id),setdiff(names(a),"variant_id"),drop=FALSE]
        score <- as.numeric(crossprod(G,resid))
        v <- crossprod(G,proj%*%G)*var
        if (family=="mixed") {
            score <- as.numeric(crossprod(G,original$scaled.residuals))
            v <- crossprod(G,original$P%*%G)
        }
        opts <- list(genotype=methods::as(raw,"dgCMatrix"),obj_nullmodel=original,rare_maf_cutoff=cutoff)
        if (useAnno) opts$annotation_phred <- annot
        res <- do.call(STAAR::STAAR,opts)
        case <- paste(family,mask,cutoff,if(useAnno)"annotation" else "baseline",sep="-")
        dir <- file.path(args[3],case);dir.create(dir)
        scores <- data.frame(variant_id=ids,score=score,maf=maf,mac=round(maf*2*nrow(G)),check.names=FALSE)
        if (useAnno) scores <- cbind(scores,annot)
        write(scores,file.path(dir,"scores.tsv"))
        colnames(v)<-ids
        write(cbind(data.frame(variant_id=ids),as.data.frame(v,check.names=FALSE)),file.path(dir,"covariance.tsv"))
        vals <- do.call(rbind,lapply(seq_along(components),function(b){
            z <- as.numeric(res[[components[b]]])
            ans <- data.frame(block=b,index=seq_along(z),p=z)
            ans
        }))
        write(vals,file.path(dir,"expected-components.tsv"))
        write(data.frame(STAAR_O=res$results_STAAR_O,ACAT_O=res$results_ACAT_O),file.path(dir,"expected-omnibus.tsv"))
        write(data.frame(variant_id=ids,eligible=as.logical(res$RV_label)),file.path(dir,"expected-eligibility.tsv"))
        cases[[length(cases)+1]] <- data.frame(case=case,model=family,df=nrow(X)-ncol(X),mask=mask,
            gene=unique(sets$gene[sets$mask==mask]),cutoff=cutoff,annotations=as.integer(useAnno),eligible=res$num_variant,
            mac_gt10=sum(as.logical(res$RV_label) & scores$mac>10))
    }
}
write(do.call(rbind,cases),file.path(args[3],"cases.tsv"))
