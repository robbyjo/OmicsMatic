# SPDX-License-Identifier: GPL-3.0-or-later
args <- commandArgs(trailingOnly=TRUE)
opt <- setNames(as.list(args[seq(2,length(args),by=2)]),args[seq(1,length(args),by=2)])
get <- function(k, fallback=NULL) if (is.null(opt[[k]])) fallback else opt[[k]]
note <- function(x) cat(gsub("[\r\n\t]+"," ",x),"\n",sep="",file="upstream-warnings.txt",append=TRUE)
skip <- function(x) {writeLines(x,"source-error.txt");quit(status=3,save="no")}
required <- function(p) if (!requireNamespace(p,quietly=TRUE)) skip(paste("Cannot load",p,"from the selected R libraries"))
emit <- function(x,path) write.table(x,path,quote=FALSE,row.names=FALSE,sep="\t",na="NA")
tab <- function(k) {
    d <- read.delim(opt[[k]],colClasses="character",check.names=FALSE,na.strings=character(),
                    quote="",comment.char="",row.names=NULL,fill=FALSE)
    if (!nrow(d) || any(!nzchar(names(d))) || anyDuplicated(names(d))) stop("Empty table or invalid column names in --",k)
    d
}
ids <- function(d,k) {
    if (names(d)[1]!=k || any(!nzchar(d[[k]])) || anyDuplicated(d[[k]])) stop("Expected unique ",k," in first column")
    d[[k]]
}
numerics <- function(raw,lo=-Inf,hi=Inf,missing=FALSE) {
    x <- suppressWarnings(as.numeric(raw))
    ok <- is.finite(x) & x>=lo & x<=hi
    if (missing) ok <- ok | (raw %in% c("NA","NaN","",".","-9","-1"))
    if (!all(ok)) stop("Invalid or out-of-range numeric input")
    if (missing) x[raw %in% c("NA","NaN","",".","-9","-1")] <- NA_real_
    x
}
num_matrix <- function(d,lo=-Inf,hi=Inf,missing=FALSE) {
    x <- as.matrix(d)
    matrix(numerics(x,lo,hi,missing),nrow=nrow(x),dimnames=dimnames(x))
}
component_table <- function(result,gene,mask,annotation_names) {
    blocks <- list()
    for (kind in c("S","B","A")) for (beta in c("1_25","1_1")) {
        z <- result[[paste0("results_STAAR_",kind,"_",beta)]]
        if (!is.data.frame(z) || nrow(z)!=1L || ncol(z)!=length(annotation_names)+2L) stop("Incomplete original component table")
        value <- as.numeric(z[1,])
        if (any(!is.finite(value) | value<0 | value>1)) stop("Unreportable p-value in original component table")
        blocks[[length(blocks)+1L]] <- data.frame(gene,mask,test=c(S="SKAT",B="Burden",A="ACAT-V")[[kind]],
            beta_weight=sub("_",",",beta),annotation=c("",annotation_names,""),
            role=c("baseline",rep("annotation",length(annotation_names)),"combined"),source_label=names(z),pvalue=value)
    }
    do.call(rbind,blocks)
}
run <- function() {
    options(digits=17)
    required("STAAR");required("Matrix")
    version <- as.character(packageVersion("STAAR"))
    p154 <- identical(get("profile","standard"),"p154")
    release <- get("release",if (p154) "0.9.6" else NULL)
    if (!is.null(release) && version!=release) skip(paste("Requested STAAR",release,"but found",version))
    writeLines(c(paste("STAAR",version),paste("Matrix",packageVersion("Matrix")),R.version.string),"runtime-versions.txt")
    samples <- tab("samples"); sid <- ids(samples,"sample_id")
    geno <- tab("genotypes"); gid <- ids(geno,"sample_id")
    if (!setequal(sid,gid)) stop("Genotype and phenotype sample IDs differ")
    if (ncol(geno)<2) stop("At least one genotype variant is required")
    G <- num_matrix(geno[match(sid,gid),-1,drop=FALSE],0,2,TRUE)
    rownames(G) <- sid
    if (anyNA(G)) {
        if (p154) stop("P154 computes the raw EAC sum and requires called genotypes. Resolve missing calls or use the standard profile")
        note(paste(sum(is.na(G)),"missing genotype calls supplied to original matrix_flip for major-allele imputation. EAC reports observed dosage."))
    }
    membership <- tab("sets")
    if (!all(c("gene","mask","variant_id") %in% names(membership))) stop("Expected gene, mask, variant_id in --sets")
    membership <- membership[,c("gene","mask","variant_id")]
    if (any(!nzchar(as.matrix(membership))) || anyDuplicated(membership) ||
        any(!membership$variant_id %in% colnames(G))) stop("Duplicate, missing or unknown gene/mask/variant membership")
    ann <- NULL
    if (!is.null(opt$annotations)) {
        annotations <- tab("annotations"); aid <- ids(annotations,"variant_id")
        if (ncol(annotations)<2 || any(!membership$variant_id %in% aid)) stop("Missing PHRED annotation columns or variant keys")
        ann <- num_matrix(annotations[,-1,drop=FALSE],0,Inf)
        rownames(ann) <- aid
    }
    trait <- get("trait","phenotype")
    covs <- if (!is.null(opt$covariates)) trimws(strsplit(opt$covariates,",",fixed=TRUE)[[1]]) else character()
    terms <- c(trait,covs)
    if (anyDuplicated(terms) || any(!terms %in% names(samples)) || any(make.names(terms)!=terms) ||
        any(terms=="sample_id")) stop("Trait and covariates must be distinct syntactic metadata names")
    y <- numerics(samples[[trait]])
    samples[[trait]] <- y
    family <- get("family","auto")
    if (family=="auto") family <- if (length(unique(y))==2) "binomial" else "gaussian"
    if (length(unique(y))<2 || (family=="binomial" && !all(y %in% c(0,1)))) stop("Need a varying phenotype; binary outcomes must be coded 0/1")
    if (family=="binomial" && min(table(y))/length(y)<0.1)
        note("The binary outcome is imbalanced. This original STAAR GLM analysis does not apply a saddlepoint approximation; inspect case/control counts and calibration.")
    if (p154 && length(covs) && length(unique(samples[[covs[1]]]))==1) {
        note(paste("Dropped the leading constant covariate",covs[1],"as in the authors' null model."))
        covs <- covs[-1]
    }
    for (k in covs) {
        x <- samples[[k]]
        if (any(x %in% c("","NA","NaN"))) stop("Missing covariate ",k)
        x <- type.convert(x,as.is=TRUE)
        if (is.character(x)) x <- factor(x)
        if (is.numeric(x) && any(!is.finite(x))) stop("Nonfinite covariate ",k)
        samples[[k]] <- x
    }
    f <- reformulate(if (length(covs)) covs else "1",response=trait)
    design <- model.matrix(f,samples)
    if (qr(design)$rank<ncol(design) || ncol(design)>=nrow(design)) stop("Covariate design is rank deficient or saturated")
    if (is.null(opt$kinship)) {
        null <- STAAR::fit_null_glm(fixed=f,data=samples,family=family)
    } else {
        required("GMMAT")
        kin <- tab("kinship"); kid <- ids(kin,"sample_id")
        if (!setequal(kid,sid) || !setequal(names(kin)[-1],sid)) stop("Kinship row or column IDs differ from samples")
        K <- num_matrix(kin[match(sid,kid),sid,drop=FALSE]); dimnames(K) <- list(sid,sid)
        if (!isSymmetric(K,tol=1e-10) || any(diag(K)<=0)) stop("Kinship must be symmetric with positive diagonal")
        K <- Matrix::forceSymmetric(Matrix::Matrix(K,sparse=TRUE))
        model_family <- if (family=="gaussian") stats::gaussian() else stats::binomial()
        null <- STAAR::fit_null_glmmkin(fixed=f,data=samples,kins=K,id="sample_id",family=model_family)
    }
    if (isFALSE(null$converged)) stop("Original null model did not converge")
    dir.create("original")
    saveRDS(null,"original/null.rds")
    cutoff <- as.numeric(get("rare-maf",if (p154) "0.001" else "0.01"))
    minvar <- as.integer(get("min-variants","2"))
    writeLines(c(paste("STAAR",version),paste("profile",get("profile","standard")),paste("family",family),
                 paste("formula",deparse1(f)),paste("samples",length(sid)),paste("relatedness",!is.null(opt$kinship)),
                 paste("rare_maf_cutoff",cutoff),paste("rv_num_cutoff",minvar)),"model.txt")
    sets <- unique(membership[c("gene","mask")])
    sets$pval <- NA_real_; sets$EAC <- numeric(nrow(sets)); sets$ACAT_O <- NA_real_
    sets$num_variant <- NA_integer_;sets$cMAC <- NA_real_;sets$status <- "skipped";sets$reason <- ""
    objects <- setNames(vector("list",nrow(sets)),as.character(seq_len(nrow(sets))))
    components <- vector("list",nrow(sets)); variants <- vector("list",nrow(sets))
    indices <- split(seq_len(nrow(membership)),factor(paste(membership$gene,membership$mask,sep="\t"),
                                                      levels=paste(sets$gene,sets$mask,sep="\t")))
    for (i in seq_len(nrow(sets))) {
        gene <- sets$gene[i]; mask <- sets$mask[i]; v <- membership$variant_id[indices[[i]]]
        x <- G[,v,drop=FALSE]
        eac <- sum(x,na.rm=TRUE); sets$EAC[i] <- eac
        af <- colMeans(x,na.rm=TRUE)/2; maf <- pmin(af,1-af)
        eligible <- is.finite(maf) & maf>0 & maf<cutoff
        variants[[i]] <- data.frame(gene,mask,variant_id=v,observed_maf=as.numeric(maf),eligible=as.logical(eligible))
        capacity <- if (p154 && length(v)>10000) "P154 input set exceeds 10,000 variants" else if (p154 && eac<10) "P154 raw EAC is below 10" else if (any(!is.finite(maf))) "A variant has no called genotypes" else if (sum(eligible)<minvar) "Too few variants have 0 < MAF < cutoff" else ""
        if (nzchar(capacity)) {sets$reason[i] <- capacity;next}
        x[is.na(x)] <- -9
        a <- if (!is.null(ann)) as.data.frame(ann[v,,drop=FALSE],check.names=FALSE) else NULL
        attempt <- tryCatch({
            # v0.9.6 accepts a Matrix sparse input and converts it to the original dense computation.
            mat <- methods::as(Matrix::Matrix(x,sparse=TRUE),"generalMatrix")
            mat <- methods::as(mat,"CsparseMatrix")
            ans <- STAAR::STAAR(genotype=mat,obj_nullmodel=null,annotation_phred=a,rare_maf_cutoff=cutoff,rv_num_cutoff=minvar)
            if (length(ans$results_STAAR_O)!=1 || length(ans$results_ACAT_O)!=1 ||
                any(!is.finite(c(ans$results_STAAR_O,ans$results_ACAT_O))) ||
                !identical(as.logical(ans$RV_label),as.logical(eligible)) ||
                ans$num_variant!=sum(eligible)) stop("Source reported invalid results or a different rare-variant mask")
            list(fit=ans, table=component_table(ans,gene,mask,if (is.null(a)) character() else names(a)))
        },error=function(e) list(error=conditionMessage(e)))
        if (!is.null(attempt$error)) {
            sets$status[i] <- "failed";sets$reason[i] <- gsub("[\r\n\t]+"," ",attempt$error);next
        }
        fit <- attempt$fit;objects[[i]] <- fit;components[[i]] <- attempt$table
        sets$pval[i] <- fit$results_STAAR_O;sets$ACAT_O[i] <- fit$results_ACAT_O
        sets$num_variant[i] <- fit$num_variant;sets$cMAC[i] <- fit$cMAC;sets$status[i] <- "tested"
    }
    emit(sets,"set-tests.tsv")
    for (reason in unique(sets$reason[nzchar(sets$reason)])) note(paste(sum(sets$reason==reason),"gene/mask sets without a reported association:",reason,". Inspect set-tests.tsv or diagnostic-sets.tsv."))
    if (!any(sets$status=="tested")) {
        if (any(sets$status=="failed")) stop("Every attempted set failed in the original statistical model")
        skip("No gene/mask set is eligible for the requested EAC and rare-variant thresholds")
    }
    saveRDS(objects,"original/sets.rds")
    emit(do.call(rbind,components),"components.tsv")
    emit(do.call(rbind,variants),"eligible-variants.tsv")
}
tryCatch(withCallingHandlers(run(),warning=function(w) {note(paste("Original R warning:",conditionMessage(w)));invokeRestart("muffleWarning")}),
         error=function(e) {writeLines(conditionMessage(e),"source-error.txt");message(conditionMessage(e));quit(status=2,save="no")})
