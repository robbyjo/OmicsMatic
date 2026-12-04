# SPDX-License-Identifier: GPL-3.0-or-later
args <- commandArgs(TRUE)
o <- setNames(as.list(args[seq(2,length(args),2)]), args[seq(1,length(args),2)])
opt <- function(key, default=NULL) if (is.null(o[[key]])) default else o[[key]]
if (!is.null(o[["r-library"]])) .libPaths(c(o[["r-library"]], .libPaths()))
error.file <- file.path(o$workspace, "error.txt")
notice.file <- file.path(o$workspace, "warnings.txt")
notice <- function(message) {
    existing <- if (file.exists(notice.file)) readLines(notice.file, warn=FALSE) else character()
    if (!message %in% existing) cat(message, "\n", file=notice.file, append=TRUE, sep="")
}
requirement <- function() {
    for (pkg in c("MetaSTAAR","STAAR","GMMAT","Matrix","SeqArray")) {
        if (!requireNamespace(pkg, quietly=TRUE)) stop("Install required R package ", pkg, " and supply --r-library")
    }
    for (pkg in names(editions)) if (as.character(packageVersion(pkg)) != editions[[pkg]])
        stop("Install ", pkg, " ", editions[[pkg]], " in the selected R library")
}
editions <- c(MetaSTAAR="0.9.6.3", STAAR="0.9.7", GMMAT="1.4.2")
tryCatch(requirement(), error=function(e) {writeLines(conditionMessage(e), error.file); quit(status=3)})
suppressPackageStartupMessages(library(Matrix))
write.table.file <- function(x, path, append=FALSE) {
    write.table(x, path, quote=FALSE, sep="\t", row.names=FALSE, col.names=!append, append=append, na="NA")
}
table.in <- function(path) {
    x <- read.delim(path, colClasses="character", check.names=FALSE, stringsAsFactors=FALSE, na.strings=character())
    if (anyDuplicated(names(x)) || any(!nzchar(names(x)))) stop("Duplicate or empty column in ", basename(path))
    x
}
number <- function(x, name, low, high, integral=FALSE) {
    value <- suppressWarnings(as.numeric(x))
    if (!length(value) || any(!is.finite(value) | value < low | value > high) ||
        (integral && any(value != floor(value)))) stop("Invalid ", name)
    value
}
label <- function(x) {
    if (!grepl("^[A-Za-z0-9][A-Za-z0-9_.-]*$",x)) stop("Invalid study, trait or build label: ",x)
    x
}
key <- function(x) do.call(paste,c(unname(as.list(x[c("chr","pos","ref","alt")])),sep=":"))
prepare.model <- function(f, samples) {
    if (!all(c("sample","phenotype") %in% names(samples)) || anyDuplicated(samples$sample) ||
        any(!nzchar(samples$sample))) stop("Samples require unique sample IDs and a phenotype column")
    seq.ids <- as.character(SeqArray::seqGetData(f,"sample.id"))
    if (anyDuplicated(seq.ids) || any(!samples$sample %in% seq.ids)) stop("Sample IDs do not match the GDS")
    samples <- samples[match(seq.ids[seq.ids %in% samples$sample],samples$sample),,drop=FALSE]
    covars <- if (is.null(o$covariates)) character() else strsplit(o$covariates,",",fixed=TRUE)[[1]]
    if (anyDuplicated(covars) || any(!covars %in% names(samples)) || any(covars %in% c("sample","phenotype")) ||
        any(!grepl("^[A-Za-z][A-Za-z0-9_.]*$",covars))) stop("Check the requested covariate column names")
    for (nm in covars) {
        field <- samples[[nm]]
        if (any(field %in% c("","NA","NaN","Inf","-Inf"))) stop("Missing or nonfinite covariate ", nm)
        samples[[nm]] <- type.convert(field,as.is=FALSE)
    }
    samples$phenotype <- number(samples$phenotype,"phenotype",-Inf,Inf)
    family <- switch(o$family, gaussian=gaussian(), binomial=binomial(), stop("Use gaussian or binomial"))
    if (length(unique(samples$phenotype))<2 || (o$family=="binomial" && any(!samples$phenotype %in% 0:1)))
        stop("The phenotype must vary; binary phenotypes require both 0 and 1")
    if (o$family=="binomial")
        notice("Review the case count and case-control imbalance. MetaSTAAR does not apply the Meta-SAIGE saddlepoint adjustments.")
    form <- if (length(covars)) reformulate(covars,"phenotype") else phenotype ~ 1
    x <- model.matrix(form,samples)
    if (qr(x)$rank != ncol(x) || nrow(x)<=ncol(x)) stop("Design is rank deficient or lacks residual degrees of freedom")
    if (is.null(o$kinship)) {
        model <- STAAR::fit_null_glm(form,samples,family=family)
        if (!model$converged) stop("The null GLM did not converge")
    } else {
        ids <- readLines(o[["kinship-ids"]],warn=FALSE)
        mat <- Matrix::readMM(o$kinship)
        if (anyDuplicated(ids) || any(!nzchar(ids)) || !setequal(ids,samples$sample) ||
            !identical(dim(mat),c(length(ids),length(ids))) || !isSymmetric(mat) || any(!is.finite(mat@x)))
            stop("Supply a finite symmetric sparse GRM and its unique matching sample IDs")
        dimnames(mat) <- list(ids,ids)
        mat <- as(mat[samples$sample,samples$sample,drop=FALSE],"CsparseMatrix")
        model <- STAAR::fit_null_glmmkin(form,samples,kins=mat,id="sample",family=family)
        if (isFALSE(model$converged) || !isTRUE(model$sparse_kins)) stop("A converged sparse-relatedness null model is required")
    }
    list(model=model,ids=samples$sample,terms=ncol(x))
}
worker <- function() {
    study <- label(o$study); trait <- label(o$trait); build <- label(o$build)
    chr <- number(o$chr,"autosome",1,22,TRUE)
    start <- number(o$start,"region start",1,.Machine$integer.max,TRUE)
    end <- number(o$end,"region end",start,.Machine$integer.max,TRUE)
    size <- number(opt("segment-size",500000),"segment size",1,.Machine$integer.max,TRUE)
    cutoff <- number(opt("cov-maf",0.05),"cohort MAF cutoff",.Machine$double.xmin,0.5)
    digits <- number(opt("digits",3),"covariance significant digits",1,16,TRUE)
    qc <- match.arg(opt("qc","pass"),c("pass","all"))
    missing <- match.arg(opt("missing","error"),c("error","major"))
    gds <- SeqArray::seqOpen(o$gds)
    on.exit(SeqArray::seqClose(gds))
    if (SeqArray::seqSummary(gds,"genotype",verbose=FALSE)$dim[1]!=2) stop("Supply diploid genotypes")
    fitted <- prepare.model(gds,table.in(o$samples))
    SeqArray::seqSetFilterChrom(gds,include=as.character(chr),verbose=FALSE)
    pos <- SeqArray::seqGetData(gds,"position")
    vid <- SeqArray::seqGetData(gds,"variant.id")
    selected <- pos>=start & pos<=end
    if (!any(selected)) stop("No variants in the selected chromosome interval. Check chromosome naming and build.")
    pos <- pos[selected]; vid <- vid[selected]
    if (is.unsorted(pos)) stop("Sort the GDS by genomic position before running the worker")
    segments <- seq(floor((start-1)/size)+1, floor((end-1)/size)+1)
    score.path <- file.path(o$out,"scores.tsv")
    num <- 0L; imputed <- 0; excluded <- 0
    prefix <- paste(trait,study,paste0("chr",chr),sep=".")
    for (seg in segments) {
        mid <- seg*size
        slice <- pos>(seg-1)*size & pos<=(seg+1)*size
        left <- pos[slice]<=mid
        summary.stat <- NULL
        cov.block <- Matrix(0,0,0,sparse=TRUE)
        if (any(slice)) {
            SeqArray::seqSetFilter(gds,sample.id=fitted$ids,variant.id=vid[slice],verbose=FALSE)
            if (!identical(as.character(SeqArray::seqGetData(gds,"sample.id")), fitted$ids)) stop("GDS sample order changed")
            alleles <- strsplit(SeqArray::seqGetData(gds,"allele"),",",fixed=TRUE)
            if (any(lengths(alleles)!=2L)) stop("Split multiallelic records into biallelic variants before analysis")
            info <- data.frame(chr=chr,pos=pos[slice],ref=vapply(alleles,`[[`,"",1),alt=vapply(alleles,`[[`,"",2))
            if (anyDuplicated(key(info))) stop("Duplicate chromosome, position and alleles in GDS")
            labels <- if (qc=="pass") as.character(SeqArray::seqGetData(gds,"annotation/filter")) else rep("PASS",nrow(info))
            labels[is.na(labels) | !nzchar(labels)] <- "UNFILTERED"
            excluded <- excluded+sum(left & labels!="PASS")
            geno <- SeqArray::seqGetData(gds,"$dosage")
            if (anyNA(geno)) {
                if (missing=="error") stop("Missing genotypes. Supply complete calls or choose --missing major")
                for (j in which(colSums(is.na(geno))>0)) {
                    invalid <- is.na(geno[,j])
                    if (all(invalid)) stop("All genotypes missing at ", key(info[j,,drop=FALSE]))
                    if (left[j]) imputed <- imputed+sum(invalid)
                    geno[invalid,j] <- if (mean(geno[!invalid,j])>=1) 2L else 0L
                }
            }
            if (any(left) && any(colSums(geno[,left,drop=FALSE]) %% (2*nrow(geno)) != 0)) {
                summary.stat <- MetaSTAAR::MetaSTAAR_worker_sumstat(geno[,left,drop=FALSE],fitted$model,info[left,,drop=FALSE],qc_label=labels[left])
                write.table.file(summary.stat,score.path,file.exists(score.path))
                num <- num+nrow(summary.stat)
            }
            cov.block <- MetaSTAAR::MetaSTAAR_worker_cov(geno,fitted$model,cutoff,info$pos,mid,qc_label=labels,segment.size=size,signif.digits=digits)
        }
        if (is.null(summary.stat)) {
            summary.stat <- data.frame(chr=integer(),pos=integer(),ref=character(),alt=character(),qc_label=character(),alt_AC=integer(),
                                       MAC=integer(),MAF=numeric(),N=integer(),U=numeric(),V=numeric())
            for(j in seq_len(fitted$terms)) summary.stat[[paste0("V",j)]] <- numeric(0)
        }
        suffix <- paste0(prefix,".segment",format(seg,scientific=FALSE,trim=TRUE),".Rdata")
        save(summary.stat,file=file.path(o$out,paste0("summary.stat.",suffix)))
        save(cov.block,file=file.path(o$out,paste0("GTSinvG.rare.",suffix)))
    }
    if (!num) stop("No polymorphic variants in the selected cohort and region")
    if (excluded) notice(paste(excluded,"input variant records have a non-PASS filter. Check scores.tsv before meta-analysis."))
    if (imputed) notice(paste(imputed,"missing calls replaced with the cohort major homozygote by explicit request"))
    write.table.file(data.frame(study=study,trait=trait,family=o$family,build=build,chr=chr,start=start,end=end,
                     samples=length(fitted$ids),cov_maf=cutoff,segment_size=size,digits=digits,markers=num,
                     qc=qc,nonpass=excluded,related=!is.null(o$kinship),imputed=imputed),file.path(o$out,"worker.tsv"))
}
meta <- function() {
    cutoff <- number(opt("rare-maf",0.01),"pooled MAF",.Machine$double.xmin,0.5)
    minimum <- number(opt("min-variants",2),"minimum variant count",2,.Machine$integer.max,TRUE)
    dirs <- readLines(o$cohorts,warn=FALSE)
    workers <- do.call(rbind,lapply(dirs,function(p)table.in(file.path(p,"worker.tsv"))))
    if (nrow(workers)!=length(dirs) || anyDuplicated(workers$study)) stop("Expected unique worker studies")
    for (field in c("chr","build","trait","family","segment_size","digits"))
        if (length(unique(workers[[field]]))!=1) stop("Cohort ",field," values differ. Supply compatible workers.")
    if (length(unique(workers$qc))!=1) stop("Cohort QC policies differ")
    if (workers$family[1]=="binomial") notice("Check case-control imbalance before interpreting binary-trait p-values.")
    co.maf <- as.numeric(workers$cov_maf)
    if (any(cutoff>co.maf)) notice("A cohort covariance MAF cutoff is below the pooled cutoff. Inspect omitted variants.")
    scores <- lapply(dirs,function(d)table.in(file.path(d,"scores.tsv")))
    eligible <- unique(unlist(Map(function(s,m) key(s)[s$qc_label=="PASS" & as.numeric(s$MAF)>0 & as.numeric(s$MAF)<if(m==0.5) 0.5+.Machine$double.eps else m],scores,co.maf)))
    sets <- table.in(o$sets)
    id.cols <- c("set","chr","pos","ref","alt")
    if (!identical(head(names(sets),5),id.cols) || nrow(sets)==0 || any(!nzchar(sets$set))) stop("Expected set, chr, pos, ref, alt and optional PHRED columns")
    sets$pos <- number(sets$pos,"variant position",1,.Machine$integer.max,TRUE)
    if (any(sets$chr != workers$chr[1]) || any(sets$pos < max(as.numeric(workers$start)) |
                                               sets$pos > min(as.numeric(workers$end)))) stop("A requested variant is outside the common worker interval")
    if (anyDuplicated(sets[id.cols])) stop("Repeated variant within a set")
    # The upstream merge treats absent keys as monomorphic. Different reference
    # bases at a requested coordinate cannot safely receive that interpretation.
    requested.pos <- unique(sets$pos)
    allele.rows <- do.call(rbind,lapply(scores,function(s) s[s$pos %in% requested.pos,c("chr","pos","ref"),drop=FALSE]))
    all.refs <- unique(rbind(allele.rows,sets[c("chr","pos","ref")]))
    repeated <- all.refs$pos[duplicated(all.refs$pos)]
    for (pos in repeated) {
        refs <- all.refs$ref[all.refs$pos==pos]
        longest <- refs[which.max(nchar(refs))]
        if (!all(startsWith(longest, refs)))
            stop("Conflicting reference alleles at position ",pos,". Check genome build and normalize alleles across cohorts.")
    }
    ann <- setdiff(names(sets),id.cols)
    for (name in ann) sets[[name]] <- number(sets[[name]],name,0,Inf)
    n.completed <- 0L
    for (name in unique(sets$set)) {
        rows <- sets[sets$set==name,,drop=FALSE]
        variant.keys <- key(rows)
        possible <- variant.keys %in% eligible
        n <- 0L
        if (sum(possible)>=minimum) {
            fit <- MetaSTAAR::MetaSTAAR_merge_varlist(as.numeric(workers$chr[1]),unique(rows$pos[possible]),
                workers$study,as.numeric(workers$samples),dirs,dirs,cutoff,co.maf,workers$trait[1],
                segment.size=as.numeric(workers$segment_size[1]),check_qc_label=TRUE)
            if (length(fit$U) != nrow(fit$info)) stop("Original merge returned inconsistent variant identities")
            select <- which(key(fit$info) %in% variant.keys)
            fit$U <- fit$U[select]; fit$cov <- fit$cov[select,select,drop=FALSE]
            fit$info <- fit$info[select,,drop=FALSE]
            ix <- match(key(fit$info),variant.keys)
            n <- length(ix)
            if (n>=minimum) {
                # The original annotated test uses the order of the merged scores and covariance.
                # MetaSTAAR adds the cohort minor-allele scores directly. Opposite
                # minor alleles give opposite signed scores for the same allele pair.
                minor <- vapply(scores,function(s) {
                    j <- match(key(fit$info),key(s))
                    ifelse(is.na(j),NA,as.numeric(s$alt_AC[j]) > as.numeric(s$N[j]))
                },logical(n))
                if (any(rowSums(minor,na.rm=TRUE)>0 & rowSums(!minor,na.rm=TRUE)>0))
                    stop("Cohort minor-allele directions disagree in set ", name, ". Check allele coding and cohort frequencies.")
                annotation <- if (length(ann)) rows[ix,ann,drop=FALSE] else NULL
                if (any(!is.finite(fit$cov)) || any(!is.finite(fit$U)) || any(diag(fit$cov)<=0))
                    stop("Nonfinite or nonpositive score variance in set ", name, ". Check cohort inputs and covariance precision.")
                test <- MetaSTAAR::MetaSTAAR(fit,annotation,rv_num_cutoff=minimum)
                parts <- c("MetaSTAAR-O"=unname(test$results_MetaSTAAR_O), "ACAT-O-MS"=unname(test$results_ACAT_O_MS))
                for (t in tail(names(test),6)) {
                    piece <- test[[t]]
                    parts <- c(parts,setNames(as.numeric(piece[1,]),names(piece)))
                }
                if (any(!is.finite(parts)|parts<0|parts>1)) notice(paste("Set",name,"has unavailable or out-of-range original p-values. Inspect tests.tsv before reporting."))
                path <- file.path(o$out,"tests.tsv")
                write.table.file(data.frame(set=name,test=names(parts),p=as.numeric(parts),variants=test$num_variant,
                                            cMAC=test$cMAC),path,file.exists(path))
                path <- file.path(o$out,"variants.tsv")
                write.table.file(data.frame(set=name,fit$info,U=as.numeric(fit$U),V=diag(fit$cov)),path,file.exists(path))
                n.completed <- n.completed+1L
            }
        }
        status <- if (n>=minimum) "completed" else "insufficient-eligible-variants"
        if (n<minimum) notice(paste("Set",name,"has too few eligible variants. Check alleles, frequencies and sample sizes."))
        path <- file.path(o$out,"sets.tsv")
        write.table.file(data.frame(set=name,requested=nrow(rows),cohort_eligible=sum(possible),
                                    pooled_eligible=if(sum(possible)>=minimum)n else NA_integer_,status=status),path,file.exists(path))
    }
    if (!n.completed) stop("No set yielded a test. Check variant lists and MAF limits.")
}
options(digits=17, scipen=99)
tryCatch(withCallingHandlers({
    if (o$method=="worker") worker() else meta()
},warning=function(w) {
    msg <- conditionMessage(w)
    notice(paste("Original R workflow warning.", msg))
}),error=function(e) {
    writeLines(conditionMessage(e),error.file)
    message(conditionMessage(e))
    quit(status=2)
})
