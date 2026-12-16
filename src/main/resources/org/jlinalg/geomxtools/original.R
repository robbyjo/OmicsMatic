args <- commandArgs(trailingOnly=TRUE)
job <- as.list(read.dcf(args[1L])[1L, ])
out <- dirname(normalizePath(args[1L]))
warn <- function(text) cat("WARNING. ", text, "\n", sep="")
skip <- function(text) {cat("SKIP3. ", text, "\n", sep="");quit(status=3L)}
if (!is.null(job[["r-library"]])) .libPaths(c(strsplit(job[["r-library"]], .Platform$path.sep, fixed=TRUE)[[1L]], .libPaths()))
if (!requireNamespace("GeomxTools", quietly=TRUE) || as.character(packageVersion("GeomxTools")) != "3.10.0")
    skip("Install Bioconductor GeomxTools 3.10.0 with its dependencies and set --r-library")
suppressPackageStartupMessages(library(GeomxTools))
Sys.setenv(R_LIBS=paste(.libPaths(),collapse=.Platform$path.sep))
options(digits=17)
ids <- function(x, label) {
    if (!length(x) || anyNA(x) || any(!nzchar(x)) || anyDuplicated(x) || any(grepl("[\t\r\n]", x)))
        stop("Supply unique nonempty ", label, " without tabs or line breaks")
    x
}
readtab <- function(file) {
    con <- if (grepl("\\.gz$", file, ignore.case=TRUE)) gzfile(file, "rt") else base::file(file, "rt")
    on.exit(close(con))
    read.delim(con, check.names=FALSE, stringsAsFactors=FALSE, quote="", comment.char="",
               fill=FALSE, colClasses="character", na.strings=character(), row.names=NULL)
}
readmatrix <- function(file, nonnegative=FALSE) {
    frame <- readtab(file)
    if (ncol(frame)<2L || nrow(frame)<1L) stop("Supply a feature-by-segment TSV with a header and data")
    features <- ids(frame[[1L]],"feature IDs")
    segments <- ids(names(frame)[-1L],"segment IDs")
    values <- as.matrix(frame[,-1L,drop=FALSE]); suppressWarnings(storage.mode(values) <- "double")
    if (any(!is.finite(values)) || (nonnegative && any(values<0))) stop("Supply finite numeric matrix entries and nonnegative counts")
    dimnames(values) <- list(features,segments); values
}
write_table <- function(df,name) write.table(df,file.path(out,name),sep="\t",row.names=FALSE,col.names=TRUE,quote=FALSE,na="NA")
validate_geomx <- function(object) {
    # GeoMx DCC files and the inherited nCounter RCC format have incompatible file validators.
    validObject(as(object,"ExpressionSet"),complete=TRUE)
    check <- getValidity(getClass("NanoStringGeoMxSet"))(object)
    if (!isTRUE(check)) stop(paste(check,collapse="\n"))
    invisible(object)
}
make_object <- function(counts, metadata) {
    segment <- colnames(counts); internal <- paste0("segment",seq_along(segment),".dcc")
    colnames(counts) <- internal
    protocol.names <- rownames(getFromNamespace(".dccMetadata", "GeomxTools")[["protocolData"]])
    protocol <- as.data.frame(matrix(NA_character_,nrow=length(internal),ncol=length(protocol.names),dimnames=list(internal,protocol.names)))
    protocol$FileVersion <- rep("0.1",length(internal));protocol$SampleID <- segment
    pheno <- data.frame(row.names=internal)
    if (!is.null(metadata)) {
        tab <- readtab(metadata); keys <- ids(tab[[1L]],"metadata segment IDs")
        if (!setequal(keys,segment)) stop("Metadata must contain exactly one row per expression segment")
        tab <- tab[match(segment,keys),-1L,drop=FALSE]; ids(names(tab),"metadata fields")
        factors <- if (is.null(job$factors)) character() else strsplit(job$factors,",",fixed=TRUE)[[1L]]
        if (length(setdiff(factors,names(tab)))) stop("An explicitly named factor is absent from --metadata")
        for (key in names(tab)) {
            col <- tab[[key]];col[col %in% c("","NA")] <- NA_character_
            if (key %in% c(factors,job$group)) col <- factor(col)
            else col <- type.convert(col,as.is=TRUE,na.strings=c("","NA"))
            if (key %in% protocol.names) {
                if (key=="SampleID" && !identical(as.character(col),segment)) stop("Conflicting SampleID field in metadata")
                protocol[[key]] <- col
            } else pheno[[key]] <- col
        }
    }
    ft <- data.frame(TargetName=rownames(counts),row.names=rownames(counts),stringsAsFactors=FALSE)
    obj <- NanoStringGeoMxSet(counts,phenoData=new("AnnotatedDataFrame",data=pheno),
            protocolData=new("AnnotatedDataFrame",data=protocol),featureData=new("AnnotatedDataFrame",data=ft),
            annotation="user-supplied target matrix",featureType="Target",check=FALSE)
    validate_geomx(obj)
    write_table(data.frame(segment=segment,object_sample=internal), "segment-map.tsv")
    obj
}
model_formula <- function(text) {
    tree <- str2lang(text)
    if (!is.call(tree) || !identical(tree[[1]],as.name("~")) || !length(tree) %in% c(2L,3L)) stop("Supply an R model formula, for example ~ condition + (1|patient)")
    if (length(tree)==3L && !identical(tree[[2]],as.name("expr"))) stop("Use a one-sided formula or expr as the response")
    rhs <- tree[[length(tree)]]
    allowed <- c("+","-","*","/","^",":","|","||","(","I","factor","as.factor","relevel","scale","log","log2","log10","log1p","sqrt","poly")
    verify <- function(expr) {
        if (is.call(expr)) {
            if (!is.symbol(expr[[1L]]) || !as.character(expr[[1L]]) %in% allowed) stop("Unsupported expression in --formula; supply fixed/random effects, interactions or a supported transform")
            for (part in as.list(expr)[-1L]) verify(part)
        } else if (!(is.name(expr) || is.atomic(expr))) stop("Unsupported value in formula")
    }
    verify(rhs); as.formula(call("~",rhs))
}
run <- function() {
    if (!is.null(job$rds)) {
        object <- readRDS(job$rds)
        if (!is(object,"NanoStringGeoMxSet")) stop("--rds must contain an original NanoStringGeoMxSet")
        validate_geomx(object); segment <- sampleNames(object)
    } else {
        counts <- readmatrix(job$counts,TRUE); segment <- colnames(counts)
        object <- make_object(counts,job$metadata)
    }
    elt <- if (is.null(job$elt)) "exprs" else job$elt
    if (!is.null(job$assay)) {
        alt <- readmatrix(job$assay)
        if (!setequal(rownames(alt),featureNames(object)) || !setequal(colnames(alt),segment)) stop("Alternate assay feature and segment IDs must match raw counts")
        alt <- alt[featureNames(object),segment,drop=FALSE]; colnames(alt) <- sampleNames(object)
        elt <- "OmicsMaticInput"; assayDataElement(object,elt) <- alt
    }
    if (!elt %in% assayDataElementNames(object)) stop("Assay element absent. Available elements: ",paste(assayDataElementNames(object),collapse=", "))
    if (job$operation=="q3-original") {
        q <- as.numeric(job[["quantile"]])
        quantiles <- apply(exprs(object),2,stats::quantile,probs=q)
        normalized <- normalize(object,norm_method="quant",desiredQuantile=q,fromElt=elt,toElt="OmicsMaticQ")
        factors <- pData(normalized)[["OmicsMaticQ_qFactors"]]
        matrix <- assayDataElement(normalized,"OmicsMaticQ");colnames(matrix) <- segment
        reference <- GeomxTools::ngeoMean(quantiles)
        write_table(data.frame(segment=segment,quantile=unname(quantiles),reference_geomean=rep(reference,length(segment)),norm_factor=as.numeric(factors)),"factors.tsv")
        write_table(data.frame(feature=rownames(matrix),matrix,check.names=FALSE),"normalized.tsv")
        if (any(quantiles==0) || any(!is.finite(matrix))) warn("Zero segment quantiles or non-finite normalized values returned by original Q3. Review factors and segment coverage.")
    } else {
        form <- if (!is.null(job$formula)) model_formula(job$formula) else design(object)
        if (is.null(form)) stop("Supply --formula or restore a stored design in the GeoMx object")
        form <- model_formula(paste(deparse(form),collapse=" "))
        sf <- sData(object)
        if (length(setdiff(all.vars(form),names(sf)))) stop("Formula references absent sample metadata: ",paste(setdiff(all.vars(form),names(sf)),collapse=", "))
        if (!job$group %in% all.vars(form)) stop("--group must name a fixed effect in the model formula")
        if (any(!complete.cases(sf[,all.vars(form),drop=FALSE]))) warn("Model metadata contain missing observations. lmerTest may omit incomplete segments from a fit.")
        g <- sf[[job$group]]
        if (length(unique(g[!is.na(g)]))<2L) skip("The selected group has fewer than two observed levels. Use a subset with both comparison groups.")
        if (!is.null(job[["reference-level"]])) {
            level <- job[["reference-level"]]
            if (!level %in% unique(as.character(g))) stop("Unknown reference level for the selected group")
            g <- relevel(factor(g),ref=level)
            if (job$group %in% names(pData(object))) pData(object)[[job$group]] <- g else protocolData(object)[[job$group]] <- g
        }
        method <- if (job$adjust=="NULL") NULL else job$adjust
        result <- mixedModelDE(object,elt=elt,modelFormula=form,groupVar=job$group,nCores=as.integer(job$threads),
                               multiCore=FALSE,pAdjust=method,pairwise=job$pairwise=="true")
        saveRDS(result,file.path(out,"model.rds"))
        genes <- featureNames(object)
        if (!identical(dim(result),c(2L,length(genes))) || !identical(rownames(result),c("anova","lsmeans"))) stop("Unexpected mixedModelDE return structure")
        anova <- lapply(seq_along(genes),function(i) data.frame(feature=genes[i],group=job$group,p=as.numeric(result["anova",i][[1L]]),adjustment=job$adjust))
        lsmeans <- lapply(seq_along(genes),function(i) {
            x <- result["lsmeans",i][[1L]]
            data.frame(feature=genes[i],contrast=rownames(x),estimate=x[,"Estimate"],p=x[,"Pr(>|t|)"],row.names=NULL)
        })
        write_table(do.call(rbind,anova),"anova.tsv");write_table(do.call(rbind,lsmeans),"lsmeans.tsv")
        if (any(!is.finite(vapply(anova,function(a)a$p,numeric(1))))) warn("Non-finite feature-level tests were returned by mixedModelDE. Inspect model.rds and the input design.")
    }
    writeLines(c(paste("GeomxTools",packageVersion("GeomxTools")),paste("NanoStringNCTools",packageVersion("NanoStringNCTools")),
                 paste("lmerTest",packageVersion("lmerTest")),paste("lme4",packageVersion("lme4")),R.version.string),file.path(out,"runtime.txt"))
}
tryCatch(withCallingHandlers(run(),warning=function(w) {warn(conditionMessage(w));invokeRestart("muffleWarning")}),
         error=function(e) {cat("FAIL2. ",conditionMessage(e),"\n",sep="");quit(status=2L)})
