# Check original objects and every emitted probability, label, eligibility call and allele count.
suppressPackageStartupMessages(library(STAAR))
args <- commandArgs(trailingOnly=TRUE)
w <- normalizePath(args[1]); sha <- args[2]; out <- args[3]
all <- list()
for (release in c("0.9.6","0.9.8.2")) for (dataset in c("expression","binary")) {
    key <- paste(release,dataset,sep="-")
    direct <- file.path(w,paste0("direct-",key))
    cli <- file.path(w,paste0("package-",key))
    a <- readRDS(file.path(direct,"sets.rds"));b <- readRDS(file.path(cli,"original/sets.rds"))
    n1 <- readRDS(file.path(direct,"null.rds"));n2 <- readRDS(file.path(cli,"original/null.rds"))
    set <- read.delim(file.path(cli,"set-tests.tsv"),check.names=FALSE)
    components <- read.delim(file.path(cli,"components.tsv"),check.names=FALSE)
    keep <- read.delim(file.path(cli,"eligible-variants.tsv"),check.names=FALSE)
    masks <- read.delim(file.path(w,dataset,"sets.tsv"),check.names=FALSE)
    g <- read.delim(file.path(w,dataset,"genotypes.tsv"),check.names=FALSE)
    stopifnot(identical(unname(coef(n1)),unname(coef(n2))),identical(unname(residuals(n1)),unname(residuals(n2))),
              identical(unname(n1$fitted.values),unname(n2$fitted.values)),all(set$status=="tested"),length(a)==nrow(set))
    checks <- nvars <- 0L; maxerr <- 0
    eq <- function(x,y) {
        stopifnot(length(x)==length(y),all(is.finite(x)),all(is.finite(y)))
        delta <- abs(x-y);maxerr <<- max(maxerr,delta);checks <<- checks+length(x)
        stopifnot(all(delta<=2e-13*pmax(1,abs(x))))
    }
    for (i in seq_along(a)) {
        e <- a[[i]];z <- b[[i]];stopifnot(identical(e,z))
        j <- masks$gene==set$gene[i] & masks$mask==set$mask[i]
        v <- masks$variant_id[j]
        r <- subset(keep,gene==set$gene[i] & mask==set$mask[i])
        stopifnot(identical(r$variant_id,v),identical(r$eligible,as.logical(e$RV_label)));nvars <- nvars+length(v)
        eq(set$pval[i],e$results_STAAR_O);eq(set$ACAT_O[i],e$results_ACAT_O);eq(set$EAC[i],sum(as.matrix(g[,v,drop=FALSE])));eq(set$num_variant[i],e$num_variant);eq(set$cMAC[i],e$cMAC)
        for (which in names(e)[startsWith(names(e),"results_STAAR_") & names(e)!="results_STAAR_O"]) {
            l <- e[[which]];selected <- subset(components,mask==set$mask[i] & gene==set$gene[i] & source_label %in% names(l))
            stopifnot(identical(selected$source_label,names(l)));eq(selected$pvalue,as.numeric(l[1,]))
        }
    }
    all[[key]] <- list(samples=length(n1$fitted.values),tested_sets=nrow(set),complete_original_S4_or_list_results_exact=length(a),
        null_coefficients_exact=length(coef(n1)),fitted_values_and_residuals_exact=length(n1$fitted.values)*2L,
        probability_components=nrow(components),rare_variant_flags_exact=nvars,tsv_numeric_checks=checks,max_abs_tsv_error=maxerr,
        human_results=set[,c("mask","pval","ACAT_O","EAC","num_variant","cMAC")])
}
jsonlite::write_json(list(status="PASS",jar_sha256=sha,profiles=all,
        note="Measured GEUVADIS LDLR transcript abundance in 445 participants and a 2504-sample sex negative control. P154 eligibility applied to the binary run. These are independent checks, not UK Biobank cohort replications."),
        out,pretty=TRUE,auto_unbox=TRUE,digits=NA)
