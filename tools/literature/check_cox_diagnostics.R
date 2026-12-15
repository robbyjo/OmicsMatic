# Compare the packaged Cox PH diagnostics and named contrasts with independent R calls.
# Rscript check_cox_diagnostics.R VETERAN|P117-ACC|P117-SOX10 PANEL_OR_DASH JAR RSCRIPT NEW_DIRECTORY
args <- commandArgs(trailingOnly=TRUE)
if (length(args) != 5L) stop("Provide case, input path or -, OmicsMatic JAR, versioned Rscript and a new output directory.")
case <- match.arg(args[1L], c("VETERAN", "P117-ACC", "P117-SOX10"))
jar <- normalizePath(args[3L], mustWork=TRUE)
exe <- normalizePath(args[4L], mustWork=TRUE)
if (dir.exists(args[5L]) || !dir.create(args[5L], recursive=TRUE)) stop("Choose a new directory for this run.")
work <- normalizePath(args[5L])
suppressPackageStartupMessages(library(survival))
suppressPackageStartupMessages(library(multcomp))
options(digits=17, contrasts=c("contr.treatment","contr.poly"))
version <- function(package) as.character(utils::packageDescription(package)[["Version"]])
write_tsv <- function(tbl, name) write.table(tbl, file.path(work, name), sep="\t", row.names=FALSE, quote=FALSE)
if (case == "VETERAN") {
    d <- survival::veteran
    d$trt <- factor(d$trt)
    d$celltype <- relevel(factor(as.character(d$celltype)), "squamous")
    write_tsv(d, "input.tsv")
    input <- file.path(work, "input.tsv")
    f <- coxph(Surv(time,status) ~ celltype + age + karno + strata(trt), data=d, ties="efron", x=TRUE)
    hypotheses <- list(Adeno_vs_smallcell=c(celltypeadeno=1,celltypesmallcell=-1),
                       Performance_10=c(karno=10), Age_5=c(age=5))
    spec <- c("--event","status","--covariates","celltype,age,karno","--factors","celltype",
              "--reference-levels","celltype=squamous","--strata","trt")
} else {
    input <- normalizePath(args[2L], mustWork=TRUE)
    d <- read.delim(input,stringsAsFactors=FALSE)
    ref <- if (case == "P117-ACC") "LOW" else "Low-exp"
    d$class <- relevel(factor(d$class),ref)
    f <- coxph(Surv(time,event) ~ class, data=d, ties="efron", x=TRUE)
    hypotheses <- list(High_vs_low=setNames(1, names(coef(f))))
    spec <- c("--event","event","--covariates","class","--factors","class","--reference-levels",paste0("class=",ref))
}
weights <- do.call(rbind, lapply(names(hypotheses), function(label) {
    w <- hypotheses[[label]]
    data.frame(contrast=label,term=names(w),weight=as.numeric(w))
}))
write_tsv(weights, "weights.tsv")
qa <- c("-jar",jar,"r-survival","coxph-original","--input",input,"--time","time",spec,
        "--ties","efron","--ph-test","true","--contrasts",file.path(work,"weights.tsv"),
        "--multcomp-version",version("multcomp"),"--expected-version",version("survival"),"--rscript",exe,
        "--out",file.path(work,"packaged"),"--no-config","--no-log")
rc <- system2("java", shQuote(qa), stdout=file.path(work,"stdout.log"), stderr=file.path(work,"stderr.log"))
if (rc != 0L) stop("Packaged Cox fit returned ",rc,"; inspect stdout.log, stderr.log and packaged/WARNINGS.md.")
load_tsv <- function(name) read.delim(file.path(work,"packaged",name),check.names=FALSE,
                                      stringsAsFactors=FALSE,na.strings="NA")
z <- cox.zph(f)
ph <- load_tsv("ph-test.tsv")
res <- load_tsv("ph-residuals.tsv")
ct <- load_tsv("contrasts.tsv")
stopifnot(identical(ph$term,rownames(z$table)),!anyDuplicated(ct$contrast),
          setequal(ct$contrast,names(hypotheses)))
errors <- numeric()
compare <- function(name, observed, expected, tolerance=1e-10) {
    stopifnot(length(observed)==length(expected), identical(as.vector(is.na(observed)),as.vector(is.na(expected))))
    error <- max(c(0,abs(as.numeric(observed)-as.numeric(expected))),na.rm=TRUE)
    if (!is.finite(error) || error>tolerance) stop(name," absolute error ",error)
    errors[name] <<- max(c(error, errors[names(errors)==name]))
}
compare("chisq",ph$chisq,z$table[,"chisq"])
compare("df",ph$df,z$table[,"df"])
compare("ph_p",ph$p_value,z$table[,"p"])
for (term in colnames(z$y)) {
    rows <- res[res$term==term,]
    stopifnot(identical(rows$event_index,seq_len(nrow(z$y))))
    st <- if (is.null(z$strata)) rep("all",nrow(z$y)) else as.character(z$strata)
    stopifnot(identical(as.character(rows$stratum),st))
    compare("event_time",rows$time,z$time)
    compare("km_time",rows$transformed_time,z$x)
    compare("scaled_schoenfeld",rows$scaled_schoenfeld,z$y[,term])
}
stopifnot(nrow(res)==length(z$y))
for (name in names(hypotheses)) {
    w <- hypotheses[[name]]
    k <- matrix(0,nrow=1,ncol=length(coef(f)),dimnames=list(name,names(coef(f))))
    k[1,names(w)] <- w
    g <- glht(f,linfct=k)
    h <- summary(g)$test
    ci <- confint(g,level=0.95)$confint
    expected <- c(estimate=unname(h$coefficients),hazard_ratio=exp(unname(h$coefficients)),
                  std_error=unname(h$sigma),statistic=unname(h$tstat),p_value=as.numeric(h$pvalues),
                  lower=exp(unname(ci[1,"lwr"])),upper=exp(unname(ci[1,"upr"])))
    row <- ct[ct$contrast==name,]
    for (field in names(expected)) compare(paste0("contrast_",field),row[[field]],expected[[field]])
}
report <- list(dataset=case, survival=version("survival"), multcomp=version("multcomp"), R=R.version.string,
               rows=f$n,events=f$nevent,coefficients=names(coef(f)),degrees_of_freedom=as.list(setNames(ph$df,ph$term)),
               residual_rows=nrow(res), residual_missing=sum(is.na(res$scaled_schoenfeld)),
               contrast_count=nrow(ct), maximum_absolute_errors=as.list(errors), global_test=tail(ph,1),
               contrasts=ct, tolerance=1e-10)
jsonlite::write_json(report,file.path(work,"comparison.json"),auto_unbox=TRUE,pretty=TRUE,digits=16)
cat(case,version("survival"),nrow(res),"residual cells;",nrow(ct),"contrasts; maximum error",max(errors),"\n")
