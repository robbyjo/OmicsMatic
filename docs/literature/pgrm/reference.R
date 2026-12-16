# SPDX-License-Identifier: GPL-3.0-or-later
# Generate independent references in a fresh directory supplied by verify.py.
suppressPackageStartupMessages(library(data.table))
suppressPackageStartupMessages(library(pgrm))
setDTthreads(1L)
stopifnot(as.character(packageVersion("pgrm")) == "0.1.0",
          as.character(packageVersion("genpwr")) == "1.0.4")
writeLines(c(R.version.string, vapply(c("pgrm","genpwr","data.table"), function(pkg)
    paste(pkg, packageVersion(pkg)), character(1))), "versions.txt")

# Keep enough significant digits to recover the example and all power values.
write_exact <- function(x, path) {
    y <- as.data.frame(x, stringsAsFactors=FALSE)
    for (key in names(y)) {
        if (is.double(y[[key]]) && !is.object(y[[key]])) y[[key]] <- sprintf("%.17g",y[[key]])
    }
    write.table(y, path, sep="\t", row.names=FALSE, quote=FALSE, na="NA")
}

x <- copy(pgrm::results_BBJ)
stopifnot(nrow(x) == 854L, is.character(x$phecode), !anyDuplicated(x[,.(SNP,phecode)]))
write_exact(x[,.(SNP,phecode,cases,controls,odds_ratio,P,L95,U95)], "BBJ.tsv")

metrics <- function(z, level, group) {
    available <- !is.na(z$Power)
    data.table(level=level, group=group, tested=nrow(z), replicated=sum(z$rep),
               rr=get_RR(z, include="all", LOUD=FALSE), powered=sum(z$powered),
               powered_replicated=sum(z$rep * z$powered),
               powered_rr=get_RR(z, include="powered", LOUD=FALSE),
               powered_rate=get_powered_rate(z, LOUD=FALSE),
               with_power=sum(available), actual=sum(z$rep[available]),
               expected=sum(z$Power[available]), aer=get_AER(z, LOUD=FALSE))
}

for (pop in c("EAS","all")) {
    # genpwr's nonlinear solver uses random starting values. Reset independently for each run.
    set.seed(440L)
    a <- annotate_results(copy(pgrm::results_BBJ), ancestry=pop, build="hg19",
                          calculate_power=TRUE, use_allele_dir=TRUE,
                          annotate_CI_overlap=TRUE, LOUD=FALSE)
    stopifnot(nrow(a)>0, !anyDuplicated(a[,.(assoc_ID,SNP,phecode)]))
    write_exact(a[,.(assoc_ID,SNP,phecode,category_string,ancestry,risk_allele_dir,
                     rep,powered,Power,rOR,rL95,rU95,CI_overlap)], paste0(pop,"-associations.tsv"))
    groups <- list(metrics(a,"overall","all"))
    for (category in unique(a$category_string))
        groups[[length(groups)+1]] <- metrics(a[category_string == category],"category",category)
    for (code in unique(a$phecode))
        groups[[length(groups)+1]] <- metrics(a[phecode == code],"phecode",code)
    write_exact(rbindlist(groups), paste0(pop,"-rates.tsv"))
}
