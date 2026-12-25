# SPDX-License-Identifier: GPL-3.0-or-later
# Rscript --vanilla reference.R INPUTS NEW [ALTERNATE_LIBRARY]
# These controls use the supplied aggregate tables and never source the release scripts.
argv <- commandArgs(TRUE)
stopifnot(length(argv) %in% 2:3, dir.exists(argv[1]), !file.exists(argv[2]))
if (length(argv)==3) .libPaths(c(argv[3], .libPaths()))
for (pkg in c("jtools","ggplot2","betareg","broom","lmerTest")) {
    if (!requireNamespace(pkg,quietly=TRUE)) {
        message("SKIP3. Missing ",pkg,". Restore the reference packages before comparison.")
        quit(status=3)
    }
}
options(digits=17, contrasts=c("contr.treatment","contr.poly"))
directory <- argv[2]
stopifnot(dir.create(directory))
save.table <- function(d, name) {
    for (k in which(vapply(d,is.numeric,logical(1)))) d[[k]] <- sprintf("%.17g",d[[k]])
    write.table(d,file.path(directory,paste0(name,".tsv")),quote=FALSE,sep="\t",row.names=FALSE)
}
versions <- c("jtools","ggplot2","broom","betareg","lme4","lmerTest")
save.table(data.frame(package=c("R",versions),
           version=c(R.version.string,sapply(versions,function(p) packageDescription(p)$Version))),"versions")
# Record actual positions in the first geom, not just fitted coefficients.
capture <- function(object, name, terms, beta, exponentiate=FALSE) {
    drawing <- ggplot2::ggplot_build(object)
    g <- drawing$data[[1]]
    p <- object$data
    stopifnot(length(terms)==nrow(p),nrow(g)==nrow(p),
              all(g$x==p$estimate),all(g$xmin==p$conf.low),all(g$xmax==p$conf.high),
              all(g$y==as.integer(p$term)),
              drawing$data[[2]]$xintercept==as.integer(exponentiate))
    estimates <- unname(beta[terms])
    if (exponentiate) estimates <- exp(estimates)
    # Join by the original, distinct fitted values. Repeated labels are deliberate.
    lookup <- vapply(estimates,function(x) which.min(abs(p$estimate-x)),integer(1))
    stopifnot(!anyDuplicated(lookup),all(abs(estimates-p$estimate[lookup])<1e-10))
    out <- data.frame(term=terms,label=as.character(p$term[lookup]),y=as.numeric(g$y[lookup]),
                      estimate=g$x[lookup],se=p$std.error[lookup],
                      lower=g$xmin[lookup],upper=g$xmax[lookup])
    save.table(out,name)
}
inputs <- argv[1]
makefit <- function(key) {
 d <- read.delim(file.path(inputs,paste0(key,".txt")))
 if(key=="wgs") {
   d$Tissue <- relevel(factor(d$Tissue),"Cancer")
   who <- d$Patient
   form <- PropBurden ~ SampleType + Tissue + Patient + Escape + Purity
 } else {
   d$SampleType <- relevel(factor(d$SampleType),"superficial")
   who <- d$PatientEPICC
   form <- PropBurden ~ SampleType + Patient + Purity
 }
 d$Patient <- relevel(factor(paste0("=",who)),"=C531")
 betareg::betareg(form,data=d,na.action=na.omit)
}

for (key in c("wgs","ffpe")) {
    fit <- makefit(key)
    b <- coef(fit,model="mean")
    sel <- if (key=="wgs")
        c("Type=Gland"="SampleTypeGland","Tissue=Adenoma"="TissueAdenoma",
          "Potential escape"="EscapeWeak","Escape"="EscapeYes","Purity"="Purity")
    else c("Type=Node"="SampleTypenode","Type=Invasive"="SampleTypeinvasive","Purity"="Purity")
    extrema <- if (key=="wgs") c("Patient=C518","Patient=C519") else c("Patient=C537","Patient=C550")
    effects <- b[startsWith(names(b),"Patient")]
    stopifnot(identical(names(effects)[c(which.min(effects),which.max(effects))],extrema))
    complete <- c(sel, setNames(extrema,rep("Patient (min/max)",2)))
    capture(jtools::plot_summs(fit,coefs=sel),paste0(key,"-main"),unname(sel),b)
    capture(jtools::plot_summs(fit,coefs=complete),paste0(key,"-range"),unname(complete),b)
    capture(jtools::plot_summs(fit,omit.coefs=c("(phi)","(Intercept)")),
            paste0(key,"-full"),setdiff(names(b),"(Intercept)"),b)
    # Separate option check, not a study panel.
    capture(jtools::plot_summs(fit,coefs=sel,ci_level=.90,exp=TRUE),
            paste0(key,"-exp"),unname(sel),b,TRUE)
    save.table(data.frame(term=unname(sel),label=names(sel)),paste0(key,"-terms"))
}

# The additional term-list example uses the release's mixed model for panel 10a.
d <- readRDS(file.path(inputs,"cycif_summary_with_normal.rds"))
d$sample_type <- factor(d$sample_type,levels=c("Normal","Superficial","Invasive","Node"))
d <- d[!is.na(d$patEscape) & d$sample_type!="Normal",]
tab <- read.delim(file.path(inputs,"ffpe.txt"))
d$PropBurden <- tab$PropBurden[match(d$roi,tab$Sample)]
selection <- c("VISTA+ cells"="per_epi_cell.VISTAplus","Stromal cells"="per_epi_cell.Stromal_cells",
    "PD-L1+ epi cells"="fraction.PDL1plus_epithelial_cells","CTLs"="per_epi_cell.Cytotoxic_T_cell",
    "CTLA-4+ Tregs"="per_epi_cell.CD3plusCD4plusCTLA4plusCD45ROplusFOXP3plus",
    "PD1+ cells"="per_epi_cell.PD1plus","CD163+ cells"="per_epi_cell.CD163plus",
    "CD68+ cells"="per_epi_cell.CD68plus","CD45RO+ cells"="per_epi_cell.CD45ROplus")
form <- reformulate(c("sample_type",unname(selection[c(1:5,8,9,7,6)]),"(1 | PatientEPICC)"),"PropBurden")
fit <- lmerTest::lmer(form,data=d)
b <- lme4::fixef(fit)
save.table(data.frame(term=names(b),estimate=unname(b),se=sqrt(diag(as.matrix(vcov(fit))))),"extra-coefficients")
save.table(data.frame(term=unname(selection),label=names(selection)),"extra-terms")
save.table(data.frame(observations=nobs(fit),singular=lme4::isSingular(fit),
                      converged=is.null(fit@optinfo$conv$lme4$messages)),"extra-fit")
capture(jtools::plot_summs(fit,coefs=selection),"extra",unname(selection),b)
