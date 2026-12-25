/* SPDX-License-Identifier: GPL-3.0-or-later */
package org.jlinalg.cli;

/** Original R methods invoked through tabular files. No user data are interpolated into R code. */
final class ColocSignalEngine {
    private ColocSignalEngine() {}

    static final String SCRIPT = """
        options(warn=1, digits=17, stringsAsFactors=FALSE)
        set.seed(1L)
        clean <- function(x) gsub("[\\r\\n\\t]+"," ",x)
        tab <- function(x,path,append=FALSE) {
          write.table(x, file=path, sep="\\t", quote=FALSE, row.names=FALSE,
                      col.names=!append, append=append, na="NA", fileEncoding="UTF-8")
        }
        fmt <- function(x) sprintf("%.17g", x)
        need <- function(ok,reason) if (!isTRUE(ok)) stop(reason, call.=FALSE)
        settings <- read.delim("options.tsv",check.names=FALSE)
        sus <- settings$method=="susie"
        packages <- c("coloc","susieR")
        if (!all(vapply(packages, requireNamespace, logical(1), quietly=TRUE))) {
          message("Install coloc and susieR, including their dependencies, in the Rscript library.")
          quit(status=3L)
        }
        ver <- vapply(packages, function(k) as.character(packageVersion(k)), character(1))
        tab(data.frame(R=R.version.string,coloc=ver[1],susieR=ver[2]), "runtime.tsv")
        if (!ver[1] %in% c("5.2.3","6.0.3") || ver[2]!="0.14.2") {
          message("Use validated versions coloc 5.2.3 or 6.0.3 with susieR 0.14.2.")
          quit(status=3L)
        }
        read_tab <- function(path) {
          counts <- count.fields(path,sep="\\t",quote="",blank.lines.skip=FALSE,comment.char="")
          need(length(counts)>1 && all(counts==counts[1]), paste("Check TSV column counts in",path))
          d <- read.delim(path, quote="", comment.char="", row.names=NULL, check.names=FALSE,
                          na.strings=NULL, colClasses="character", fileEncoding="UTF-8")
          need(nrow(d)+1==length(counts) && ncol(d)==counts[1], "Check TSV encoding and shape")
          d
        }
        numbers <- function(raw) {
          x <- suppressWarnings(as.numeric(raw))
          need(all(is.finite(x)),"All numeric fields must be present and finite")
          x
        }
        traits <- read_tab("traits.tsv")
        jobs <- read_tab("jobs.tsv")
        fit <- function(t) {
          a <- read_tab(t$stats)
          beta <- identical(names(a),c("SNP","beta","varbeta"))
          need(beta || (!sus && identical(names(a),c("SNP","pvalues","MAF"))),
               "Check exact SNP beta varbeta header, or SNP pvalues MAF for ABF")
          ids <- a$SNP
          need(length(ids)>=2 && !anyDuplicated(ids) && all(grepl("^[A-Za-z0-9][A-Za-z0-9._:+-]*$",ids)) &&
               !any(ids %in% c("null","NA")), "Provide at least two distinct variant IDs, without NA or null")
          d <- list(snp=ids,N=numbers(t$n),type=t$type)
          if(t$type=="quant") d$sdY <- numbers(t$sdY) else d$s <- numbers(t$s)
          if(beta) {
            d$beta <- numbers(a$beta)
            d$varbeta <- numbers(a$varbeta)
            need(all(d$varbeta>0) && all(is.finite(d$beta/sqrt(d$varbeta))),"Use positive variances and finite Z")
          } else {
            d$pvalues <- numbers(a$pvalues)
            d$MAF <- numbers(a$MAF)
            need(all(d$pvalues>0 & d$pvalues<=1) && all(d$MAF>0 & d$MAF<=0.5),
                 "Use P in (0,1] and minor allele frequencies in (0,0.5]")
          }
          if (!sus) return(list(value=d,ids=ids))
          m <- read_tab(t$ld)
          need(identical(names(m),c("SNP",ids)) && identical(m[[1]],ids),
               "LD header and row IDs must match SNP order exactly")
          R <- matrix(numbers(as.matrix(m[,-1,drop=FALSE])),nrow=length(ids),dimnames=list(ids,ids))
          need(all(abs(R)<=1) && all(diag(R)==1) && isSymmetric(R,tol=1e-10),
               "Use a symmetric signed LD correlation matrix with unit diagonal")
          need(!inherits(try(chol(R+diag(1e-8,nrow(R))),silent=TRUE),"try-error"),
               "LD matrix is not positive semidefinite within tolerance")
          d$LD <- R
          f <- coloc::runsusie(d,L=settings$effects,coverage=settings$coverage,
                               min_abs_corr=settings$purity,maxit=settings$iterations,
                               repeat_until_convergence=FALSE)
          need(isTRUE(f$converged),"SuSiE did not converge")
          sets <- f$sets
          if(length(sets$cs)) {
            for(k in seq_along(sets$cs)) {
              sn <- unname(sets$cs[[k]])
              purity <- if(length(sn)==1) 1 else min(abs(R[sn,sn,drop=FALSE]))
              need(is.finite(purity) && purity>=settings$purity,
                   "Full credible-set purity is below the required minimum. Review LD and set membership.")
              tab(data.frame(trait=t$trait,signal=sets$cs_index[k],purity=fmt(purity),
                             coverage=fmt(sum(f$alpha[sets$cs_index[k],sn])),SNP=ids[sn]),
                  "sets.tsv",TRUE)
            }
          }
          list(value=structure(list(sets=sets,lbf_variable=f$lbf_variable),class="susie"),ids=ids)
        }
        writeLines("trait\\tsignal\\tpurity\\tcoverage\\tSNP","sets.tsv")
        writeLines("comparison\\tstatus\\tdetail","status.tsv")
        writeLines("comparison\\tsignal1\\tsignal2\\tnsnps\\th0\\th1\\th2\\th3\\th4","post.tsv")
        writeLines("comparison\\tsignal1\\tsignal2\\tSNP\\tposterior","snps.tsv")
        cache <- new.env(parent=emptyenv())
        globalCallingHandlers(warning=function(w) {
          cat(clean(conditionMessage(w)), "\\n", file="warnings.txt", append=TRUE)
        })
        for(i in seq_len(nrow(traits))) {
          t <- traits[i,]
          message("Fitting trait ",t$trait)
          cache[[t$trait]] <- tryCatch(fit(t),error=function(e)list(error=conditionMessage(e)))
        }
        analyse <- function(job) {
          a <- cache[[job$trait1]]
          b <- cache[[job$trait2]]
          for(u in list(a,b)) if(!is.null(u$error)) stop(u$error,call.=FALSE)
          ids <- intersect(a$ids,b$ids)
          need(length(ids)>=2,"Fewer than two shared SNPs. Check regional coverage and ID conventions.")
          if (!sus || settings$prior_mode!="exclusive")
            need(max(settings$p1*length(a$ids),settings$p2*length(b$ids),settings$p12*length(ids))<1,
               "Prior times SNP count must be below one. Specify appropriate smaller priors.")
          if(sus) {
            if(!length(a$value$sets$cs) || !length(b$value$sets$cs)) return("No credible set in one or both traits")
            v <- coloc::coloc.susie(a$value,b$value,p1=settings$p1,p2=settings$p2,
                                    p12=settings$p12,overlap.min=settings$overlap)
            sm <- as.data.frame(v$summary)
            if(is.null(v$results) && all(is.na(sm$PP.H4.abf))) return("No pairs met the posterior overlap requirement")
            need(nrow(sm)>0 && all(sm$idx1 %in% a$value$sets$cs_index) &&
                 all(sm$idx2 %in% b$value$sets$cs_index),"Check SuSiE signal IDs")
            if(nrow(sm)<length(a$value$sets$cs)*length(b$value$sets$cs))
              warning("Some signal pairs were trimmed by posterior overlap. Maxima cover eligible pairs only.")
          } else {
            v <- coloc::coloc.abf(a$value,b$value,p1=settings$p1,p2=settings$p2,p12=settings$p12)
            sm <- as.data.frame(as.list(v$summary))
            sm$idx1 <- sm$idx2 <- 0L
          }
          pr <- as.data.frame(v$results)
          need(length(pr$snp)==length(ids) && setequal(pr$snp,ids),"Unexpected conditional SNP list")
          cols <- paste0("PP.H",0:4,".abf")
          for(k in seq_len(nrow(sm))) {
            key <- data.frame(comparison=job$comparison,signal1=sm$idx1[k],signal2=sm$idx2[k])
            probs <- unlist(sm[k,cols],use.names=FALSE)
            field <- if(!sus) "SNP.PP.H4" else if(nrow(sm)==1) "SNP.PP.H4.abf" else paste0("SNP.PP.H4.row",k)
            need(sm$nsnps[k]==length(ids) && field %in% names(pr),"Unexpected upstream output format")
            tab(cbind(key,nsnps=sm$nsnps[k],as.data.frame(as.list(fmt(probs)))),"post.tsv",TRUE)
            tab(data.frame(comparison=job$comparison,signal1=sm$idx1[k],signal2=sm$idx2[k],
                           SNP=pr$snp,posterior=fmt(pr[[field]])),"snps.tsv",TRUE)
          }
          NULL
        }
        for (i in seq_len(nrow(jobs))) {
          j <- jobs[i,]
          message("Comparing ",j$comparison)
          outcome <- tryCatch({
            why <- analyse(j)
            if(is.null(why)) c("OK","-") else c("NO_RESULT",why)
          },error=function(e)c("FAIL2",clean(conditionMessage(e))))
          tab(data.frame(comparison=j$comparison,status=outcome[1],detail=outcome[2]),"status.tsv",TRUE)
        }
        """;
}
