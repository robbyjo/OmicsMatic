# Compare both published matched-distance tables against independent statistical counts.
args <- commandArgs(trailingOnly=TRUE)
if (length(args)!=3) stop("usage: study_counts.R AUTHOR_TABLE_ROOT COUNTS.tsv EXPECTED.tsv")
options(digits=17)
inputs <- list()
expected <- list()
keys <- c("Biosample","GTExTissue","method","distance_min","distance_max")
for (resolution in c("fine","coarse")) {
  base <- file.path(args[1],paste0(resolution,"_grained_analysis"))
  e <- read.delim(file.path(base,"allMatchedEnrichments.tsv"),check.names=FALSE)
  r <- read.delim(file.path(base,"allMatchedPredictionMetrics.tsv"),check.names=FALSE)
  key <- function(t) do.call(paste,c(t[keys],sep="|"))
  stopifnot(!anyDuplicated(key(e)), !anyDuplicated(key(r)), setequal(key(e),key(r)))
  r <- r[match(key(e),key(r)),]
  id <- paste(resolution,key(e),sep="|")
  x1 <- e$nVariantsOverlappingEnhancers; n1 <- e$nVariantsGTExTissue
  x2 <- e$nCommonVariantsOverlappingEnhancers; n2 <- e$nCommonVariants
  q_overlap <- r$nVariantGenePairsOverlappingEnhancers
  q_link <- r$nVariantsOverlappingEnhancersCorrectGene; q_total <- r$total.variants
  p_enr <- phyper(x1,n1,n2,x1+x2,lower.tail=FALSE)
  informative <- is.finite(p_enr) & e$p_adjust_enr>1E-280 & e$p_adjust_enr<1
  ratios <- e$p_adjust_enr[informative]/p_enr[informative]
  multiplicity <- unique(round(ratios))
  stopifnot(length(multiplicity)==1,max(abs(ratios/multiplicity-1))<1E-10)
  family_size <- rep(multiplicity,length(x1))
  check <- function(x,y,tolerance=1e-8) {
    stopifnot(identical(is.na(x),is.na(y)),identical(is.infinite(x),is.infinite(y)))
    finite <- is.finite(x)
    stopifnot(all(abs(x[finite]-y[finite])<=tolerance*pmax(1,abs(y[finite]))))
  }
  enr <- (x1/n1)/(x2/n2)
  se <- sqrt(((n1-x1)/x1)/n1)+((n2-x2)/x2)/n2
  ci_low <- exp(log(enr)-qnorm(.975)*se); ci_high <- exp(log(enr)+qnorm(.975)*se)
  check(enr,e$enrichment); check(se,e$SE_log_enr);check(ci_low,e$CI_enr_low);check(ci_high,e$CI_enr_high)
  check(pmin(1,p_enr*family_size),e$p_adjust_enr)
  check(q_overlap/q_total,r$recall.total);check(q_link/q_total,r$recall.linking);check(q_link/q_overlap,r$correctGene.ifOverlap)
  inputs[[resolution]] <- data.frame(id,x1,n1,x2,n2,q_overlap,q_link,q_total,family_size)
  expected[[resolution]] <- data.frame(id,enrichment=e$enrichment,CI_enr_low=e$CI_enr_low,CI_enr_high=e$CI_enr_high,
                                       SE_log_enr=e$SE_log_enr,p_enr,p_adjust_enr=e$p_adjust_enr,
                                       recall.total=r$recall.total,recall.linking=r$recall.linking,correctGene.ifOverlap=r$correctGene.ifOverlap)
  cat(resolution,nrow(e),"distance rows;",sum(informative),"unsaturated ratios;",multiplicity,"correction multiplicity\n")
}
write.table(do.call(rbind,inputs),args[2],sep="\t",quote=FALSE,row.names=FALSE,na="NA")
write.table(do.call(rbind,expected),args[3],sep="\t",quote=FALSE,row.names=FALSE,na="NA")
