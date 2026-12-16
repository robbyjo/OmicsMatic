# HyPrColoc 1.0, exact published source tag f0ad019. Run on NATIVE-prepare.py outputs.
args <- commandArgs(TRUE)
stopifnot(length(args) == 1L)
suppressPackageStartupMessages(library(hyprcoloc))
stopifnot(as.character(packageVersion("hyprcoloc")) == "1.0")
options(digits=17)
fmt <- function(x) ifelse(is.na(x), "NA", sprintf("%.17g",x))
write_tab <- function(x,file) write.table(x,file,sep="\t",quote=FALSE,row.names=FALSE,na="NA")
# The release's simulated 10-trait demonstration also tests repeated partitioning.
demo <- file.path(args[1],"package-example")
if (!dir.exists(demo)) {
  dir.create(demo)
  b <- hyprcoloc::test.betas
  se <- hyprcoloc::test.ses
  colnames(b) <- colnames(se) <- paste0("T",seq_len(ncol(b)))
  write_tab(data.frame(variant=rownames(b),apply(b,2,fmt),check.names=FALSE),file.path(demo,"betas.tsv"))
  write_tab(data.frame(variant=rownames(b),apply(se,2,fmt),check.names=FALSE),file.path(demo,"ses.tsv"))
  write_tab(data.frame(branch_bound=TRUE,uniform_priors=FALSE,prior_1=1e-4,prior_2=.98,threshold=.5),
            file.path(demo,"settings.tsv"))
}
for (d in list.dirs(args[1], recursive=FALSE)) {
  b <- as.matrix(read.delim(file.path(d,"betas.tsv"),row.names=1,check.names=FALSE))
  se <- as.matrix(read.delim(file.path(d,"ses.tsv"),row.names=1,check.names=FALSE))
  o <- read.delim(file.path(d,"settings.tsv"))
  binary <- basename(d)!="package-example"
  width <- if (binary) .2 else .15
  result <- hyprcoloc::hyprcoloc(b,se,binary.outcomes=rep(as.integer(binary),ncol(b)),trait.names=colnames(b),
      snp.id=rownames(b),bb.alg=o$branch_bound,uniform.priors=o$uniform_priors,
      prior.1=o$prior_1,prior.2=o$prior_2,reg.thresh=o$threshold,align.thresh=o$threshold,snpscores=TRUE)
  df <- result$results
  if (is.null(df$iteration)) df$iteration <- seq_len(nrow(df))
  write_tab(df,file.path(d,"stock-results.tsv"))
  raw <- data.frame(iteration=integer(),regional=numeric(),alignment=numeric(),posterior=numeric())
  scores <- data.frame(iteration=integer(),variant=character(),probability=character())
  for (i in seq_len(nrow(df))) {
    if (df$traits[i]=="None") next
    traits <- strsplit(df$traits[i],", ",fixed=TRUE)[[1]]
    zsq <- (b[,traits,drop=FALSE]/se[,traits,drop=FALSE])^2
    wsq <- 1/(1+(width/se[,traits,drop=FALSE])^2)
    fixed <- hyprcoloc::rapid.hyprcoloc(zsq,wsq,o$prior_1,o$prior_2,o$uniform_priors)
    align <- hyprcoloc::rapid.align(zsq,wsq,o$prior_1,o$prior_2,o$uniform_priors)
    raw <- rbind(raw,data.frame(iteration=i,regional=fmt(fixed[[1]]),alignment=fmt(align[[1]]),posterior=fmt(fixed[[2]])))
    # Public function returns a list for clustering and a vector for fixed-set fits.
    actual <- if (o$branch_bound) result$snpscores[[i]] else result$snpscores
    stopifnot(isTRUE(all.equal(as.numeric(actual),as.numeric(fixed[[4]]),tolerance=1e-14)))
    scores <- rbind(scores,data.frame(iteration=i,variant=rownames(b),probability=fmt(actual)))
  }
  write_tab(raw,file.path(d,"stock-full-precision.tsv"))
  write_tab(scores,file.path(d,"stock-scores.tsv"))
  cat(basename(d),nrow(df),nrow(scores),"\n")
}
