# Independently recover all source class-specific FaST-LMM, marginal and joint MoM estimates.
args <- commandArgs(trailingOnly=TRUE)
cases <- jsonlite::fromJSON(args[1],simplifyVector=FALSE)
dest <- args[2]
dir.create(dest,showWarnings=FALSE)
options(digits=17)
for (case in cases) {
  null <- read.delim(case$null,check.names=FALSE,colClasses=c(sample_id="character"))
  g <- read.delim(case$genotypes,check.names=FALSE,colClasses=c(sample_id="character"))
  variant <- read.delim(case$variants,check.names=FALSE,stringsAsFactors=FALSE)
  ids <- intersect(null$sample_id,g$sample_id)
  ix <- match(ids,null$sample_id)
  y <- if (case$trait=="binary") (null$phenotype-null$mu)/sqrt(null$mu*(1-null$mu)) else null$residual
  sig <- var(y); y <- y[ix]
  G <- as.matrix(g[match(ids,g$sample_id),-1,drop=FALSE])
  if (case$trait=="binary") G <- sqrt(null$mu[ix]*(1-null$mu[ix]))*G
  levels <- c("lof","missense","synonymous")
  matrices <- lapply(levels,function(a) {
    cols <- variant$variant[variant$annotation==a]
    if (!length(cols)) return(NULL)
    Matrix::Matrix(G[,cols,drop=FALSE],sparse=TRUE)
  })
  est <- lapply(matrices,function(m) if (is.null(m)) NULL else SAIGE:::estimate_group(m,y,sig))
  joint <- rep(NA_real_,3)
  if (all(lengths(est)>0)) joint <- SAIGE:::mom_estimator_joint(matrices[[1]],matrices[[2]],matrices[[3]],y)[1:3]
  out <- lapply(seq_along(levels),function(a) {
     e <- est[[a]]; empty <- is.null(e)
     tau <- if (empty) 0 else e$tau
     mom <- if (empty) NA_real_ else e$tau_mom[1]
     correction <- !is.na(joint[a]) && joint[a]>0 && mom>0
     data.frame(group=levels[a],n_variants=if(empty) 0 else ncol(matrices[[a]]),
        working_trace=if(empty) 0 else e$tr_GtG,delta=if(empty) NA_real_ else e$delta,
        tau_marginal_mom=mom,tau_joint_mom=joint[a],tau_ml=tau,
        tau_adj=if(correction) tau*joint[a]/mom else tau)
  })
  write.table(do.call(rbind,out),file.path(dest,paste0(case$name,".tsv")),sep="\t",quote=FALSE,row.names=FALSE)
}
