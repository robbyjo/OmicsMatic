# SPDX-License-Identifier: GPL-3.0-or-later
scdist_skip <- function(message) {
  stop(structure(list(message=message, call=NULL), class=c("scdist_missing","error","condition")))
}

ids <- function(x, what) {
  if (!length(x) || anyNA(x) || any(!nzchar(x)) || anyDuplicated(x) || any(grepl("[\t\r\n]", x)))
    stop(what, " must be nonempty and unique")
  x
}

table_input <- function(path, first, numeric_values=FALSE) {
  header <- strsplit(readLines(path, n=1L, warn=FALSE), "\t", fixed=TRUE)[[1L]]
  ids(header, paste("Column names in", basename(path)))
  if (length(header) < 2L || header[1L] != first)
    stop("Expected first column ", first, " followed by named columns in ", basename(path))
  types <- c("character", rep(if (numeric_values) "numeric" else "character", length(header)-1L))
  tab <- read.delim(path, check.names=FALSE, row.names=NULL, colClasses=types, quote="",
                    na.strings=character(), comment.char="", fill=FALSE, stringsAsFactors=FALSE)
  if (!identical(names(tab),header)) stop("Inconsistent column counts in ", basename(path))
  ids(tab[[1L]], paste(first, "IDs in", basename(path)))
  tab
}

number <- function(x, name) {
  v <- suppressWarnings(as.numeric(x))
  if (any(!is.finite(v))) stop("Expected a finite number for ", name)
  v
}

columns <- function(s) {
  if (!nzchar(s)) return(character())
  ids(trimws(strsplit(s, ",", fixed=TRUE)[[1L]]), "Requested metadata columns")
}

write_tsv <- function(x, path) {
  write.table(x, path, sep="\t", quote=FALSE, row.names=FALSE, na="NA")
}

prepare <- function(a) {
  if (a[19] == "rds") {
    expr <- readRDS(a[3])
    sparse <- methods::is(expr,"sparseMatrix") && methods::is(expr,"dMatrix")
    if (!(is.matrix(expr) && is.numeric(expr)) && !sparse)
      stop("Use a trusted numeric matrix or numeric sparse Matrix RDS")
    cells <- ids(colnames(expr),"Expression RDS cell names")
    genes <- ids(rownames(expr),"Expression RDS gene names")
    values <- if (sparse) methods::slot(expr,"x") else expr
    if (length(values) && !all(is.finite(range(values)))) stop("Expression contains a missing or nonfinite normalized value")
  } else {
    e <- table_input(a[3], "gene", TRUE)
    cells <- names(e)[-1L]
    genes <- e$gene
    expr <- as.matrix(e[-1L])
    rm(e)
    rownames(expr) <- genes
    if (any(!is.finite(expr))) stop("Expression contains a missing or nonfinite normalized value")
  }
  meta <- table_input(a[4], "cell")
  if (!setequal(cells,meta$cell)) stop("Expression and metadata must contain exactly the same cell IDs")
  meta <- meta[match(cells,meta$cell), , drop=FALSE]
  cond <- a[5]
  cluster <- a[6]
  cov <- columns(a[7])
  random <- columns(a[8])
  categorical <- columns(a[9])
  ids(c(cond,cluster,cov,random), "Condition, cluster and requested effects")
  if (!all(c(cond,cluster,cov,random) %in% names(meta)[-1L])) stop("Missing a requested metadata column")
  if (!all(categorical %in% cov)) stop("--categorical requires a column listed in --covariates")
  selected <- c(cond,cov,random,cluster)
  if (any(vapply(meta[selected], function(x) anyNA(x) || any(!nzchar(trimws(x))), logical(1))))
    stop("Condition, cluster and selected effects require complete metadata")
  d <- as.integer(a[12])
  if (d >= length(genes)) stop("--pcs must be less than the number of genes")
  design <- data.frame(row.names=cells)
  if (a[11] == "numeric") {
    design$scdist_condition <- number(meta[[cond]],cond)
    if (length(unique(design$scdist_condition)) < 2L) stop("Numeric condition must vary")
  } else {
    v <- factor(meta[[cond]])
    if (nlevels(v) < 2L) stop("Categorical condition must have at least two observed levels")
    if (nlevels(v) > 2L) warning("Condition has more than two levels. scDist 1.1.5 uses fitted coefficient 2 for each PC. Check the reference and sampled factor levels in each cluster.")
    if (nzchar(a[10])) {
      if (!a[10] %in% levels(v)) stop("--reference is absent from the observed condition levels")
      v <- relevel(v, a[10])
    }
    design$scdist_condition <- v
  }
  fixed <- "scdist_condition"
  random_names <- character()
  for (j in seq_along(cov)) {
    name <- paste0("scdist_cov", j)
    v <- meta[[cov[j]]]
    parsed <- suppressWarnings(as.numeric(v))
    if (cov[j] %in% categorical || all(is.na(parsed))) {
      design[[name]] <- factor(v)
    } else {
      design[[name]] <- number(v,cov[j])
    }
    fixed <- c(fixed,name)
  }
  for (j in seq_along(random)) {
    name <- paste0("scdist_random",j)
    design[[name]] <- factor(meta[[random[j]]])
    random_names <- c(random_names,name)
  }
  design$scdist_cluster <- as.character(meta[[cluster]])
  weights <- NULL
  if (nzchar(a[15])) {
    w <- table_input(a[15],"gene",TRUE)
    if (!identical(names(w),c("gene","weight")) || !setequal(genes,w$gene))
      stop("Weights must have columns gene and weight and match every expression gene ID")
    weights <- number(w$weight[match(genes,w$gene)],"gene weight")
    if (any(weights < 0)) stop("Gene weights must be nonnegative")
  }
  names_used <- c(fixed,random_names,"scdist_cluster")
  map <- data.frame(column=selected, internal=names_used,
                    role=c("condition",rep("covariate",length(cov)),rep("random_intercept",length(random)),"cluster"),
                    type=vapply(design[names_used],function(x) class(x)[1L],character(1)),
                    reference=vapply(design[names_used],function(x) if (is.factor(x)) levels(x)[1L] else "",character(1)))
  list(args=list(normalized_counts=expr, meta.data=design, fixed.effects=fixed,
                 random.effects=random_names, clusters="scdist_cluster", d=d, truncate=a[14]=="true",
                 min.count.per.cell=as.integer(a[13]), weights=weights),
       seed=as.integer(a[16]),loadings=a[17]=="true",cell_ids=cells, design=map)
}

fit <- function(spec,outdir) {
  result <- do.call(scDist::scDist,spec$args)
  saveRDS(result,file.path(outdir,"fit.rds"))
  clusters <- names(result$vals)
  if (is.null(clusters)) clusters <- character()
  fields <- c("D.post.med","D.post.lb","D.post.ub","p.sum","p.max","D.hat","D.se","W")
  output <- data.frame(cluster=clusters, stringsAsFactors=FALSE)
  for (f in fields) output[[f]] <- vapply(result$vals,function(x) as.numeric(x[[f]]),numeric(1))
  write_tsv(output,file.path(outdir,"results.tsv"))
  comp <- data.frame(cluster=character(),pc=integer(),beta=numeric(),se=numeric(),df=numeric())
  genepath <- file.path(outdir,"genes.tsv")
  write_tsv(data.frame(cluster=character(),gene=character(),beta.hat=numeric()),genepath)
  copath <- file.path(outdir,"components.tsv")
  write_tsv(comp,copath)
  ldpath <- file.path(outdir,"loadings.tsv")
  if (spec$loadings) write_tsv(data.frame(cluster=character(),gene=character(),pc=integer(),loading=numeric()),ldpath)
  for (cl in clusters) {
    v <- result$vals[[cl]]
    gene_effects <- data.frame(cluster=cl,gene=result$gene.names,beta.hat=as.numeric(v$beta.hat))
    write.table(gene_effects,genepath,sep="\t",quote=FALSE,row.names=FALSE,col.names=FALSE,append=TRUE)
    pcs <- seq_along(v$beta)
    comp <- data.frame(cluster=cl, pc=pcs, beta=v$beta,se=v$beta_sd,df=v$dfs)
    write.table(comp,copath,sep="\t",quote=FALSE,row.names=FALSE,col.names=FALSE,append=TRUE)
    if (spec$loadings) {
      genes <- result$gene.names
      if (nrow(v$loadings) != length(genes)) stop("Source loading dimensions do not match gene names")
      for (j in pcs) {
        rows <- data.frame(cluster=cl,gene=genes,pc=j,loading=v$loadings[,j])
        write.table(rows,ldpath,sep="\t",quote=FALSE,row.names=FALSE,col.names=FALSE,append=TRUE)
      }
    }
  }
  metadata <- spec$args$meta.data
  counts <- table(metadata[[spec$args$clusters]])
  labels <- names(counts)
  state <- ifelse(labels %in% clusters, "fitted",ifelse(counts<max(spec$args$d,spec$args$min.count.per.cell),
                                                      "below_minimum_cells","skipped_by_source"))
  write_tsv(data.frame(cluster=labels,cells=as.integer(counts),status=as.character(state)),
            file.path(outdir,"cluster-status.tsv"))
  if (any(state!="fitted"))
    warning(sum(state!="fitted"), " cluster(s) omitted by scDist. See cluster-status.tsv and original.log.")
}

main <- function() {
  a <- commandArgs(trailingOnly=TRUE)
  stopifnot(length(a)==19L)
  if (nzchar(a[2])) .libPaths(c(a[2],.libPaths()))
  pkg <- tryCatch({loadNamespace("scDist"); as.character(packageVersion("scDist"))},
                  error=function(e) scdist_skip(paste("Unable to load scDist.",conditionMessage(e))))
  if (pkg != "1.1.5") scdist_skip(paste("Expected scDist 1.1.5 but loaded",pkg))
  options(digits=17,contrasts=c("contr.treatment","contr.poly"))
  spec <- prepare(a)
  dir <- a[18]
  write_tsv(spec$design,file.path(dir,"design.tsv"))
  versions <- vapply(c("scDist","ashr","irlba","lmerTest","lme4","Seurat"),function(p) as.character(packageVersion(p)),"")
  settings <- c(R=R.version.string,versions,mode=a[1],seed=a[16],pcs=a[12],min_cells=a[13],truncate=a[14],
                weights=as.character(!is.null(spec$args$weights)),cells=length(spec$cell_ids),
                genes=nrow(spec$args$normalized_counts),expression_format=a[19],rng="Mersenne-Twister/Inversion/Rejection")
  write_tsv(data.frame(key=names(settings),value=unname(settings)),file.path(dir,"settings.tsv"))
  RNGkind("Mersenne-Twister","Inversion","Rejection")
  if (a[1]=="compare-original") {
    source("compare-original.R",local=TRUE)
    set.seed(spec$seed)
    run_comparison(spec,dir)
  } else {
    set.seed(spec$seed)
    fit(spec,dir)
  }
}

a <- commandArgs(trailingOnly=TRUE)
tryCatch(withCallingHandlers(main(), warning=function(w) {
  what <- gsub("[\r\n]+"," ",conditionMessage(w))
  cat(what,"\n",file=file.path(a[18],"source-warnings.txt"),append=TRUE,sep="")
  message("scDist warning: ",what)
  invokeRestart("muffleWarning")
}), scdist_missing=function(e) {
  message("SKIP3. ",conditionMessage(e)); quit(status=3)
}, error=function(e) {
  message("FAIL2. ",gsub("[\r\n]+"," ",conditionMessage(e))); quit(status=2)
})
