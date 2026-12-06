# Portable outputs using the original posterior matrices and original distribution accessors.
tsv <- function(x, con, head = TRUE) {
  write.table(x, file = con, quote = FALSE, row.names = FALSE, col.names = head,
              sep = "\t", na = "NaN", dec = ".")
}
write_tsv <- function(x, name) tsv(x, file.path(products, name))
export_diagnostics <- function(chain_list) {
  labels <- names(chain_list)
  if (is.null(labels)) labels <- as.character(seq_along(chain_list))
  ids(labels, "saved chain labels")
  info <- vector("list", length(labels))
  draws_out <- gzfile(file.path(products, "posterior-draws.tsv.gz"), "wt")
  on.exit(close(draws_out))
  lik_out <- gzfile(file.path(products, "likelihood.tsv.gz"), "wt")
  on.exit(close(lik_out), add = TRUE)
  for (i in seq_along(labels)) {
    ch <- chain_list[[i]]
    cfg <- hdp_settings(ch)
    state <- final_hdpState(ch)
    cp <- cp_values(ch)
    if (!identical(as.integer(dim(cp)), as.integer(c(cfg$n, numconparam(state)))))
      stop("Saved concentration parameter dimensions differ from the per-chain settings")
    colnames(cp) <- paste0("cp_", seq_len(ncol(cp)))
    tsv(data.frame(chain = labels[i], draw = seq_len(cfg$n), iteration = cfg$burnin + seq_len(cfg$n) * cfg$space,
          clusters = numcluster(ch), cp, check.names = FALSE), draws_out, i == 1)
    l <- lik(ch)
    tsv(data.frame(chain = labels[i], iteration = seq_along(l), log_likelihood = l), lik_out, i == 1)
    info[[i]] <- data.frame(chain = labels[i], activation_seed = activating_seed(state),
       sampling_seed = sampling_seed(ch), burnin = cfg$burnin, draws = cfg$n,
       space = cfg$space, cpiter = cfg$cpiter)
  }
  write_tsv(do.call(rbind, info), "chain-settings.tsv")
}
count_draws <- function(blocks, keys, key_header, axis, name) {
  con <- gzfile(file.path(products, name), "wt")
  on.exit(close(con))
  for (i in seq_along(blocks)) {
    x <- as.matrix(blocks[[i]])
    if (ncol(x) != length(axis)) stop("Unexpected posterior count dimensions in ", name)
    colnames(x) <- axis
    block <- data.frame(id = keys[i], draw = seq_len(nrow(x)), x, check.names = FALSE)
    names(block)[1] <- key_header
    tsv(block, con, i == 1)
  }
}
distributions <- function(distn, blocks, keys, axis, header, name) {
  means <- distn$mean
  if (nrow(means) != length(keys) || ncol(means) != length(axis)) stop("Unexpected mean dimensions in ", name)
  con <- file(file.path(products, name), "wt")
  on.exit(close(con))
  for (i in seq_along(keys)) {
    ci <- distn$cred.int[[i]]
    block <- as.matrix(blocks[[i]])
    valid <- colSums(!is.na(block / rowSums(block, na.rm = TRUE)))
    table <- data.frame(label = keys[i], axis = axis, valid_draws = valid, mean = means[i, ],
                        lower95 = ci[1, ], upper95 = ci[2, ], row.names = NULL, check.names = FALSE)
    names(table)[1:2] <- header
    tsv(table, con, i == 1)
  }
}
export_components <- function(x, category, node) {
  cat_counts <- comp_categ_counts(x)
  dp_counts <- comp_dp_counts(x)
  comp <- ids(names(cat_counts), "original component labels")
  if (comp[1] != "0" || length(comp) != numcomp(x) + 1 || length(dp_counts) != length(node))
    stop("Unexpected component or DP dimensions")
  count_draws(cat_counts, comp, "component", category, "category-counts.tsv.gz")
  count_draws(dp_counts, node, "dp", comp, "dp-counts.tsv.gz")
  distributions(comp_categ_distn(x), cat_counts, comp, category,
                c("component", "category"), "category-distributions.tsv")
  distributions(comp_dp_distn(x), dp_counts, node, comp,
                c("dp", "component"), "dp-distributions.tsv")
  write_tsv(data.frame(draws = nrow(cat_counts[[1]]), components = numcomp(x),
                       proportion_explained = prop.ex(x)), "summary.tsv")
}
