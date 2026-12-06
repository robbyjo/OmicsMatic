# Typed study inputs and original-package sampling.
read_tsv <- function(path) {
  tab <- read.delim(path, header = TRUE, sep = "\t", quote = "", comment.char = "",
                    na.strings = character(), colClasses = "character", check.names = FALSE,
                    stringsAsFactors = FALSE, fill = FALSE, row.names = NULL, blank.lines.skip = FALSE)
  if (!nrow(tab) || any(!nzchar(names(tab))) || anyDuplicated(names(tab))) stop("Invalid TSV header or no rows: ", path)
  tab
}
ids <- function(x, name) {
  if (!length(x) || anyNA(x) || any(!nzchar(trimws(x))) || anyDuplicated(x)) stop("Provide nonempty unique ", name)
  x
}
header <- function(tab, expected) {
  if (!identical(names(tab), expected)) stop("Expected tab-separated header: ", paste(expected, collapse = ", "))
}
labels_from <- function(path, key) {
  tab <- read_tsv(path)
  header(tab, key)
  ids(tab[[key]], key)
}
numbers <- function(x, key, minimum, maximum = Inf, whole = FALSE) {
  v <- suppressWarnings(as.numeric(x))
  if (any(!is.finite(v)) || any(v < minimum | v > maximum) || (whole && any(v != trunc(v))))
    stop("Invalid numeric value in ", key)
  v
}
scalar <- function(key, default, lower, upper = Inf, open = FALSE) {
  v <- numbers(settings(key, default), key, lower, upper)
  if (open && (v == lower || v == upper)) stop(key, " must be strictly inside its permitted interval")
  v
}
integer_opt <- function(key, default, lower = 1) {
  as.integer(numbers(settings(key, default), key, lower, .Machine$integer.max, TRUE))
}
intvec <- function(x, key, lower) as.integer(numbers(x, key, lower, .Machine$integer.max, TRUE))
matrix_input <- function(tab, first, whole) {
  if (names(tab)[1] != first || ncol(tab) < 3) stop("Expected ", first, " and at least two category columns")
  ids(tab[[1]], first)
  mat <- matrix(numbers(as.matrix(tab[-1]), first, 0,
                  if (whole) .Machine$integer.max else 1, whole),
                nrow = nrow(tab), dimnames = list(tab[[1]], names(tab)[-1]))
  if (whole && (any(rowSums(mat) > .Machine$integer.max) || sum(mat) > .Machine$integer.max))
    stop("Counts exceed the original sampler's signed integer range")
  mat
}
matches_data <- function(state, index, counts) {
  all(vapply(seq_along(index), function(i) {
    obs <- dp(state)[[index[i]]]@datass
    length(obs) == sum(counts[i, ]) && all(tabulate(obs, ncol(counts)) == counts[i, ])
  }, logical(1)))
}
attach_counts <- function(state, index, counts) {
  # hdp_setdata simplifies its internal list to a matrix when all row totals agree.
  # One temporary held-out DP of a different size keeps R's list representation.
  # Copy only the original observed DP slots back. The temporary DP never enters the sampler.
  if (length(unique(rowSums(counts))) == 1L) {
    temp <- hdp_adddp(state, 1L, 1L, 1L)
    sentinel <- numeric(ncol(counts))
    if (sum(counts[1, ]) == 0) sentinel[1] <- 1
    extra <- rbind(counts, sentinel)
    temp <- hdp_setdata(temp, c(index, numdp(temp)), as.data.frame(extra, check.names = FALSE))
    state@dp[index] <- dp(temp)[index]
    validObject(state)
  } else {
    state <- hdp_setdata(state, index, as.data.frame(counts, check.names = FALSE))
  }
  if (!matches_data(state, index, counts)) stop("Original hdp_setdata changed per-node category observations")
  state
}
build_state <- function() {
  counts <- matrix_input(read_tsv(opt$counts), "sample", TRUE)
  nodes <- read_tsv(opt$nodes)
  header(nodes, c("node", "parent", "cp"))
  node <- ids(nodes$node, "node names")
  if ("." %in% node || nodes$parent[1] != "." || any(nodes$parent[-1] == "."))
    stop("Use one root in the first row with parent .")
  parent <- match(nodes$parent, node)
  parent[1] <- 0L
  if (anyNA(parent) || any(parent >= seq_along(node))) stop("Each parent must precede its child in --nodes")
  index <- match(rownames(counts), node)
  if (anyNA(index)) stop("Every sample in --counts needs a named node")
  cp <- intvec(nodes$cp, "cp", 1)
  if (length(unique(cp)) != max(cp)) stop("Concentration groups must be consecutively numbered from 1")
  nch <- ncol(counts)
  hh <- rep(scalar("hh", 1, 0, Inf, TRUE), nch)
  a <- scalar("alphaa", 1, 0, Inf, TRUE)
  b <- scalar("alphab", 1, 0, Inf, TRUE)
  if (is.null(opt$priors)) {
    state <- hdp_init(parent, cp, hh, rep(a, max(cp)), rep(b, max(cp)))
    active <- seq_along(node)
  } else {
    prior <- matrix_input(read_tsv(opt$priors), "signature", FALSE)
    if (!identical(colnames(prior), colnames(counts))) stop("Prior and count category columns must match in order")
    if (any(abs(rowSums(prior) - 1) > 0.001)) stop("Every prior signature must sum to one within 0.001")
    if (nrow(prior) < 2) stop("hdp 0.1.5 uses diag(prior_pseudoc) and requires at least two prior signatures")
    weight <- integer_opt("prior-pseudocount", 1)
    rounded <- round(prior * weight)
    if (sum(rounded) + sum(counts) > .Machine$integer.max || any(rowSums(rounded) == 0))
      stop("Rounded prior counts must be positive per signature and within the integer sampler range")
    set.seed(integer_opt("prior-seed", 1, 0), kind = "Mersenne-Twister", normal.kind = "Inversion")
    if (getRversion() >= "4.2.0")
      unavailable("Select R 4.1 or earlier with hdp 0.1.5 for fresh prior fits. The original prior initializer passes a matrix to an incompatible R conditional. Saved-chain extraction also works with current R.")
    state <- hdp_prior_init(t(prior), rep(weight, nrow(prior)), hh, rep(a, 2), rep(b, 2))
    if (!matches_data(state, pseudoDP(state), rounded))
      stop("Original hdp_prior_init changed rounded pseudocounts. Use a verified original prior state or review the prior weights")
    offset <- numdp(state)
    state <- hdp_addconparam(state, rep(a, max(cp)), rep(b, max(cp)))
    state <- hdp_adddp(state, length(node), ifelse(parent == 0, 1L, parent + offset), cp + 2L)
    active <- seq_along(node) + offset
    index <- index + offset
    node <- ids(c("@prior-root", paste0("@prior:", rownames(prior)), node), "combined prior and study node names")
  }
  state <- attach_counts(state, index, counts)
  list(state = state, node = node, category = colnames(counts), active = active)
}
fit_chains <- function() {
  if (is.null(opt$state)) {
    model <- build_state()
  } else {
    state <- readRDS(opt$state)
    if (!is(state, "hdpState")) stop("--state requires an original hdpState RDS")
    validObject(state)
    category <- labels_from(opt$categories, "category")
    node <- labels_from(opt$nodes, "node")
    if (length(category) != numcateg(state) || length(node) != numdp(state))
      stop("Ordered labels must cover every category and DP in --state")
    active <- which(dpstate(state) == 0L)
    if (!length(active)) stop("The supplied state has no held-out DPs to activate independently")
    model <- list(state = state, node = node, category = category, active = active)
  }
  chain_spec <- read_tsv(opt$chains)
  header(chain_spec, c("chain", "activation_seed", "sampling_seed"))
  labels <- ids(chain_spec$chain, "chain labels")
  activate <- intvec(chain_spec$activation_seed, "activation_seed", 0)
  sample <- intvec(chain_spec$sampling_seed, "sampling_seed", 0)
  if (anyDuplicated(activate) || anyDuplicated(sample)) stop("Use different activation seeds and different sampling seeds across chains")
  burnin <- integer_opt("burnin", 1)
  draws <- integer_opt("draws", 1)
  space <- integer_opt("space", 1)
  if (as.double(burnin) + as.double(draws) * space > .Machine$integer.max) stop("Iteration count exceeds hdp's integer limit")
  initial <- integer_opt("initial-clusters", 1)
  cpiter <- integer_opt("cpiter", 1)
  out <- setNames(vector("list", length(labels)), labels)
  for (i in seq_along(out)) {
    activated <- dp_activate(model$state, model$active, initcc = initial, seed = activate[i])
    out[[i]] <- hdp_posterior(activated, burnin = burnin, n = draws, space = space, cpiter = cpiter, seed = sample[i])
  }
  list(chains = out, category = model$category, node = model$node)
}
check_chains <- function(ch, category, node) {
  if (!is.list(ch) || !length(ch) || !all(vapply(ch, is, logical(1), "hdpSampleChain")))
    stop("Expected an original hdpSampleChain, hdpSampleMulti, or list of original chains")
  first <- final_hdpState(ch[[1]])
  if (numcateg(first) != length(category) || numdp(first) != length(node))
    stop("Sidecar label count does not match the original number of categories or DP nodes")
  observed <- function(state) lapply(dp(state), function(n) tabulate(n@datass, numcateg(state)))
  ref <- observed(first)
  for (chain in ch) {
    validObject(chain)
    s <- final_hdpState(chain)
    if (!identical(ppindex(s), ppindex(first)) || !identical(cpindex(s), cpindex(first)) ||
        !identical(pseudoDP(s), pseudoDP(first)) || !identical(observed(s), ref) ||
        !identical(base_params(s), base_params(first)))
      stop("Chains do not describe the same DP hierarchy, base distribution and per-node observations")
  }
}
