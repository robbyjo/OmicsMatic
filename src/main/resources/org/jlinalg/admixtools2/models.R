run_f2 <- function(data) {
    a <- set_options(list(pref = data), bools = c("auto-only", "adjust-pseudohaploid", "afprod", "transitions", "transversions", "remove-na"),
                     nums = c("blgsize", "maxmiss", "minmaf", "maxmaf", "maxmem"))
    if (!is.null(o$populations)) a$pops <- ids(o$populations)
    if (identical(a$transitions, FALSE) && identical(a$transversions, FALSE)) fail("Both transitions and transversions are excluded")
    x <- do.call(admixtools::f2_from_geno, a)
    validate_blocks(x)
    if (!is.null(a$pops) && !setequal(a$pops, dimnames(x)[[1]])) fail("Original f2 blocks omitted a requested population")
    save_result(x, "f2-blocks.rds")
    table_out("populations", data.frame(index = seq_len(dim(x)[1]), population = dimnames(x)[[1]]))
    table_out("blocks", data.frame(index = seq_len(dim(x)[3]), block = dimnames(x)[[3]]))
    list(upstream_function = "f2_from_geno", populations = dim(x)[1], blocks = dim(x)[3])
}

run_rank <- function(data, adm) {
    left <- ids(o$left); right <- ids(o$right)
    if (adm) left <- setdiff(left, o$target)  # qpadm puts the target first itself.
    if (!length(left) || length(intersect(left, right)) || (adm && o$target %in% right)) fail("Source, target and right populations must be distinct and disjoint")
    if (!adm && length(left) < 2L || length(right) < 2L) fail("A rank test requires at least two left populations including target and two right populations")
    a <- set_options(list(data = data, left = left, right = right), bools = "constrained", nums = "fudge")
    if (!is.null(o$boot)) a$boot <- boot(o$boot)
    extended <- !adm && (isTRUE(bool(opt("allsnps", "false"))) || !is.null(o$blgsize) || !is.null(o[["auto-only"]]))
    if (adm || extended) {
        a <- set_options(a, bools = c("fudge-twice", "getcov", "return-f4", "allsnps", "auto-only"), nums = "blgsize")
        a["target"] <- list(if (adm) o$target else NULL)
        x <- do.call(admixtools::qpadm, a)
        fn <- if (adm) "qpadm" else "qpadm(target=NULL)"
    } else {
        x <- do.call(admixtools::qpwave, a)
        fn <- "qpwave"
    }
    fields(x$rankdrop, c("f4rank", "dof", "chisq", "p"), "rank tests")
    if (!any(is.finite(x$rankdrop$p) & is.finite(x$rankdrop$chisq))) fail("The original returned no finite rank test and P value")
    if (any(!is.finite(x$rankdrop$p))) note("Some original rank P values are unreportable. Inspect rankdrop.tsv and its degrees of freedom.")
    if (adm) {
        fields(x$weights, c("target", "left", "weight", "se"), "admixture weights")
        if (!identical(as.character(x$weights$left), left) || !all(x$weights$target == o$target) ||
            !all(is.finite(x$weights$weight))) fail("Original weights do not cover the requested target and sources with finite estimates")
        if (any(x$weights$weight < 0 | x$weights$weight > 1)) note("The original fitted a weight outside [0,1]. This model has infeasible admixture proportions.")
        if (any(!is.finite(x$weights$se))) note("Some original weight standard errors are unavailable. Treat the corresponding uncertainty as unreportable.")
    }
    for (n in intersect(c("weights", "rankdrop", "popdrop", "f4"), names(x))) table_out(n, x[[n]])
    save_result(x)
    list(upstream_function = fn, left = as.list(left), right = as.list(right), rank_tests = nrow(x$rankdrop))
}

graph_opts <- function(a) {
    a <- set_options(a, bools = "constrained", ints = "numstart", nums = c("diag", "diag-f3"))
    if (!is.null(o$lsqmode)) a$lsqmode <- lsq(o$lsqmode)
    a
}
validate_graph <- function(g) {
    t <- topology(g)
    if (!igraph::is_directed(t) || !igraph::is_dag(t) || !igraph::is_connected(t, mode = "weak") ||
        sum(igraph::degree(t, mode = "in") == 0) != 1L) fail("Expected one connected, rooted, directed acyclic admixture graph")
    t
}
run_graph <- function(data) {
    g <- read_graph(o$graph)
    validate_graph(g)
    a <- graph_opts(list(data = data, graph = g))
    a <- set_options(a, bools = c("allsnps", "return-fstats"), strs = "f3basepop", ints = "seed")
    x <- do.call(admixtools::qpgraph, a)
    if (length(x$score) != 1L || !is.finite(x$score)) fail("The original graph optimizer returned no finite score")
    fields(x$edges, c("from", "to", "weight"), "fitted graph edges")
    if (any(!is.finite(x$edges$weight))) fail("The original returned a nonfinite fitted graph edge")
    fields(x$f3, c("est", "fit"), "f3 fit")
    if (!any(is.finite(x$f3$est) & is.finite(x$f3$fit))) fail("No finite observed and fitted f3 comparisons")
    save_result(x)
    for (n in intersect(c("edges", "f3", "f4", "f2", "opt"), names(x))) table_out(n, x[[n]])
    score <- data.frame(score = x$score)
    if (!is.null(x$worst_residual)) score$worst_residual <- x$worst_residual
    table_out("score", score)
    list(upstream_function = "qpgraph", score = x$score, edges = nrow(x$edges), f3_rows = nrow(x$f3))
}

read_constraints <- function(path, pops) {
    if (is.null(path)) return(NULL)
    x <- read.delim(path, colClasses = "character", check.names = FALSE, quote = "", comment.char = "", na.strings = character())
    fields(x, c("pop", "min", "max"), "admixture constraints")
    if (anyDuplicated(x$pop) || any(!x$pop %in% pops)) fail("Every constraint must name a unique population present in the analysis")
    for (k in c("min", "max")) {
        text <- x[[k]]
        open <- text %in% c("", "NA")
        val <- suppressWarnings(as.numeric(text))
        if (any(is.na(val) & !open) || any(val < 0 | val != floor(val), na.rm = TRUE) ||
            (k == "min" && any(is.infinite(val)))) fail(paste("Invalid admixture constraint", k))
        val[open] <- NA_real_
        x[[k]] <- val
    }
    if (any(x$min > x$max, na.rm = TRUE)) fail("Minimum admixtures exceed maximum admixtures")
    x
}
run_search <- function(data) {
    pops <- ids(o$populations)
    blocks <- get_blocks(data, pops)
    if (!is.null(o[["init-graph"]])) {
        initial <- validate_graph(read_graph(o[["init-graph"]]))
        leaves <- admixtools::get_leafnames(initial)
        if (!all(leaves %in% dimnames(blocks)[[1]]) || (!is.null(pops) && !setequal(pops, leaves))) fail("Initial graph leaves disagree with search populations")
    } else {
        initial <- NULL
        leaves <- dimnames(blocks)[[1]]
    }
    if (!is.null(o$outpop) && !o$outpop %in% leaves) fail("The requested outgroup is absent from the graph populations")
    constraints <- read_constraints(o[["admix-constraints"]], leaves)
    a <- set_options(list(data = blocks), bools = "opt-worst-residual",
                     ints = c("numadmix", "max-admix", "numgraphs", "stop-gen", "stop-gen2", "plusminus-generations"),
                     nums = c("stop-score", "stop-sec", "reject-f4z"), strs = "outpop")
    if (!is.null(initial)) a$initgraph <- initial
    if (!is.null(constraints)) a$admix_constraints <- constraints
    reps <- int(opt("replicates", 1))
    fits <- streams <- edges <- vector("list", reps)
    best <- Inf
    best_graph <- best_edges <- NULL
    best_rep <- best_model <- NA_integer_
    for (r in seq_len(reps)) {
        raw <- do.call(admixtools::find_graphs, a)
        fields(raw, c("generation", "graph", "edges", "score", "hash"), "graph search")
        ok <- vapply(raw$graph, function(g) admixtools::satisfies_numadmix(g, constraints), logical(1))
        tab <- raw[, setdiff(names(raw), c("graph", "edges")), drop = FALSE]
        streams[[r]] <- cbind(data.frame(replicate = r, model = seq_len(nrow(raw))), tab, constraints_satisfied = ok)
        edges[[r]] <- do.call(rbind, lapply(seq_len(nrow(raw)), function(i)
            cbind(data.frame(replicate = r, model = i), as.data.frame(raw$edges[[i]]))))
        fits[[r]] <- raw
        good <- which(ok & is.finite(raw$score))
        if (length(good)) {
            i <- good[which.min(raw$score[good])]
            if (raw$score[i] < best) {
                best <- raw$score[i]; best_rep <- r; best_model <- i; best_graph <- raw$graph[[i]]; best_edges <- raw$edges[[i]]
            }
        }
    }
    if (is.null(best_graph)) fail("No finite returned graph satisfies the requested source population constraints")
    allmodels <- do.call(rbind, streams)
    if (any(!allmodels$constraints_satisfied)) note("The original search retained candidate graphs outside the requested constraints. models.tsv marks them. best-graph.rds contains the lowest-scoring eligible graph.")
    if (any(!is.finite(allmodels$score))) note("The original search retained a nonfinite candidate score. Inspect models.tsv.")
    save_result(if (reps == 1L) fits[[1]] else fits)
    save_result(best_graph, "best-graph.rds")
    table_out("models", allmodels); table_out("edges", do.call(rbind, edges)); table_out("best-edges", best_edges)
    list(upstream_function = "find_graphs", search_replicates = reps, models = nrow(allmodels),
         eligible_models = sum(allmodels$constraints_satisfied & is.finite(allmodels$score)),
         best_replicate = best_rep, best_model = best_model, best_score = best)
}

run_compare <- function(data) {
    graphs <- lapply(c(o$graph, o$graph2), read_graph)
    leaves <- lapply(graphs, function(g) as.character(admixtools::get_leafnames(validate_graph(g))))
    if (!setequal(leaves[[1]], leaves[[2]])) fail("Paired graph fits require identical population leaves")
    blocks <- get_blocks(data)
    if (!all(leaves[[1]] %in% dimnames(blocks)[[1]])) fail("Graph population is unavailable in the f2 blocks")
    a <- graph_opts(list(f2_blocks = blocks, graphlist = graphs, nboot = int(o$nboot), verbose = FALSE))
    fits <- do.call(admixtools::qpgraph_resample_multi, a)
    if (length(fits) != 2L) fail("Paired source graph resampling did not return both models")
    for (x in fits) {
        fields(x, c("id", "score", "score_test"), "bootstrap scores")
        if (!identical(as.integer(x$id), seq_len(a$nboot))) fail("Missing or misordered original bootstrap replicates")
    }
    scores <- data.frame(replicate = fits[[1]]$id, score1 = fits[[1]]$score, score2 = fits[[2]]$score,
                         score_test1 = fits[[1]]$score_test, score_test2 = fits[[2]]$score_test)
    score_type <- opt("score-type", "test")
    v1 <- if (score_type == "test") scores$score_test1 else scores$score1
    v2 <- if (score_type == "test") scores$score_test2 else scores$score2
    if (!all(is.finite(v1) & is.finite(v2))) fail("At least one selected paired bootstrap score is unavailable. Inspect the original warnings or use a better supported graph/data design")
    cmp <- admixtools::compare_fits(v1, v2)
    if (length(cmp$p_emp) != 1L || !is.finite(cmp$p_emp)) fail("The source returned no finite paired empirical P value")
    if (all(v1 == v2)) note("The paired graph scores are identical. The original reports its empirical P floor for ties. This value gives no evidence to prefer either model.")
    if (any(!is.finite(unlist(cmp)))) note("Some source comparison statistics are nonfinite. Inspect each estimate and its bootstrap support.")
    table_out("comparison", as.data.frame(cmp)); table_out("paired-scores", scores)
    save_result(list(comparison = cmp, fits = fits))
    list(upstream_function = "qpgraph_resample_multi + compare_fits", nboot = a$nboot, score_type = score_type)
}
