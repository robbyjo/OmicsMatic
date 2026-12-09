# Cross-check P169 aggregate counts directly against the original DoRothEA R objects.
args <- commandArgs(trailingOnly = TRUE)
if (length(args) != 4L) stop("Supply the gene ledger, two human RDA objects, and the comparison JSON")
ledger <- read.delim(args[1], colClasses = "character", na.strings = character())
ledger <- ledger[ledger$query_set == "figure4", ]
query <- list(as_published = unique(ledger$published_gene_or_tf),
              resolved = unique(ledger$resolved_symbol[ledger$original_status != "not_found"]))
ref <- jsonlite::fromJSON(args[4], simplifyVector = FALSE)
stopifnot(length(query$as_published) == 208L, length(query$resolved) == 205L)
edges <- list()
checks <- 0L
verify <- function(x, reference) {
    stopifnot(setequal(names(x), names(reference)))
    for (field in names(x)) {
        if (!isTRUE(all.equal(as.numeric(x[[field]]), as.numeric(reference[[field]]), tolerance = 1e-12))) {
            stop(paste("Disagreement on", field))
        }
    }
    checks <<- checks + length(x)
}
for (i in 1:2) {
    context <- c("global", "pancancer")[i]
    env <- new.env()
    object <- load(args[i+1], envir = env)
    stopifnot(identical(object, c("dorothea_hs", "dorothea_hs_pancancer")[i]))
    d <- as.data.frame(env[[object]])
    d$id <- paste(d$tf, d$target, sep = "\t")
    stopifnot(!anyDuplicated(d$id), all(d$mor %in% c(-1, 1)))
    ranks <- match(d$confidence, LETTERS[1:5])
    stopifnot(!anyNA(ranks))
    by_grade <- table(factor(d$confidence, levels = LETTERS[1:5]))
    verify(as.list(by_grade), ref$contexts[[context]]$single_grade_rows)
    for (cut in 1:5) {
        grade <- LETTERS[cut]
        source <- d[ranks <= cut, ]
        target_level <- ref$contexts[[context]]$cumulative_cutoffs[[grade]]
        for (label in names(query)) {
            v <- query[[label]]
            tf <- source$tf %in% v
            target <- source$target %in% v
            s <- source[tf & target, ]
            regulators <- unique(source$tf[tf])
            targets <- unique(source$target[target])
            actual <- c(query_symbols = length(v), at_least_one_endpoint = sum(tf | target),
                        one_endpoint_only = sum(xor(tf, target)), both_endpoints = nrow(s),
                        positive_both = sum(s$mor > 0), negative_both = sum(s$mor < 0),
                        query_as_tf = length(regulators), query_as_target = length(targets),
                        query_in_either_role = length(union(regulators, targets)),
                        both_endpoint_nodes = length(union(s$tf, s$target)))
            verify(actual, target_level[[label]])
            edges[[paste(context, label, grade)]] <- s
        }
        a <- edges[[paste(context, "as_published", grade)]]$id
        b <- edges[[paste(context, "resolved", grade)]]$id
        delta <- c(both_endpoint_pairs_gained_by_resolution = length(setdiff(b, a)),
                   both_endpoint_pairs_lost_by_resolution = length(setdiff(a, b)))
        verify(delta, target_level[names(delta)])
    }
}
for (grade in LETTERS[1:5]) {
    a <- edges[[paste("global", "resolved", grade)]]
    b <- edges[[paste("pancancer", "resolved", grade)]]
    x <- merge(a, b, by = "id")
    common <- nrow(x)
    total <- length(union(a$id, b$id))
    actual <- c(shared_directed_pairs = common, union_directed_pairs = total, jaccard = common / total,
                unique_to_global = nrow(a) - common, unique_to_pancancer = nrow(b) - common,
                same_sign = sum(x$mor.x == x$mor.y), different_sign = sum(x$mor.x != x$mor.y),
                same_grade = sum(x$confidence.x == x$confidence.y))
    verify(actual, ref$cross_context_both_endpoints_on_resolved_query[[grade]])
}
cat(checks, "aggregate values agreed with the original R objects.\n")
