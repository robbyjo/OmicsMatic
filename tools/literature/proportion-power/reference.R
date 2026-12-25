# SPDX-License-Identifier: GPL-3.0-or-later
# Rscript reference.R NEW_DIR
# Generate independent, synthetic CLI inputs and results with CRAN pwr 1.3-0.
argv <- commandArgs(trailingOnly = TRUE)
if (length(argv) != 1L || !nzchar(argv[1]) || file.exists(argv[1])) {
    stop("Usage: Rscript reference.R NEW_DIR (destination must not exist)")
}
if (!requireNamespace("pwr", quietly = TRUE) || packageVersion("pwr") != "1.3-0") {
    stop("Install pwr 1.3-0 in the R library before generating the reference")
}

fields <- c("n", "n1", "n2", "N", "d", "h", "r", "k", "f", "u", "v", "f2", "w", "df",
            "power", "sig.level", "alternative", "type", "p1", "p2", "P0", "P1", "P",
            "test.family", "size")
# write.table() normally formats numbers using fewer significant digits.
encode <- function(x) {
    if (is.null(x)) return("NA")
    if (is.character(x)) return(x)
    if (is.matrix(x)) return(paste(apply(x, 1L, encode), collapse = ";"))
    stopifnot(is.numeric(x), all(is.finite(x)))
    paste(sprintf("%.17g", x), collapse = ",")
}

record <- function(test, args, solved, value, power = NULL, recomputed = NULL,
                   rounded = NULL, rounded.power = NULL) {
    stopifnot(all(names(args) %in% fields))
    input <- setNames(rep("", length(fields)), fields)
    input[names(args)] <- vapply(args, encode, character(1))
    result <- c(solved = solved, value = encode(value), power = encode(power),
                recomputed_power = encode(recomputed), ceiling = encode(rounded),
                ceiling_power = encode(rounded.power))
    list(design = c(test = test, input), expected = c(test = test, result))
}

probe <- function(test, solved = "power", ...) {
    fn <- getExportedValue("pwr", paste0("pwr.", test, ".test"))
    args <- list(...)
    stopifnot(!solved %in% names(args))
    # Omitted significance defaults to .05. Only an explicit NULL requests its inverse.
    if (solved == "sig.level") args["sig.level"] <- list(NULL)
    fit <- do.call(fn, args)
    value <- fit[[solved]]
    stopifnot(length(value) == 1L, is.finite(value))
    forward <- args
    if (solved != "power") forward[[solved]] <- value
    forward$power <- NULL
    recomputed <- do.call(fn, forward)$power
    rounded <- rounded.power <- NULL
    if (solved %in% c("n", "n1", "n2", "N", "k")) {
        rounded <- ceiling(value)
        forward[[solved]] <- rounded
        rounded.power <- do.call(fn, forward)$power
    }
    record(test, args, solved, value, fit$power, recomputed, rounded, rounded.power)
}

effect <- function(test, ...) {
    args <- list(...)
    fn <- getExportedValue("pwr", test)
    if (test == "cohen.ES") {
        value <- fn(test = args$test.family, size = args$size)$effect.size
    } else {
        value <- do.call(fn, args)
    }
    record(test, args, "effect.size", value)
}

cases <- list(
    probe("p", n = 60, h = -.3, alternative = "less"),
    probe("p", n = 45, h = .29, alternative = "two.sided"),
    probe("p", "n", h = .34, power = .82),
    probe("p", "h", n = 65, power = .7, alternative = "less"),
    probe("p", "sig.level", n = 60, h = .3, power = .6),

    probe("2p", n = 48, h = .4),
    probe("2p", n = 61, h = -.45, alternative = "less"),
    probe("2p", "n", h = .31, power = .8),
    probe("2p", "h", n = 83, power = .8, alternative = "greater"),
    probe("2p", "sig.level", n = 74, h = .4, power = .75),

    probe("2p2n", n1 = 37, n2 = 82, h = .6, alternative = "greater", sig.level = .01),
    probe("2p2n", n1 = 45, n2 = 98, h = -.5),
    probe("2p2n", "n1", h = -.5, n2 = 98, power = .8, alternative = "less"),
    probe("2p2n", "n2", h = .55, n1 = 120, power = .8),
    probe("2p2n", "h", n1 = 80, n2 = 65, power = .8),
    probe("2p2n", "sig.level", n1 = 70, n2 = 98, h = .4, power = .7),

    probe("norm", n = 30, d = -.25),
    probe("norm", n = 48, d = .35, alternative = "greater"),
    probe("norm", "n", d = .32, power = .8),
    probe("norm", "d", n = 50, power = .9, alternative = "less"),
    probe("norm", "sig.level", n = 75, d = .3, power = .8),

    probe("t", n = 30, d = .45, type = "two.sample"),
    probe("t", n = 30, d = .45, type = "paired"),
    probe("t", n = 30, d = -.45, type = "one.sample", alternative = "less"),
    probe("t", "n", d = .4, power = .85, type = "paired"),
    probe("t", "d", n = 40, power = .8, alternative = "greater"),
    probe("t", "sig.level", n = 40, d = .5, power = .7),

    probe("t2n", n1 = 25, n2 = 40, d = .5),
    probe("t2n", n1 = 41, n2 = 60, d = -.35, alternative = "less"),
    probe("t2n", "n1", d = .42, n2 = 124, power = .8),
    probe("t2n", "n2", d = .58, n1 = 65, power = .85, alternative = "greater"),
    probe("t2n", "d", n1 = 45, n2 = 75, power = .8, alternative = "less"),
    probe("t2n", "sig.level", n1 = 50, n2 = 75, d = .5, power = .75),

    probe("r", n = 50, r = -.28, alternative = "less"),
    probe("r", n = 33, r = .3),
    probe("r", "n", r = .32, power = .77, alternative = "greater"),
    probe("r", "r", n = 50, power = .8, alternative = "less"),
    probe("r", "sig.level", n = 75, r = .3, power = .75),

    probe("anova", k = 4, n = 15, f = .25),
    probe("anova", "k", n = 30, f = .25, power = .75),
    probe("anova", "n", k = 3, f = .25, power = .8),
    probe("anova", "f", k = 4, n = 30, power = .8),
    probe("anova", "sig.level", k = 4, n = 40, f = .25, power = .75),

    probe("f2", u = 3, v = 80, f2 = .12),
    probe("f2", "u", v = 80, f2 = .12, power = .7),
    probe("f2", "v", u = 4, f2 = .15, power = .9),
    probe("f2", "f2", u = 3, v = 80, power = .8),
    probe("f2", "sig.level", u = 3, v = 80, f2 = .12, power = .7),

    # pwr.chisq.test requires fixed df and has no df inversion branch.
    probe("chisq", N = 135, df = 4, w = .33),
    probe("chisq", "N", df = 4, w = .3, power = .9),
    probe("chisq", "w", N = 125, df = 4, power = .8),
    probe("chisq", "sig.level", N = 125, df = 4, w = .3, power = .8),

    effect("ES.h", p1 = .15, p2 = .42),
    effect("ES.h", p1 = .42, p2 = .15),
    effect("ES.w1", P0 = rep(.25, 4L), P1 = c(.1, .2, .3, .4)),
    effect("ES.w2", P = rbind(c(.1, .2, .05), c(.15, .4, .1)))
)
for (family in c("p", "t", "r", "anov", "chisq", "f2")) {
    for (size in c("small", "medium", "large")) {
        cases[[length(cases) + 1L]] <- effect("cohen.ES", test.family = family, size = size)
    }
}

if (!dir.create(argv[1], recursive = TRUE)) stop("Could not create new output directory")
write_cases <- function(key, file) {
    rows <- do.call(rbind, lapply(cases, "[[", key))
    rows <- cbind(id = sprintf("D%03d", seq_along(cases)), rows)
    write.table(rows, file.path(argv[1], file), sep = "\t", quote = FALSE, row.names = FALSE)
}
write_cases("design", "designs.tsv")
write_cases("expected", "power-ref.tsv")
