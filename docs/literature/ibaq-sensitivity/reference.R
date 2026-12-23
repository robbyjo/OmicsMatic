# SPDX-License-Identifier: GPL-3.0-or-later
# Independent P230 reference from the published iBAQ measurements.
setwd(commandArgs(trailingOnly = TRUE)[[1]])
options(digits = 17)
save_table <- function(x, name) {
    write.table(x, file.path("reference", paste0(name, ".tsv")),
                sep = "\t", quote = FALSE, row.names = FALSE)
}

src <- read.delim("input.tsv", check.names = FALSE, quote = "", na.strings = c("", "NA"),
                  colClasses = c("character", rep("numeric", 15)))
raw <- as.matrix(src[, -1])
raw[raw == 0] <- NA_real_
values <- log2(raw)
group <- sub("_[123]$", "", colnames(values))
groups <- unique(group)
keep <- Reduce("&", lapply(groups, function(g)
    rowSums(!is.na(values[, group == g])) >= 2))
id <- src[[1]][keep]
observed <- values[keep, , drop = FALSE]
stopifnot(length(id) == 168, sum(is.na(observed)) == 95)
save_table(data.frame(protein_id = src[[1]][!keep], reason = "below_two_thirds"), "excluded")

# MinDet uses the first percentile in each retained log2 sample column.
q <- apply(observed, 2, quantile, probs = 0.01, type = 7, na.rm = TRUE, names = FALSE)
missing <- which(is.na(observed), arr.ind = TRUE)
filled <- observed
filled[missing] <- q[missing[, 2]]
stopifnot(all(is.finite(filled)))
save_table(data.frame(sample = colnames(observed), observed = colSums(!is.na(observed)),
                      q01 = q), "quantiles")
save_table(data.frame(protein_id = id[missing[, 1]], sample = colnames(observed)[missing[, 2]],
                      log2_value = filled[missing]), "imputed")
save_table(data.frame(protein_id = id, filled, check.names = FALSE), "matrix")

compare <- function(data, g, pooled, prefix) {
    # Unpaired t.test drops missing replicates separately in the two arms.
    result <- t(vapply(seq_along(id), function(i) {
        fit <- t.test(data[i, group == g], data[i, group == "WT"],
                      alternative = "two.sided", paired = FALSE, var.equal = pooled)
        c(fit$estimate[1] - fit$estimate[2], fit$stderr, fit$parameter, fit$statistic, fit$p.value)
    }, numeric(5)))
    stopifnot(all(is.finite(result)))
    hits <- abs(result[, 1]) >= log2(1.5) & result[, 5] < 0.05
    table <- data.frame(result, pass = hits)
    names(table) <- paste(prefix, c("difference", "se", "df", "t", "p", "pass"), sep = "_")
    table
}

contrasts <- do.call(rbind, lapply(groups[groups != "WT"], function(g) {
    x <- data.frame(protein_id = id, group = g, reference = "WT",
                    observed_group = rowSums(!is.na(observed[, group == g])),
                    observed_reference = rowSums(!is.na(observed[, group == "WT"])))
    x <- cbind(x, compare(filled, g, TRUE, "filled_pooled"),
               compare(filled, g, FALSE, "filled_welch"),
               compare(observed, g, TRUE, "observed_pooled"),
               compare(observed, g, FALSE, "observed_welch"))
    x$variance_changed <- x$filled_pooled_pass != x$filled_welch_pass
    x$pooled_changed <- x$filled_pooled_pass != x$observed_pooled_pass
    x$welch_changed <- x$filled_welch_pass != x$observed_welch_pass
    x
}))
stopifnot(nrow(contrasts) == 672, sum(contrasts$filled_pooled_pass) == 136,
          sum(contrasts$filled_welch_pass) == 106, sum(contrasts$variance_changed) == 30)
for (key in names(contrasts)) {
    if (is.logical(contrasts[[key]])) contrasts[[key]] <- tolower(contrasts[[key]])
}
save_table(contrasts, "contrasts")
