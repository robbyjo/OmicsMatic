# Compare a deterministic synthetic panel against the original PheWAS 0.99.6 code.
# Run from the directory containing the two hash-verified R source files.
suppressPackageStartupMessages(library(dplyr))
source("phe_as.R")
source("phewas.R")

# Preserve double precision across the Java/R boundary. Keep logical flags in the
# reference results, but encode the binary input phenotypes explicitly as 0 or 1.
write_tsv <- function(x, path) {
  for (key in names(x)) {
    v <- x[[key]]
    if (is.double(v)) x[[key]] <- ifelse(is.na(v), NA_character_, sprintf("%.17g", v))
  }
  con <- file(path, open = "wb")
  on.exit(close(con))
  write.table(x, con, sep = "\t", quote = FALSE, row.names = FALSE, na = "NA")
}

RNGkind("Mersenne-Twister", "Inversion", "Rejection")
binary <- c("disease", "other", "rare", "fixed")
for (mode in c("score", "genotype")) {
  genetic <- mode == "genotype"
  set.seed(if (genetic) 20261224L else 20261223L)
  n <- 1200L
  id <- seq_len(n)
  age <- round(rnorm(n, 55, 8), 2)
  sex <- rbinom(n, 1, 0.48)
  pc <- rnorm(n)
  x1 <- if (genetic) rbinom(n, 2, 0.32) else rnorm(n)
  x2 <- if (genetic) rbinom(n, 2, 0.19) else rnorm(n)
  disease <- runif(n) < plogis(-1.3 + 0.72 * x1 + 0.03 * (age - 55) + 0.3 * sex + 0.1 * pc)
  other <- runif(n) < plogis(-0.4 - 0.02 * (age - 55) + 0.35 * sex - 0.18 * pc)
  # Weak effects exercise nominal-only and FDR-only decisions in addition to
  # the stronger effects passing Bonferroni and the nulls above.
  weak <- if (genetic) -0.055 else 0.089
  trait <- 1.2 + weak * x1 - 0.31 * x2 + 0.03 * age + 0.42 * sex + 0.09 * pc + rnorm(n)
  d <- data.frame(eid = sprintf("s%04d", id), x1, x2, age, sex, pc, disease, other,
                  rare = id <= 14L, fixed = FALSE, trait)
  # Some omissions overlap. n_no_snp excludes missing outcomes but still includes
  # rows missing a covariate, while the regression requires complete records.
  d$x1[id %% 41L == 0L] <- NA
  d$x2[id %% 53L == 0L] <- NA
  d$age[id %% 67L == 0L] <- NA
  d$pc[c(41L, 53L, 59L)] <- NA
  d$disease[id %% 82L == 0L] <- NA
  d$other[id %% 106L == 0L] <- NA
  d$trait[id %% 61L == 0L] <- NA

  input <- d
  input[binary] <- lapply(input[binary], as.integer)
  write_tsv(input, paste0(mode, ".tsv"))
  fit <- phewas(phenotypes = c(binary, "trait"), genotypes = c("x1", "x2"),
                data = d, covariates = c("age", "sex", "pc"),
                additive.genotypes = genetic, min.records = 20, alpha = 0.05,
                significance.threshold = c("p-value", "bonferroni", "fdr"))
  fit$q <- p.adjust(fit$p, method = "fdr")
  stopifnot(nrow(fit) == 10L, attr(fit, "n.tests") == 6L,
            all(is.na(fit$p) == (fit$phenotype %in% c("rare", "fixed"))),
            identical(fit$fdr, fit$q <= 0.05),
            identical(fit$bonferroni, fit$p <= 0.05 / 6))
  stopifnot(any(fit$p.value & !fit$bonferroni & (fit$fdr == !genetic), na.rm = TRUE))
  write_tsv(fit, paste0(mode, ".expected.tsv"))
}
