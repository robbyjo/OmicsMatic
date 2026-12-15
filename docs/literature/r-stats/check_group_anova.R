# Compare the public group-anova command with GNU R using generated observations.
# Usage: Rscript --vanilla check_group_anova.R /path/to/omicsmatic.jar [java]
main <- function(args) {
  if (length(args) < 1L || length(args) > 2L) {
    stop("Supply the JAR path and, optionally, the Java executable.")
  }
  jar <- normalizePath(args[1], mustWork = TRUE)
  java <- if (length(args) == 2L) args[2] else Sys.which("java")
  if (!nzchar(java)) stop("Java was not found.")
  scratch <- tempfile("r-stats-group-anova-")
  if (!dir.create(scratch)) stop("Could not create the test directory.")
  old_wd <- setwd(scratch)
  on.exit({setwd(old_wd); unlink(scratch, recursive = TRUE)}, add = TRUE)

  input <- data.frame(
    stratum = rep(c("second", "first"), each = 12),
    label = rep(c("B", "A", "C", "A", "B", "C"), 4),
    y = c(3, 9, 7, 4, 11, 8, 2, 6, 9, 10, 13, 8,
          -1, 7, 4, 9, 3, 2, -2, 2, 6, 5, 1, 11),
    weight = rep(c(0.5, 1.25, 2, 3, 4, 1), 4)
  )
  input$y[3] <- NA
  input$weight[c(6, 21)] <- 0
  input$weight[14] <- NA
  input$label[19] <- NA
  input$stratum[24] <- NA
  write.table(input, "input.tsv", sep = "\t", quote = FALSE, row.names = FALSE)

  checked_values <- 0L
  compare <- function(actual, expected, field) {
    if (!is.numeric(actual) || length(actual) != length(expected) ||
        !isTRUE(all.equal(as.numeric(actual), as.numeric(expected),
                          tolerance = 1e-10, check.attributes = FALSE))) {
      stop(sprintf("%s differs from GNU R: actual %s, expected %s", field,
                   toString(actual), toString(expected)))
    }
    checked_values <<- checked_values + length(expected)
  }

  designs <- expand.grid(weighted = c(FALSE, TRUE), stratified = c(FALSE, TRUE),
                         test = c("F", "Chisq", "Chisq-fixed"), stringsAsFactors = FALSE)
  for (i in seq_len(nrow(designs))) {
    design <- designs[i, ]
    fixed <- design$test == "Chisq-fixed"
    test <- if (fixed) "Chisq" else design$test
    output <- paste0("case-", i)
    argv <- c("-jar", shQuote(jar), "r-stats", "group-anova", "--input", "input.tsv",
              "--response", "y", "--group", "label", "--test", test, "--out", output)
    if (design$weighted) argv <- c(argv, "--weight", "weight")
    if (design$stratified) argv <- c(argv, "--strata", "stratum")
    if (fixed) argv <- c(argv, "--dispersion", "1")
    log <- system2(java, argv, stdout = TRUE, stderr = TRUE)
    if (!is.null(attr(log, "status"))) stop(paste(log, collapse = "\n"))
    res <- read.delim(file.path(output, "anova.tsv"), check.names = FALSE,
                      colClasses = c(test = "character"))
    groups <- read.delim(file.path(output, "groups.tsv"), check.names = FALSE)
    labels <- if (design$stratified) unique(na.omit(input$stratum)) else "all"
    stopifnot(identical(as.character(res$stratum), as.character(labels)),
              all(res$status == "tested"), all(res$test == test))

    for (s in labels) {
      d <- if (design$stratified) input[which(input$stratum == s), ] else input
      d$w <- if (design$weighted) d$weight else rep(1, nrow(d))
      eligible <- complete.cases(d[c("y", "label", "w")])
      fit_data <- d[eligible & !is.na(d$w) & d$w > 0, ]
      fit_data$label <- factor(fit_data$label, levels = unique(fit_data$label))
      intercept <- glm(y ~ 1, family = gaussian(), data = fit_data, weights = w)
      by_group <- glm(y ~ 0 + label, family = gaussian(), data = fit_data, weights = w)
      fit_summary <- if (fixed) summary(by_group, dispersion = 1) else summary(by_group)
      scale <- fit_summary$dispersion
      analysis <- if (fixed) anova(intercept, by_group, test = test, dispersion = 1)
                  else anova(intercept, by_group, test = test)
      delta <- analysis[["Deviance"]][2]
      df <- analysis[["Df"]][2]
      statistic <- if (test == "F") analysis[["F"]][2] else delta / scale
      p <- tail(analysis[[if (test == "F") "Pr(>F)" else "Pr(>Chi)"]], 1)
      expected <- c(input_rows = nrow(d), missing_rows = sum(!eligible),
                    zero_weight_rows = sum(d$w[eligible] == 0),
                    n = nrow(fit_data), groups = nlevels(fit_data$label),
                    null_deviance = deviance(intercept), residual_deviance = deviance(by_group),
                    deviance_difference = delta, df_test = df, df_residual = df.residual(by_group),
                    dispersion = scale, statistic = statistic, p_value = p)
      row <- res[res$stratum == s, ]
      for (field in names(expected)) compare(row[[field]], expected[[field]], field)

      group_rows <- groups[groups$stratum == s, ]
      stopifnot(identical(as.character(group_rows$group), levels(fit_data$label)))
      group_n <- table(fit_data$label)
      group_weight <- tapply(fit_data$w, fit_data$label, sum)
      compare(group_rows$n, group_n, "group n")
      compare(group_rows$sum_weights, group_weight, "group sum of weights")
      compare(group_rows$mean, coef(by_group), "group mean")
      compare(group_rows$standard_error, fit_summary$coefficients[, 2], "group standard error")
    }
  }
  cat(sprintf("Passed %d model settings and %d numerical comparisons with GNU R stats %s.\n",
              nrow(designs), checked_values, as.character(packageVersion("stats"))))
}

main(commandArgs(trailingOnly = TRUE))
