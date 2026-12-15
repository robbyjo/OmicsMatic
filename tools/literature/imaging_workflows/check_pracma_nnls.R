# Numerical implementation control only. No patient inputs are used.
# Run in a new directory with Rscript check_pracma_nnls.R /path/to/omicsmatic.jar
stopifnot(as.character(packageVersion("pracma")) == "2.4.4")
args <- commandArgs(trailingOnly = TRUE)
stopifnot(length(args) == 1, file.exists(args[1]))
set.seed(42)
options(digits = 17)
write_features <- function(m, file) {
    write.table(data.frame(feature = paste0("f", seq_len(nrow(m))), m), file,
                row.names = FALSE, quote = FALSE, sep = "\t")
}
check <- function(n, k) {
    prefix <- paste0("control", n)
    b <- matrix(rexp(n * k), n)
    b <- sweep(b, 2, colSums(b), "/")
    colnames(b) <- paste0("c", seq_len(k))
    mixtures <- matrix(rexp(k * 12), k)
    mixtures[mixtures < 0.9] <- 0
    y <- cbind(b %*% mixtures, matrix(rnorm(n * 20), n), b[,1], rep(0, n), -b[,k])
    colnames(y) <- paste0("s", seq_len(ncol(y)))
    file_b <- paste0(prefix, "-basis.tsv")
    file_y <- paste0(prefix, "-observations.tsv")
    write_features(b, file_b)
    write_features(y, file_y)
    status <- system2("java", c("-jar", shQuote(args[1]), "pracma", "lsqnonneg",
                               "--basis", file_b, "--observations", file_y, "--out", prefix,
                               "--no-config", "--no-log"))
    stopifnot(status == 0)
    read <- function(name) read.delim(file.path(prefix, paste0(name, ".tsv")))
    fit <- read("fit")
    co <- read("coefficients")
    errors <- read("residuals")
    x <- apply(y, 2, function(v) pracma::lsqnonneg(b, v)$x)
    fitted <- b %*% x
    rss <- colSums((y - fitted)^2)
    cosine <- colSums(y * fitted) / sqrt(colSums(y^2) * colSums(fitted^2))
    flag <- is.na(cosine) | cosine < 0.90
    diff <- function(a, b) {
        stopifnot(length(a) == length(b), all(is.na(a) == is.na(b)))
        max(abs(a - b), na.rm = TRUE)
    }
    stopifnot(identical(fit$sample, colnames(y)), all(co$coefficient >= 0),
              identical(co$sample, rep(colnames(y), each = k)),
              identical(co$component, rep(colnames(b), ncol(y))),
              all(as.logical(fit$review) == flag))
    delta <- c(coefficient = diff(co$coefficient, c(x)),
               fraction = diff(co$fraction, c(sweep(x, 2, colSums(x), "/"))),
               rss = diff(fit$residual_sum_squares, rss),
               cosine = diff(fit$cosine, cosine),
               residual = diff(errors$residual, c(y - fitted)))
    stopifnot(all(delta < 1e-10))
    data.frame(features = n, components = k, samples = ncol(y),
               review = sum(flag), t(delta))
}
results <- rbind(check(96, 9), check(83, 7))
write.table(results, "nnls-control.tsv", sep = "\t", quote = FALSE, row.names = FALSE)
print(results)
