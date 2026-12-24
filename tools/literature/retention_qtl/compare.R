# SPDX-License-Identifier: GPL-3.0-or-later
# Independent R reference for one synthetic tissue. No participant data or non-base packages.
# Usage: Rscript --vanilla compare.R NEW_OUT

generate <- function() {
    set.seed(193L, kind = "Mersenne-Twister", normal.kind = "Inversion", sample.kind = "Rejection")
    n <- 100L
    ids <- sprintf("d%03d", seq_len(n))
    samples <- data.frame(column = seq_len(n), sample = ids)
    cov <- data.frame(sample = ids, pc1 = rnorm(n), peer1 = rnorm(n), platform = rep(0:1, 50))
    cov$pc1[c(3, 17, 54)] <- NA_real_
    cov$peer1[c(7, 18)] <- NA_real_

    # The first event has center 500099.5. The second has center 510100.
    pos1 <- sort(c(300099, 300100, 310100, 499740, 500130, 700099, 700100, 710100,
                   seq(320000, 690000, by = 5000)))
    pos2 <- seq(420000, 570000, by = 10000)
    snp <- data.frame(chrom = rep(c("chr1", "chr2"), c(length(pos1), length(pos2))),
                      pos = as.integer(c(pos1, pos2)), ref = "A", alt = "G")
    snp$id <- paste0(snp$chrom, "_", snp$pos, "_A_G_b38")
    snp <- snp[c("chrom", "pos", "id", "ref", "alt")]
    gt <- vapply(runif(nrow(snp), .23, .48), function(f) rbinom(n, 2, f), numeric(n))
    gt[sample.int(length(gt), 307)] <- NA_real_
    signal <- rep(c(0, 1, 2, 1, 0), 20)
    tied <- match(c(499740, 500130), pos1)
    gt[, tied] <- signal
    gt[11, tied] <- NA_real_
    gt[, match(320000, pos1)] <- as.integer(seq_len(n) %in% 21:30)
    gt[, match(325000, pos1)] <- as.integer(seq_len(n) %in% 21:29)
    # Exactly 5% among called donors, below 5% if missing calls were counted.
    gt[, match(330000, pos1)] <- c(rep(NA_real_, 10), rep(1, 9), rep(0, 81))
    af <- colMeans(gt, na.rm = TRUE) / 2
    maf <- pmin(af, 1 - af)
    stopifnot(all(maf[match(c(320000,325000,330000), pos1)] == c(.05,.045,.05)))

    # Adjacent bases outside the first intron, then exact first and last base overlaps.
    bed <- data.frame(chrom = "chr1", left = c(499998L,500199L,549999L,560198L),
                      right = c(499999L,500200L,550000L,560199L))
    event <- data.frame(chrom = rep(c("chr1", "chr2"), c(9, 8)),
                        start = as.integer(c(seq(500000, 580000, 10000), seq(500000, 570000, 10000))))
    event$end <- event$start + 199L
    event$end[2] <- event$end[2] + 1L
    event$strand <- rep_len(c("+", "-"), nrow(event))
    event$attr <- "U"
    event$attr[3:5] <- c("I", "E", "EI")
    event$id <- with(event, paste(chrom, start, end, strand, sep = "_"))
    k <- nrow(event)
    J <- matrix(sample(1:31, k*n, replace = TRUE), k)
    S <- matrix(sample(5:42, k*n, replace = TRUE), k)
    body <- matrix(sample(0:24, k*n, replace = TRUE), k)
    J[1, ] <- 4 + 14*signal + sample(0:4, n, replace = TRUE)
    S[1, ] <- 39 - 10*signal + sample(0:5, n, replace = TRUE)
    body[1, ] <- 4 + 2*signal + sample(0:3, n, replace = TRUE)
    J[1, 1:3] <- c(0,7,7)
    S[1, 1:3] <- c(0,12,13)
    body[1, 1:3] <- c(0,1,0)
    # Only the second measure has PI variation at event 8. Event 9 fails both.
    J[8:9, ] <- 10
    S[8:9, ] <- 20
    body[8, ] <- rep(c(0,40), each = 50)
    body[9, ] <- 5

    # Exact and just-below thresholds for mean inclusion, skipping, total and PI spread.
    body[10:17, ] <- 0
    J[10:11, ] <- rep(rep(c(0,8), c(75,25)), each = 2)
    S[10:11, ] <- 20
    J[11, 100] <- 7
    S[12:13, ] <- J[10:11, ]
    J[12:13, ] <- 22
    J[14, ] <- c(2:22, 10, 14, 4, 20, rep(3,50), rep(0,25))
    S[14, ] <- rep(c(24,8,0), c(25,50,25)) - J[14, ]
    J[15, ] <- J[14, ]
    S[15, ] <- S[14, ]
    S[15, 50] <- S[15, 50] - 1
    J[16:17, ] <- rep(rep(c(0,34), each = 50), each = 2)
    S[16:17, ] <- rep(rep(c(40,153), each = 50), each = 2)
    J[17, 51:100] <- 33

    read_length <- 100L
    anchor <- 8L
    width <- event$end - event$start + 1L
    lenS <- read_length - 2*anchor + 1L
    lenJ <- read_length - 4*anchor + 2L + pmin(width, read_length)
    lenB <- width + lenS
    fraction <- function(inc, length) {
        unspliced <- inc / length
        pi <- unspliced / (unspliced + S / lenS)
        pi[!is.finite(pi)] <- NA_real_
        pi
    }
    Jbody <- J + body
    piJ <- fraction(J, lenJ)
    piB <- fraction(Jbody, lenB)
    pack <- function(m) apply(m, 1, function(v) paste(sprintf("%.17g", v), collapse = ","))
    siri <- data.frame(Intron_id = event$id, Gene_id = paste0("gene", seq_len(k)),
                       Strand = event$strand, Chr = event$chrom, Start = event$start, End = event$end,
                       Annotated = "false", Attributes = event$attr, Inclusion_counts = pack(J),
                       Skipping_counts = pack(S), Inclusion_counts_with_intron_body = pack(Jbody),
                       Inclusion_length = lenJ, Skipping_length = lenS, Intron_body_length = lenB,
                       PI_Junction = pack(piJ), PI_JunctionIntron = pack(piB))

    # Compute expected values before permuting the file rows and columns.
    assess <- function(inc, pi) {
        mean_inc <- rowMeans(inc)
        mean_skip <- rowMeans(S)
        q <- apply(pi, 1, quantile, probs = c(.1,.9), type = 7, na.rm = TRUE, names = FALSE)
        hit <- vapply(seq_len(k), function(i) any(bed$chrom == event$chrom[i] &
                bed$left < event$end[i] & bed$right >= event$start[i]), logical(1))
        pass <- event$attr == "U" & !hit & mean_inc >= 2 & mean_skip >= 2 &
                rowMeans(inc + S) >= 10 & (q[2, ] - q[1, ]) >= .10
        filters <- data.frame(intron = event$id, mean_inc, mean_skip, q10 = q[1, ], q90 = q[2, ],
                              pass = as.integer(pass))
        fits <- list()
        for (i in which(pass)) {
            center <- (event$start[i] + event$end[i]) / 2
            eligible <- snp$chrom == event$chrom[i] & abs(snp$pos - center) <= 200000 & maf >= .05
            y <- pi[i, ]
            y[(inc + S)[i, ] < 20] <- NA_real_
            for (j in which(eligible)) {
                df <- data.frame(y, g = gt[,j], cov)
                raw <- lm(y ~ g, data = df, na.action = na.omit)
                adj <- lm(y ~ pc1 + peer1 + platform + g, data = df, na.action = na.omit)
                a <- coef(summary(raw))["g", ]
                b <- coef(summary(adj))["g", ]
                stopifnot(raw$rank == 2L, adj$rank == 5L, all(is.finite(c(a,b))), a[2] > 0, b[2] > 0)
                fits[[length(fits)+1L]] <- data.frame(intron = event$id[i], variant = snp$id[j],
                    n = nobs(raw), beta = a[[1]], se = a[[2]], p = a[[4]],
                    adj_n = nobs(adj), adj_beta = b[[1]], adj_se = b[[2]], adj_p = b[[4]])
            }
        }
        tests <- do.call(rbind, fits)
        first <- tests[tests$intron == event$id[1], ]
        stopifnot(setequal(first$variant[first$p == min(first$p)], snp$id[tied]), min(first$p) < 1e-5)
        list(filters = filters, tests = tests)
    }
    junction <- assess(J, piJ)
    with_body <- assess(Jbody, piB)
    stopifnot(identical(which(junction$filters$pass == 1), c(1L,2L,10L,12L,14L,16L)),
              identical(which(with_body$filters$pass == 1), c(1L,2L,8L,10L,12L,14L)))
    perm <- sample.int(n)
    calls <- as.data.frame(t(gt[perm, ]))
    names(calls) <- ids[perm]
    list("samples.tsv" = samples, "covariates.tsv" = cov[sample.int(n), ],
         "genotypes.tsv" = cbind(snp, calls), "indels.bed" = bed, "intron.PI.txt" = siri,
         "expected-junction.tsv" = junction$tests, "expected-body.tsv" = with_body$tests,
         "expected-junction-filter.tsv" = junction$filters, "expected-body-filter.tsv" = with_body$filters)
}

if (sys.nframe() == 0L) {
    args <- commandArgs(trailingOnly = TRUE)
    if (length(args) != 1L || file.exists(args[1])) stop("Supply one new output directory.")
    options(digits = 17, OutDec = ".")
    tables <- generate()
    if (!dir.create(args[1])) stop("Cannot create output directory.")
    for (name in names(tables)) {
        write.table(tables[[name]], file.path(args[1], name), sep = "\t", na = "NA",
                    row.names = FALSE, col.names = name != "indels.bed", quote = FALSE)
    }
}
