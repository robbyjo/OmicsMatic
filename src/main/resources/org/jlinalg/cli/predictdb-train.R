# OmicsMatic bridge for the original GTEx v7 PredictDB training script.
args <- commandArgs(trailingOnly = TRUE)
packages <- c("glmnet", "dplyr", "reshape2", "RSQLite")
missing <- packages[!vapply(packages, requireNamespace, logical(1), quietly = TRUE)]
if (length(missing)) {
    message("Missing R packages: ", paste(missing, collapse = ", "))
    quit(status = 3)
}
source(args[1])
variants <- args[2]
genes <- read.delim(args[3], check.names = FALSE, stringsAsFactors = FALSE)
genotypes <- args[4]
expression <- args[5]
covariates <- args[6]
chromosome <- as.integer(args[7])
cv_seed <- as.integer(args[8])
stopifnot(all(c("chr", "gene_id", "gene_name", "gene_type", "tss") %in% names(genes)))
genes <- genes[as.character(genes$chr) == as.character(chromosome) & genes$gene_type == "protein_coding", , drop = FALSE]
stopifnot(nrow(genes) > 0, !anyDuplicated(genes$gene_id), all(nzchar(genes$gene_id)),
          all(is.finite(genes$tss)), all(genes$tss >= 1), all(genes$tss == floor(genes$tss)))
genes$start <- genes$tss
genes$end <- genes$tss
write.table(genes, "tss.tsv", sep = "\t", row.names = FALSE, quote = FALSE)

annotation <- read.delim(variants, check.names = FALSE, stringsAsFactors = FALSE)
stopifnot(all(c("chr", "pos", "varID", "rsid_dbSNP150", "ref_vcf", "alt_vcf") %in% names(annotation)),
          nrow(annotation) > 0, all(as.character(annotation$chr) == as.character(chromosome)),
          all(is.finite(annotation$pos)), all(annotation$pos >= 1))
# Upstream read.table uses syntactic names when transposing the genotype table.
stopifnot(all(make.names(annotation$varID) == annotation$varID))
header <- function(path) names(read.delim(path, nrows = 0L, row.names = 1L, check.names = FALSE))
samples <- header(expression)
stopifnot(length(samples) >= 2, !anyDuplicated(samples), all(make.names(samples) == samples))
for (f in c(genotypes, covariates)) {
    available <- header(f)
    if (anyDuplicated(available) || !all(samples %in% available))
        stop("Training samples do not match the genotype/covariate columns in ", f)
}
expression_genes <- read.delim(expression, check.names = FALSE, row.names = 1L)[, 0, drop = FALSE]
if (!any(rownames(expression_genes) %in% genes$gene_id)) stop("No expression genes match the protein-coding TSS table.")
# The trainer writes to three sibling directories, relative to its own working directory.
for (d in c("run", "weights", "covariances", "summary", "results")) dir.create(d)
gene_file <- normalizePath("tss.tsv")
setwd("run")
upstream_warnings <- character()
withCallingHandlers(main(variants, gene_file, genotypes, expression, covariates, chromosome, "model",
     maf = 0.01, n_folds = 10, n_train_test_folds = 5, seed = cv_seed, cis_window = 1000000, alpha = 0.5),
    warning = function(w) upstream_warnings <<- unique(c(upstream_warnings, conditionMessage(w))))
setwd("..")
stem <- paste0("model_chr", chromosome)
names_in <- c(file.path("summary", paste0(stem, "_model_summaries.txt")), file.path("weights", paste0(stem, "_weights.txt")),
              file.path("covariances", paste0(stem, "_covariances.txt")), file.path("summary", paste0(stem, "_tiss_chr_summary.txt")))
names_out <- file.path("results", c("models.tsv", "weights.tsv", "covariances.txt", "training.tsv"))
stopifnot(all(file.copy(names_in, names_out)))
models <- read.delim(names_out[1], stringsAsFactors = FALSE, check.names = FALSE)
weights <- read.delim(names_out[2], stringsAsFactors = FALSE, check.names = FALSE,
                      colClasses = c("character", "character", "character", "character", "character", "numeric"))
stopifnot(!anyDuplicated(models$gene_id), nrow(models) > 0)
assessable <- !is.na(models$rho_avg) & !is.na(models$zscore_pval)
passed <- assessable & models$rho_avg > 0.1 & models$zscore_pval < 0.05
selected <- models[passed, , drop = FALSE]
decisions <- data.frame(gene_id = models$gene_id, mean_correlation = models$rho_avg, p = models$zscore_pval,
                        decision = ifelse(!assessable, "unassessable", ifelse(passed, "selected", "excluded")))
write.table(decisions, "results/decisions.tsv", sep = "\t", row.names = FALSE, quote = FALSE)
db <- DBI::dbConnect(RSQLite::SQLite(), "results/model.db")
model_weights <- weights[weights$gene_id %in% selected$gene_id, , drop = FALSE]
names(model_weights) <- c("gene", "rsid", "varID", "ref_allele", "eff_allele", "weight")
extra <- data.frame(gene = selected$gene_id, genename = selected$gene_name,
                    n.snps.in.model = selected$n_snps_in_model, pred.perf.R2 = selected$rho_avg_squared,
                    pred.perf.pval = selected$zscore_pval, pred.perf.qval = rep(NA_real_, nrow(selected)))
DBI::dbWriteTable(db, "weights", model_weights)
DBI::dbWriteTable(db, "extra", extra)
DBI::dbDisconnect(db)
write.table(data.frame(package = c("R", packages),
                       version = c(as.character(getRversion()), vapply(packages, function(p) as.character(packageVersion(p)), character(1)))),
            "results/runtime.tsv", sep = "\t", row.names = FALSE, quote = FALSE)
warnings <- if (length(upstream_warnings)) paste("PredictDB warning.", upstream_warnings) else character()
missing_expression <- setdiff(genes$gene_id, rownames(expression_genes))
if (length(missing_expression)) {
    writeLines(missing_expression, "results/genes-without-expression.txt")
    warnings <- c(warnings, sprintf("Expression is missing for %d of %d eligible genes. See genes-without-expression.txt.", length(missing_expression), nrow(genes)))
}
if (any(!assessable)) warnings <- c(warnings, sprintf("Cross-validation yielded incomplete statistics for %d of %d genes. Inspect decisions.tsv.", sum(!assessable), nrow(models)))
if (!nrow(selected)) warnings <- c(warnings, "No models passed the study thresholds. Inspect models.tsv and decisions.tsv.")
if (length(warnings)) writeLines(warnings, "training-warnings.txt")
