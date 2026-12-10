# Execute the released normalization script or the two analysis blocks in its R Markdown notebook.
a <- commandArgs(trailingOnly = TRUE)
op <- a[[1]]
source_path <- a[[2]]
input <- a[[3]]
groups <- a[[4]]
id <- a[[5]]
eid <- a[[6]]
out <- a[[7]]
options(digits = 17)
notes <- character()
tsv <- function(x, file) write.table(x, file.path(out, file), sep = "\t", quote = FALSE, row.names = FALSE, na = "NA")
note <- function(s) notes <<- unique(c(notes, s))

run <- function() {
  if (op == "normalize-original") {
    if (!requireNamespace("dplyr", quietly = TRUE)) {
      cat("MosCoverY prerequisite: install dplyr into the selected R library\n", file = stderr())
      quit(save = "no", status = 3)
    }
    child <- system2(file.path(R.home("bin"), "Rscript"),
                     c("--vanilla", shQuote(source_path), shQuote(paste0(eid, ".regions.bed.gz")), shQuote(groups)),
                     stdout = TRUE, stderr = TRUE)
    writeLines(child)
    if (!is.null(attr(child, "status"))) {
      messages <- grep("^Error|^Caused by error|^!", child, value = TRUE)
      stop(paste("original normalization failed", paste(tail(messages, 3), collapse = " ")))
    }
    raw_name <- paste0("normYcov.", eid, ".txt")
    raw_path <- file.path("out_files", raw_name)
    if (!file.exists(raw_path)) stop("Original script omitted its integer-named result")
    raw <- read.table(raw_path, sep = "\t", header = FALSE, colClasses = "character", na.strings = character())
    if (nrow(raw) != 1L || ncol(raw) != 2L || raw[[1]] != eid) stop("Unexpected original output ID or shape")
    value <- raw[[2]]
    if (!is.finite(as.numeric(value)))
      note(paste0("Original normalization returned ", value, ". Check that tab-separated chromosome/start/end keys match, ",
                  "and that chrY targets have observed coverage and a nonzero median in their autosomal subclass."))
    if (eid != id) note(paste0("The source script requires an integer filename. source_eid=", eid,
                                " is the temporary label; score.tsv preserves the supplied id."))
    if (!file.copy(raw_path, file.path(out, raw_name))) stop("Could not preserve original normalization output")
    tsv(data.frame(id = id, chrY_norm = value), "score.tsv")
    settings <- c(operation = op, dplyr = as.character(packageVersion("dplyr")), source_eid = eid)
  } else {
    scores <- read.delim(input, check.names = FALSE, colClasses = "character", na.strings = character(),
                         comment.char = "", quote = "")
    if (!identical(names(scores), c("id", "chrY_norm")) || any(!nzchar(trimws(scores$id))))
      stop("Supply a TSV headed id and chrY_norm, with nonempty row labels")
    if (anyDuplicated(scores$id)) note("Repeated sample labels were retained as separate rows in the original cohort calculation.")
    if (!nrow(scores)) note("The header-only cohort produced zero estimates and undefined median, quartiles and threshold.")
    raw <- scores$chrY_norm
    scores$chrY_norm <- suppressWarnings(as.numeric(raw))
    if (any(is.na(scores$chrY_norm) & !raw %in% c("NA", "NaN", ""))) stop("Nonnumeric chrY_norm value in the supplied cohort")
    lines <- readLines(source_path, warn = FALSE)
    starts <- which(startsWith(lines, "\x60\x60\x60{r"))
    ends <- which(trimws(lines) == "\x60\x60\x60")
    blocks <- lapply(starts, function(i) lines[seq.int(i + 1L, min(ends[ends > i]) - 1L)])
    calc <- Filter(function(b) any(startsWith(b, "threshold <-")) || any(startsWith(b, "loy_data$mLOY_CF <-")), blocks)
    if (length(calc) != 2L) stop("The pinned notebook analysis blocks could not be identified")
    fit <- new.env(parent = environment())
    fit$loy_data <- scores
    for (block in calc) eval(parse(text = block), envir = fit)
    result <- fit$loy_data
    names(result)[names(result) == "mLOY_CF"] <- "mLOY_CF_script"
    result$mLOY_CF_equation <- pmin(1, pmax(0, 1 - 2 * result$chrY_norm_scaled))
    tsv(result, "estimates.tsv")
    y <- result$chrY_norm_scaled
    tsv(data.frame(n = length(y), median_raw = median(scores$chrY_norm), q1_scaled = unname(quantile(y, .25)),
                   q3_scaled = unname(quantile(y, .75)), iqr_scaled = IQR(y), threshold = unname(fit$threshold)), "cohort.tsv")
    note("mLOY_CF_script records the final released Rmd assignment. mLOY_CF_equation separately evaluates the article's bounded 1 - 2 * scaled coverage equation. The released Rmd overwrites that calculation.")
    if (length(y) && (any(!is.finite(y)) || !is.finite(fit$threshold))) note("One or more cohort statistics are nonfinite; inspect the original normalized coverage.")
    settings <- c(operation = op, manuscript_equation = "max(0,min(1,1-2*scaled))",
                  source_statements = "threshold and all three mLOY_CF assignments from v1 notebook")
  }
  settings <- c(settings, release = "v1", R = as.character(getRversion()))
  tsv(data.frame(key = names(settings), value = unname(settings)), "settings.tsv")
  if (length(notes)) writeLines(notes, file.path(out, "source-warnings.txt"))
}

tryCatch(run(), error = function(e) {
  cat("MosCoverY analysis failed: ", conditionMessage(e), "\n", sep = "", file = stderr())
  quit(save = "no", status = 2)
})
