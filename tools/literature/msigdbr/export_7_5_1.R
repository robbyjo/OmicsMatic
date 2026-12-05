# Export only the three human source tables from the exact CRAN msigdbr 7.5.1 archive.
# Rscript --vanilla export_7_5_1.R /path/msigdbr_7.5.1.tar.gz /private/new-bundle
sha256 <- function(path) {
  if ("sha256sum" %in% getNamespaceExports("tools")) {
    return(unname(getExportedValue("tools", "sha256sum")(path)))
  }
  programs <- Sys.which(c("sha256sum", "shasum", "certutil"))
  if (nzchar(programs[1])) {
    result <- system2(programs[1], shQuote(path), stdout = TRUE)
  } else if (nzchar(programs[2])) {
    result <- system2(programs[2], c("-a", "256", shQuote(path)), stdout = TRUE)
  } else if (nzchar(programs[3])) {
    result <- system2(programs[3], c("-hashfile", shQuote(path), "SHA256"), stdout = TRUE)
  } else {
    stop("Install sha256sum, shasum or certutil so the source and output files can be verified.")
  }
  hash <- regmatches(result, regexpr("[0-9A-Fa-f]{64}", result))
  if (length(hash) != 1L || !is.null(attr(result, "status"))) stop("SHA-256 verification failed.")
  tolower(hash)
}

escape_field <- function(x) {
  x <- enc2utf8(as.character(x))
  x <- gsub("\\", "\\\\", x, fixed = TRUE)
  x <- gsub("\t", "\\t", x, fixed = TRUE)
  x <- gsub("\r", "\\r", x, fixed = TRUE)
  x <- gsub("\n", "\\n", x, fixed = TRUE)
  x[is.na(x)] <- "\\N"
  x
}

write_table <- function(table, path) {
  connection <- file(path, "wb")
  on.exit(close(connection))
  write_lines <- function(lines) {
    writeBin(charToRaw(enc2utf8(paste0(paste(lines, collapse = "\n"), "\n"))), connection)
  }
  write_lines(paste(names(table), collapse = "\t"))
  for (first in seq.int(1L, nrow(table), by = 25000L)) {
    chunk <- table[first:min(nrow(table), first + 24999L), , drop = FALSE]
    fields <- unname(lapply(chunk, escape_field))
    write_lines(do.call(paste, c(fields, sep = "\t")))
  }
}

export_bundle <- function(archive, destination) {
  archive <- normalizePath(archive, mustWork = TRUE)
  pinned <- "dc30487bdf3594425ae9faec1ca0d7d0cd7278f4f177689133f92880e74acaca"
  if (file.size(archive) != 6093944 || sha256(archive) != pinned) {
    stop("Supply the original CRAN msigdbr_7.5.1.tar.gz archive. Its size or SHA-256 differs.")
  }
  scratch <- tempfile("msigdbr-export-")
  if (!dir.create(scratch, mode = "0700")) stop("Cannot create extraction directory.")
  on.exit(unlink(scratch, recursive = TRUE), add = TRUE)
  member <- "msigdbr/R/sysdata.rda"
  utils::untar(archive, files = member, exdir = scratch)
  payload <- file.path(scratch, member)
  if (sha256(payload) != "0782ced6bcddb50dbcc3c6052a25a0938b2e4e3fb7c06a149b9fd348980046b0") {
    stop("The archived R data do not match release 7.5.1.")
  }
  data <- new.env(parent = emptyenv())
  tables <- c(sets = "msigdbr_genesets", memberships = "msigdbr_geneset_genes", genes = "msigdbr_genes")
  if (!setequal(load(payload, envir = data), tables)) stop("Unexpected R data objects.")
  if (!dir.create(destination, mode = "0700", showWarnings = FALSE)) stop("Supply a new, writable bundle directory.")
  files <- file.path(destination, c(paste0(names(tables), ".tsv"), "bundle.properties"))
  completed <- FALSE
  on.exit(if (!completed) { unlink(files); unlink(destination, recursive = FALSE) }, add = TRUE)
  manifest <- c("release=7.5.1", paste0("source_sha256=", pinned), "format=escaped-tsv-v1")
  for (key in names(tables)) {
    table <- data[[tables[[key]]]]
    path <- file.path(destination, paste0(key, ".tsv"))
    write_table(table, path)
    manifest <- c(manifest, paste0(key, "_rows=", nrow(table)), paste0(key, "_sha256=", sha256(path)))
  }
  writeBin(charToRaw(paste0(paste(manifest, collapse = "\n"), "\n")), files[length(files)])
  completed <- TRUE
}

args <- commandArgs(trailingOnly = TRUE)
if (length(args) != 2L) stop("Usage: Rscript export_7_5_1.R SOURCE.tar.gz NEW_BUNDLE")
export_bundle(args[1], args[2])
