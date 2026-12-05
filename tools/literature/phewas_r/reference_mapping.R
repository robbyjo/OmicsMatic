# Compare published PheWAS mapping semantics on every diagnosis code in each released map.
suppressPackageStartupMessages(library(dplyr))
suppressPackageStartupMessages(library(jsonlite))
if (!requireNamespace("digest", quietly=TRUE)) stop("Install R package digest before qualifying reference sources")
ref <- "e6a726dd4c5a5a3365e484254aa9fadfcb24c001"
base <- paste0("https://raw.githubusercontent.com/PheWAS/PheWAS/", ref, "/")
sha <- function(bytes) digest::digest(bytes, algo="sha256", serialize=FALSE)
read_source <- function(path) {
    local_root <- Sys.getenv("PHEWAS_SOURCE_ROOT", unset="")
    input <- if (nzchar(local_root)) file(file.path(local_root, path), open="rb") else url(paste0(base, path), open="rb")
    on.exit(close(input))
    readBin(input, "raw", n=5000000L)
}
files <- c("R/mapCodesToPhecodes.R", "data/phecode_map.rda", "data/phecode_map_icd10.rda",
           "data/phecode_rollup_map.rda")
payload <- setNames(lapply(files, read_source), files)
expected_sha256 <- c(
    "R/mapCodesToPhecodes.R"="d3722f3aa732c91fdf810cd58fad4d2927e343b976bc4721b45e3cd4e4413f78",
    "data/phecode_map.rda"="53bb50e57a154a834a7862163ffacd754bc956f65df0efd5fb70d1d1d183ab15",
    "data/phecode_map_icd10.rda"="f59376537ac3ff6a98f72a71bd68a41407d90d48395190c0cf8f0bb044317c61",
    "data/phecode_rollup_map.rda"="bc2ca5b2c624b71b25839597e9c470456e26c6f3c91e32164e9c7005b326bf7b")
stopifnot(identical(vapply(payload, sha, character(1)), expected_sha256))
rdata <- function(path) {
    input <- rawConnection(memDecompress(payload[[path]], type="unknown"))
    on.exit(close(input))
    env <- new.env(parent=emptyenv())
    keys <- load(input, envir=env)
    stopifnot(length(keys)==1)
    env[[keys]]
}
source_env <- new.env(parent=globalenv())
eval(parse(text=rawToChar(payload[[files[1]]])), envir=source_env)
roll <- rdata(files[4])
write_tsv <- function(data, path) {
    fields <- lapply(data, function(x) enc2utf8(as.character(x)))
    if (any(vapply(fields, function(x) anyNA(x) || any(grepl("[\t\r\n]", x)), logical(1)))) {
        stop("A field cannot be represented in plain UTF-8 TSV: ", basename(path))
    }
    out <- file(path, open="wb")
    on.exit(close(out))
    write.table(as.data.frame(fields, stringsAsFactors=FALSE), file=out, sep="\t", eol="\n",
                row.names=FALSE, col.names=TRUE, quote=FALSE)
}
benchmark <- function(map, vocabulary, export_dir=NULL) {
    inputs <- distinct(map, vocabulary_id, code)
    inputs$input_row <- seq_len(nrow(inputs))
    unmapped <- bind_rows(inputs, data.frame(vocabulary_id="UnmappedVocabulary", code="not-a-diagnosis-code",
                                             input_row=nrow(inputs)+1L))
    if (!is.null(export_dir)) {
        write_tsv(unmapped, file.path(export_dir, "inputs", paste0(vocabulary, ".tsv")))
    }
    run <- function(do_roll, dedup) {
        selected_rollup <- if (do_roll) roll else NULL
        from_authors <- suppressWarnings(source_env$mapCodesToPhecodes(unmapped, map, selected_rollup, make.distinct=dedup))
        # Independent ordered equijoin. The grouping below retains each released mapping row.
        map_keys <- paste(as.character(map$vocabulary_id), as.character(map$code), sep="\t")
        keys <- paste(as.character(inputs$vocabulary_id), as.character(inputs$code), sep="\t")
        lookup <- split(seq_len(nrow(map)), factor(map_keys, levels=keys))
        idx <- unlist(lookup, use.names=FALSE)
        reference <- data.frame(input_row=rep(inputs$input_row,lengths(lookup)), phecode=as.character(map$phecode[idx]))
        if (dedup) reference <- unique(reference)
        if (do_roll) {
            roll_ids <- split(as.character(roll$phecode_unrolled), as.character(roll$code))
            rows <- unname(roll_ids[reference$phecode])
            reference <- data.frame(input_row=rep(reference$input_row,lengths(rows)), phecode=unlist(rows,use.names=FALSE))
            if (dedup) reference <- unique(reference)
        }
        stopifnot(identical(as.integer(from_authors$input_row),reference$input_row),
                  identical(as.character(from_authors$phecode),reference$phecode),
                  !any(from_authors$input_row==nrow(unmapped)))
        if (!is.null(export_dir)) {
            expansion <- if (do_roll) "rollup" else "direct"
            duplicates <- if (dedup) "distinct" else "with_multiplicity"
            name <- paste0(vocabulary, "-", expansion, "_", duplicates, ".tsv")
            write_tsv(from_authors[, c("input_row", "phecode")], file.path(export_dir, "expected", name))
        }
        canonical <- paste0(paste0(reference$input_row,"\t",reference$phecode,"\n"),collapse="")
        list(output_rows=nrow(reference), distinct_phecodes=length(unique(reference$phecode)),
             ordered_input_row_phecode_sha256=sha(charToRaw(canonical)))
    }
    list(raw_map_rows=nrow(map), distinct_vocabulary_code_pairs=nrow(inputs),
         vocabularies=sort(unique(as.character(map$vocabulary_id))), added_unmapped_rows=1L,
         results=list(direct_distinct=run(FALSE,TRUE),direct_with_multiplicity=run(FALSE,FALSE),
                      rollup_distinct=run(TRUE,TRUE),rollup_with_multiplicity=run(TRUE,FALSE)))
}
main <- function(args) {
    export_dir <- NULL
    if (length(args)) {
        if (length(args)!=2L || args[1L]!="--export" || !nzchar(args[2L])) stop("Usage: reference_mapping.R [--export NEW_DIR]")
        destination <- args[2L]
        if (file.exists(destination) || !dir.exists(dirname(destination))) stop("Export requires a new path in an existing parent")
        export_dir <- tempfile(pattern=".phewas-export-", tmpdir=dirname(destination))
        if (!dir.create(export_dir, mode="0700")) stop("Cannot create temporary export directory")
        on.exit(unlink(export_dir, recursive=TRUE))
        if (!dir.create(file.path(export_dir, "inputs")) || !dir.create(file.path(export_dir, "expected"))) {
            stop("Cannot create export subdirectories")
        }
    }
    clinical <- rdata(files[2])
    international <- rdata(files[3])
    snapshot <- list(release="0.99.6", commit=ref, source_files=lapply(payload,function(b) list(bytes=length(b),sha256=sha(b))),
                     rollup_rows=nrow(roll), cases=list(clinical_modification=benchmark(clinical, "clinical", export_dir),
                                                       international_icd10=benchmark(international, "international", export_dir)),
                     r_version=as.character(getRversion()), dplyr=as.character(packageVersion("dplyr")),
                     scope="Reference-code mapping and roll-up only. No participant records or association tests are included.")
    if (!is.null(export_dir)) {
        maps <- list("phecode_map.tsv"=clinical, "phecode_map_icd10.tsv"=international, "phecode_rollup_map.tsv"=roll)
        columns <- list(c("vocabulary_id", "code", "phecode"), c("vocabulary_id", "code", "phecode"),
                        c("code", "phecode_unrolled"))
        exported <- vector("list", length(maps))
        names(exported) <- names(maps)
        for (i in seq_along(maps)) {
            path <- file.path(export_dir, names(maps)[i])
            if (!setequal(names(maps[[i]]), columns[[i]])) stop("Unexpected released map columns")
            write_tsv(maps[[i]][, columns[[i]]], path)
            exported[[i]] <- list(rows=nrow(maps[[i]]), bytes=unname(file.size(path)),
                                  sha256=digest::digest(file=path, algo="sha256", serialize=FALSE))
        }
        manifest <- list(release=snapshot$release, commit=ref, tables=exported)
        writeLines(toJSON(manifest, auto_unbox=TRUE, pretty=TRUE), file.path(export_dir, "reference-export.json"))
        if (file.exists(destination) || !file.rename(export_dir, destination)) stop("Could not publish new export directory")
    }
    cat(toJSON(snapshot,auto_unbox=TRUE,pretty=TRUE),"\n")
}
main(commandArgs(trailingOnly=TRUE))
