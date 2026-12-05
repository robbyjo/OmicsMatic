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
benchmark <- function(map) {
    inputs <- distinct(map, vocabulary_id, code)
    inputs$input_row <- seq_len(nrow(inputs))
    unmapped <- bind_rows(inputs, data.frame(vocabulary_id="UnmappedVocabulary", code="not-a-diagnosis-code",
                                             input_row=nrow(inputs)+1L))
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
        canonical <- paste0(paste0(reference$input_row,"\t",reference$phecode,"\n"),collapse="")
        list(output_rows=nrow(reference), distinct_phecodes=length(unique(reference$phecode)),
             ordered_input_row_phecode_sha256=sha(charToRaw(canonical)))
    }
    list(raw_map_rows=nrow(map), distinct_vocabulary_code_pairs=nrow(inputs),
         vocabularies=sort(unique(as.character(map$vocabulary_id))), added_unmapped_rows=1L,
         results=list(direct_distinct=run(FALSE,TRUE),direct_with_multiplicity=run(FALSE,FALSE),
                      rollup_distinct=run(TRUE,TRUE),rollup_with_multiplicity=run(TRUE,FALSE)))
}
snapshot <- list(release="0.99.6", commit=ref, source_files=lapply(payload,function(b) list(bytes=length(b),sha256=sha(b))),
                 rollup_rows=nrow(roll), cases=list(clinical_modification=benchmark(rdata(files[2])),
                                                   international_icd10=benchmark(rdata(files[3]))),
                 r_version=as.character(getRversion()), dplyr=as.character(packageVersion("dplyr")),
                 scope="Reference-code mapping and roll-up only. No participant records or association tests are included.")
cat(toJSON(snapshot,auto_unbox=TRUE,pretty=TRUE),"\n")
