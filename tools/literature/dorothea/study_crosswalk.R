# Compare ordered human TF/target pairs in the P169 engine with the public R collection.
suppressPackageStartupMessages(library(data.table))
suppressPackageStartupMessages(library(jsonlite))
args <- commandArgs(trailingOnly = TRUE)
if (length(args) != 5L) {
    stop("usage: study_crosswalk.R historical.rds resource-dir visible-arrows.tsv query-resolution.tsv new-out-dir")
}
out <- args[5L]
if (file.exists(out) || !dir.create(out)) stop("output directory must be new")
resources <- c(historical = args[1L], global = file.path(args[2L], "human-global.tsv"),
               pancancer = file.path(args[2L], "human-pancancer.tsv"),
               figure = args[3L], resolution = args[4L])
expected <- c("fa81771906b6220ab3bbdba00517af236de53f5e0a7e6ec52d285021c07f9e13",
              "fdfc5928e0b46d8e0b28f77ce71796117234f912cd94eeb8d852ae674fca9d4f",
              "f5b2151fcad41e9dbc9cf058c999d1c60a6a2b75ce2a33f0101964c58948cb52",
              "8f7561d306e3fa151859d8843d04f860d73c9424b15c788f7502e764460aa00d",
              "b7befa3b82bd44949af0e664ad0e8d719eafa65948ec555140121d2732afa3f4")
digest <- function(path) strsplit(system2("sha256sum", shQuote(path), stdout=TRUE), " ")[[1L]][1L]
hashes <- vapply(resources, digest, character(1))
stopifnot(identical(unname(hashes), expected))
historical <- readRDS(resources["historical"])
figure <- fread(resources["figure"])
query <- fread(resources["resolution"])
figure4 <- unique(na.omit(query[query_set == "figure4"]$resolved_symbol))
both <- unique(na.omit(query[query_set == "figure4_and_supplementary_table6"]$resolved_symbol))
stopifnot(length(figure4) == 205L, length(both) == 379L, nrow(figure) == 29L)

modes <- c(Stimulation=1L, Repression=-1L)
grades <- LETTERS[1:5]
count_grades <- function(x) as.list(setNames(as.integer(table(factor(x, levels=grades))), grades))
compare <- function(group) {
    h <- as.data.table(historical[[group]])[, .(tf=regulator, target, source=interaction_sources,
              historical_grade=confidence_level, historical_mode=as.character(mode_of_regulation))]
    s <- fread(resources[group])[, .(tf, target, package_grade=confidence, package_mor=mor)]
    stopifnot(!anyDuplicated(h, by=c("tf","target")), !anyDuplicated(s, by=c("tf","target")),
              all(h$historical_grade %in% grades), all(s$package_grade %in% grades),
              all(s$package_mor %in% c(-1, 1)))
    common <- merge(h, s, by=c("tf","target"))
    source_strings <- unique(h$source)
    # Inspect every literal source token once. The suffix identifies sources used by DoRothEA.
    tokens <- strsplit(source_strings, "; ", fixed=TRUE)
    has <- function(f) vapply(tokens, f, logical(1))[match(h$source,source_strings)]
    is_dorothea <- function(z) z == "DoRothEA" | endsWith(z, "_DoRothEA") | z == "DoRothEA_hs_pancancer"
    exact_token <- has(function(z) "DoRothEA" %in% z)
    family <- has(function(z) any(is_dorothea(z)))
    external <- has(function(z) any(!is_dorothea(z)))
    cross <- common[, .(pairs=.N), by=.(historical_grade, package_grade)][order(historical_grade, package_grade)]
    summary <- list(historical_rows=nrow(h), official_rows=nrow(s),
        historical_tf=uniqueN(h$tf), historical_targets=uniqueN(h$target),
        historical_grades=count_grades(h$historical_grade), official_grades=count_grades(s$package_grade),
        historical_mode_by_grade=h[, .(pairs=.N), by=.(historical_grade,historical_mode)][order(historical_grade,historical_mode)],
        sources=list(any_dorothea_family_token=sum(family),
          literal_DoRothEA_token=sum(exact_token),
          additional_source_outside_dorothea_family=sum(external),
          exact_CollecTRI_token=sum(has(function(z) "CollecTRI" %in% z)),
          distinct_source_strings=length(source_strings),
          source_strings_without_literal_DoRothEA=if (group=="global") sort(unique(h$source[!exact_token])) else NULL,
          grades_without_literal_DoRothEA=if (group=="global") count_grades(h$historical_grade[!exact_token]) else NULL),
        shared_ordered_pairs=nrow(common), historical_only=nrow(h)-nrow(common), official_only=nrow(s)-nrow(common),
        paired_grade_table=cross, shared_pairs_equal_grade=sum(common$historical_grade==common$package_grade),
        shared_pairs_both_A_to_D=common[historical_grade!="E" & package_grade!="E", .N],
        shared_pairs_with_historical_mode=common[!is.na(historical_mode), .N],
        shared_modes_agree=common[!is.na(historical_mode),sum(unname(modes[historical_mode])==package_mor)],
        all_keys_match_in_source_order=identical(h$tf,s$tf) && identical(h$target,s$target))
    select <- copy(figure[collection==group])
    select[,transcription_order:=.I]
    select <- merge(merge(select,h,by=c("tf","target"),all.x=TRUE),s,by=c("tf","target"),all.x=TRUE)
    setorder(select,transcription_order)
    select[,transcription_order:=NULL]
    select[,both_in_figure4 := tf %in% figure4 & target %in% figure4]
    select[,both_in_union := tf %in% both & target %in% both]
    stopifnot(!anyNA(select$historical_grade), all(select$historical_grade != "E"),
              all(select$both_in_union), identical(select$displayed_mode,select$historical_mode))
    summary$visible_arrows <- list(checked=nrow(select), historically_present_at_D=nrow(select),
        both_query_endpoints_figure4=sum(select$both_in_figure4), both_query_endpoints_union=sum(select$both_in_union),
        official_pair_present=sum(!is.na(select$package_grade)), official_pair_present_at_D=sum(select$package_grade %in% grades[1:4]),
        identical_nonmissing_grade=sum(select$historical_grade==select$package_grade,na.rm=TRUE),
        published_signs_agree_with_package=sum(unname(modes[select$displayed_mode])==select$package_mor,na.rm=TRUE),
        historical_grades=count_grades(select$historical_grade))
    list(summary=summary,rows=select)
}
outputs <- lapply(c("pancancer","global"), compare)
names(outputs) <- c("pancancer","global")
arrows <- rbindlist(lapply(outputs, "[[", "rows"))
fwrite(arrows,file.path(out,"P169-FIGURE-ARROWS.tsv"),sep="\t",quote=FALSE,na="NA")
report <- list(study="P169", doi="10.1038/s41588-024-01900-w", status="PASS",
    join_key=c("unaltered regulator symbol","unaltered target symbol"),
    original_R_resource="Bioconductor dorothea 1.16.0 (comparison release), commit 2ec02fd85a92889706e8aba38a6d7c28f10aeac5",
    wrapper="Galaxy oncoEnrichR 1.4.2.1; R engine 1.4.2",
    wrapper_default="A through D", study_reported_grade_cutoff=NULL,
    provenance=list(input_sha256=as.list(hashes), figure_arrow_output_sha256=digest(file.path(out,"P169-FIGURE-ARROWS.tsv"))),
    collections=lapply(outputs, "[[", "summary"))
write_json(report,file.path(out,"P169-CROSSWALK.json"),pretty=TRUE,auto_unbox=TRUE,null="null",na="null")
