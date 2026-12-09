# SPDX-License-Identifier: GPL-3.0-or-later
args <- commandArgs(trailingOnly = TRUE)
if (length(args) != 11L) stop("Unexpected driver arguments")
if (!requireNamespace("MatchIt", quietly = TRUE) || as.character(utils::packageVersion("MatchIt")) != args[11L]) {
    message("Configured R library must contain MatchIt ", args[11L])
    quit(status = 3)
}

run <- function() {
    input <- utils::read.delim(args[1L], header=TRUE, check.names=FALSE, quote="", comment.char="",
                               colClasses="character", na.strings=NULL, fill=FALSE)
    id <- args[2L]
    treatment <- args[3L]
    covariates <- strsplit(args[4L], ",", fixed=TRUE)[[1L]]
    selected <- c(id,treatment,covariates)
    if (anyDuplicated(names(input)) || anyDuplicated(selected) || !length(covariates) ||
        any(!nzchar(selected)) || !all(selected %in% names(input)))
        stop("Supply distinct existing ID, treatment and numeric covariate columns")
    ids <- input[[id]]
    if (!length(ids) || any(!nzchar(trimws(ids))) || anyDuplicated(ids))
        stop("Supply one nonempty unique ID per input row")
    treated <- input[[treatment]]
    if (!setequal(unique(treated), c("0","1"))) stop("Treatment must contain both 0 and 1")
    model_data <- data.frame(treated=as.integer(treated), row.names=ids)
    # Internal aliases keep arbitrary input headers out of R's formula parser.
    model_names <- paste0("cov", seq_along(covariates))
    for (j in seq_along(covariates)) {
        values <- suppressWarnings(as.numeric(input[[covariates[j]]]))
        if (any(!is.finite(values))) stop("Missing or nonnumeric values in ",covariates[j])
        model_data[[model_names[j]]] <- values
    }
    limits <- NULL
    if (nzchar(args[7L])) {
        tokens <- strsplit(strsplit(args[7L], ",", fixed=TRUE)[[1L]], "=", fixed=TRUE)
        if (any(lengths(tokens) != 2L)) stop("Supply calipers as name=width pairs")
        columns <- vapply(tokens, "[[", character(1), 1L)
        widths <- suppressWarnings(as.numeric(vapply(tokens, "[[", character(1), 2L)))
        if (anyDuplicated(columns) || !all(columns %in% covariates) || any(!is.finite(widths)) || any(widths<0))
            stop("Calipers require distinct covariate names and nonnegative finite widths")
        limits <- stats::setNames(widths, model_names[match(columns,covariates)])
    }
    warnings <- character()
    fit <- withCallingHandlers(
        MatchIt::matchit(stats::reformulate(model_names, response="treated"), data=model_data,
                         method="nearest", distance="glm", link="logit", estimand="ATT", replace=FALSE,
                         ratio=as.integer(args[5L]), discard=args[6L], reestimate=FALSE,
                         caliper=limits, std.caliper=identical(args[8L],"true"), m.order=args[9L]),
        warning=function(w) {
            warnings <<- c(warnings, conditionMessage(w))
            invokeRestart("muffleWarning")
        }
    )
    target <- args[10L]
    write_tsv <- function(data,file) {
        utils::write.table(data,file.path(target,file),sep="\t",quote=FALSE,row.names=FALSE,na="NA")
    }
    subclass <- as.character(fit$subclass)
    units <- data.frame(id=ids, treatment=fit$treat, distance=sprintf("%.17g",fit$distance),
                        discarded=ifelse(fit$discarded,"true","false"), subclass=subclass,
                        weights=sprintf("%.17g",fit$weights), row.names=NULL)
    stopifnot(identical(names(fit$treat),ids),nrow(units)==nrow(input))
    write_tsv(units,"units.tsv")
    # MatchIt rows follow treated input order; matrix columns identify matching rounds.
    mm <- fit$match.matrix
    picked <- which(!is.na(t(mm)),arr.ind=TRUE)
    treated_ids <- rownames(mm)[picked[,2L]]
    pairs <- data.frame(treated_id=treated_ids,control_id=mm[cbind(picked[,2L],picked[,1L])],
                        round=picked[,1L],subclass=subclass[match(treated_ids,ids)],row.names=NULL)
    write_tsv(pairs,"pairs.tsv")
    # Cross-check package outputs independently against the original match matrix.
    # Unreplaced ATT matching normalizes control weights to mean 1 among matched controls.
    focal_index <- match(pairs$treated_id,ids)
    control_index <- match(pairs$control_id,ids)
    control_class <- subclass[control_index]
    group_conflicts <- sum(is.na(pairs$subclass) | is.na(control_class) |
                           (!is.na(pairs$subclass) & !is.na(control_class) & pairs$subclass != control_class))
    counts <- tabulate(focal_index,nbins=length(ids))
    expected_weights <- numeric(length(ids))
    expected_weights[counts>0L] <- 1
    if (length(control_index)) {
        raw_weights <- 1/counts[focal_index]
        expected_weights[control_index] <- raw_weights/mean(raw_weights)
    }
    weight_errors <- abs(expected_weights-fit$weights)
    weight_conflicts <- sum(weight_errors > 1e-10*pmax(1,abs(expected_weights)))
    if (group_conflicts || weight_conflicts) {
        warnings <- c(warnings,sprintf(paste0("WARNING: upstream MatchIt %s returned %d pair/subclass conflicts and ",
                     "%d unit weights inconsistent with the normalized ATT weights implied by its match matrix. ",
                     "The outputs retain the original values. Check pairs.tsv against units.tsv before weighting. ",
                     "Re-run with --release 4.7.2 and its R library to compare corrected subclass assignments."),
                     args[11L],group_conflicts,weight_conflicts))
    }
    if (any(fit$weights==0))
        warnings <- c(warnings,sprintf("%d units have zero matching weight. Inspect discarded, subclass and match counts before using these results.",sum(fit$weights==0)))
    writeLines(unique(warnings),file.path(target,"matching-warnings.txt"))
    write_tsv(data.frame(metric=c("MatchIt","R","units","pairs","matched_focal","zero_weights","discarded",
                                  "pair_subclass_conflicts","matrix_weight_conflicts","max_matrix_weight_error"),
                         value=c(args[11L],R.version.string,length(ids),nrow(pairs),
                                 length(unique(pairs$treated_id)),sum(fit$weights==0),sum(fit$discarded),group_conflicts,
                                 weight_conflicts,sprintf("%.17g",max(weight_errors)))),"runtime.tsv")
}

tryCatch(run(),error=function(e) { message(conditionMessage(e)); quit(status=2) })
