# Extract only exon-level matching data from the public MosCoverY v1 research release.
# Run Rscript --vanilla study_inputs.R SOURCE_DIR NEW_INPUT_DIR.
args <- commandArgs(trailingOnly = TRUE)
stopifnot(length(args) == 2L)
source_dir <- args[[1]]
dest <- args[[2]]
stopifnot(!dir.exists(dest), dir.create(dest, recursive = TRUE))
env <- new.env(parent = emptyenv())
load(file.path(source_dir, ".RData"), envir = env)
x <- env$exome
fit <- env$matched
stopifnot(identical(names(x), c("CHR", "start", "end", "length", "GC", "chrY")),
          identical(x$length, x$end - x$start), all(x$GC == round(x$GC, 2L)),
          all(x$chrY == as.integer(x$CHR == "chrY")))
id <- rownames(x)
stopifnot(anyDuplicated(id) == 0L, identical(names(fit$weights), id),
          identical(names(fit$treat), id), all(x$chrY == fit$treat),
          all(fit$X$GC == x$GC), all(fit$X$length == x$length))
control_file <- "xgen_plus_spikein.GRCh38.mcas.count.bed"
candidates <- read.table(file.path(source_dir, control_file), header=TRUE)
selected <- with(candidates, which(!CHR %in% c("chrX","chrY") & n_gain <= 10 & n_loss <= 10))
strict <- with(candidates, which(!CHR %in% c("chrX","chrY") & n_gain < 10 & n_loss < 10))
selected_pos <- candidates[selected, c("CHR","start","end")]
y_file <- "xgen_plus_spikein_chrY_singleCopyGenes.GRCh38.bed"
y <- read.table(file.path(source_dir, y_file), sep="\t")
names(y) <- c("CHR","start","end")
for (column in names(y)) {
    stopifnot(identical(x[x$chrY==1, column], y[[column]]),
              identical(x[x$chrY==0, column], selected_pos[[column]]))
}
stopifnot(all(round(env$chYexons$GC, 2L) == x$GC[x$chrY == 1L]))
emit <- function(obj, name) {
    num <- vapply(obj, is.double, logical(1))
    obj[num] <- lapply(obj[num], function(v) ifelse(is.na(v), NA_character_, sprintf("%.17g",v)))
    write.table(obj, file.path(dest,name), sep="\t", row.names=FALSE, col.names=TRUE,
                quote=FALSE, na="", eol="\n")
}
emit(data.frame(id=id,x,check.names=FALSE), "exons.tsv")
emit(data.frame(id=id, treatment=x$chrY, distance=unname(fit$distance),
                discarded=ifelse(fit$discarded, "true", "false"), subclass=as.character(fit$subclass),
                weights=unname(fit$weights)), "historical-units.tsv")
mm <- fit$match.matrix
slots <- which(!is.na(mm), arr.ind=TRUE)
pairs <- data.frame(treated_id=rownames(mm)[slots[,1]],control_id=mm[slots],
                    round=slots[,2],subclass=as.character(fit$subclass[rownames(mm)[slots[,1]]]))
emit(pairs[order(slots[,1],slots[,2]),], "historical-pairs.tsv")
stopifnot(!anyDuplicated(pairs$control_id), all(pairs$control_id %in% id),
          all(pairs$treated_id %in% id))
emit(data.frame(parameter=c(names(fit$model$coefficients),paste("caliper",names(fit$caliper)),
                            "eligible_controls_inclusive","eligible_controls_strict",
                            "all_autosomal_count_rows_with_missing_gain_or_loss"),
                value=c(fit$model$coefficients,fit$caliper,length(selected),length(strict),
                        with(candidates,sum(!CHR %in% c("chrX","chrY") & (is.na(n_gain)|is.na(n_loss)))))),
     "historical-settings.tsv")
cat(nrow(x), "exons,", nrow(pairs), "selected pairs,", length(selected)-length(strict),
    "extra candidate controls when the authors' inclusive code is used.\n")
