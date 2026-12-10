# Prepare anonymous numeric plotting inputs from their published source workbooks.
# Rscript study_prepare.R STAGE
args <- commandArgs(trailingOnly = TRUE)
stopifnot(length(args) == 1)
setwd(args[1])
options(digits = 17)
sheet <- function(file, tab) as.data.frame(readxl::read_excel(file, sheet = tab))
save_table <- function(x, name) {
    write.table(x, name, sep = "\t", na = "NA", row.names = FALSE, quote = FALSE)
}
retina <- sheet("retina.xlsx", "Fig2a")
gene <- scan(text = paste(
    "RBPMS RBPMS2 SLC17A6 THY1 NEFL NEFM POU4F1 VSX1 VSX2 OTX2 GRM6 TRPM1",
    "CABP5 GRIK1 TFAP2A TFAP2B TFAP2C GAD1 GAD2 PAX6 ROBO1 SLC6A9 ONECUT1",
    "ONECUT2 LHX1 CALB1 VIM SLC4A3 WDR72 SAG PDC RCVRN GNGT1 GNGT2 NRL SLC1A3",
    "RLBP1 APOE GLUL SFRP2"), what = "", quiet = TRUE)
species <- strsplit("Human Macaque Marmoset Tree_shrew Mouse Rhabdomys Peromyscus Squirrel Sheep Cow Pig Ferret Opossum Lizard Chicken Zebrafish Lamprey", " ")[[1]]
classes <- c("RGC", "BC", "AC", "HC", "PR", "MG")
cells <- as.vector(outer(species, classes, paste, sep = "_"))
stopifnot(identical(retina$gene, rep(gene, length(cells))),
          identical(retina$variable, rep(cells, each = length(gene))))
exp <- suppressWarnings(as.numeric(retina$value))
stopifnot(identical(is.na(exp), retina$isNA == "Yes"), sum(is.na(exp)) == 528)
h <- startsWith(retina$variable, "Human_")
stopifnot(sum(h) == 240, all(is.finite(exp[h])), identical(range(exp[h]), c(0,1)))
save_table(data.frame(gene = retina$gene[h], class = retina$variable[h], expression = exp[h]), "p064-2a.tsv")

point <- sheet("figure_1.xlsx", "1C")
stopifnot(nrow(point) == 1015, all(is.na(point$sample)),
          all(is.finite(point$final_njuncs)), all(is.finite(point$final_nsomatic)))
save_table(data.frame(x = log1p(2 * point$final_njuncs), y = log1p(point$final_nsomatic),
                      junctions = point$final_njuncs, loose = point$final_nsomatic), "p129-1c.tsv")
lines <- sheet("figure_2.xlsx", "2B")
stopifnot(max(abs(lines$x + lines$bin)) == 0, length(unique(lines$type)) == 2,
          nrow(lines) == 100, max(abs(lines$norm.n - lines$count/lines$norm.factor)) < 1e-13)
save_table(data.frame(x = lines$x/1000, y = lines$norm.n, series = lines$type), "p129-2b.tsv")
profiles <- sheet("figure_2.xlsx", "2C")
raw <- as.data.frame(readRDS("loose-reads.rds"))
profile_source <- raw[raw$somatic == "somatic", names(profiles)]
key <- function(x) paste(x$read.strand,x$tumor,x$bin,sep = "/")
stopifnot(nrow(profiles) == 400, nrow(profile_source) == 400,
          !anyDuplicated(key(profile_source)), setequal(key(profiles), key(profile_source)))
profile_source <- profile_source[match(key(profiles), key(profile_source)), ]
numeric_cols <- c("bin", "n", "norm.factor", "norm.n", "x")
profile_difference <- max(abs(as.matrix(profiles[numeric_cols]) - as.matrix(profile_source[numeric_cols])))
stopifnot(profile_difference < 1e-8, all(profiles$x == -profiles$bin/1000))
save_table(data.frame(x = profiles$x, y = profiles$norm.n, series = profiles$tumor,
                      facet = profiles$read.strand), "p129-2c.tsv")

intervals <- sheet("figure_1.xlsx", "1B")
sim <- as.data.frame(readRDS("cncp.rds"))
methods <- c("JaBbA v1", "JaBbA v0", "ASCAT", "FACETS", "sequenza", "TITAN")
stopifnot(nrow(sim) == 2979, identical(levels(sim$method), methods), setequal(intervals$method, methods))
quantile_difference <- function(sims) {
    delta <- numeric()
    for (method in methods) {
        rows <- sims[as.character(sims$method) == method, ]
        expected <- intervals[intervals$method == method, ]
        for (variable in c("recall","precision")) {
            cols <- c(paste0(variable,".lower"), paste0("median.",variable), paste0(variable,".upper"))
            q <- quantile(rows[[paste0(variable,".cncp")]], c(0.25,0.5,0.75), na.rm = TRUE)
            delta <- c(delta, q - as.numeric(expected[cols]))
        }
    }
    max(abs(delta))
}
difference <- quantile_difference(sim)
stopifnot(difference < 1e-14)
save_table(intervals, "p129-1b.tsv")
qc <- list(retina_cells = nrow(retina), retina_missing = sum(is.na(exp)), retina_human = sum(h),
           retina_human_class_order = unique(retina$variable[h]), retina_gene_order = gene,
           retina_human_coordinates_in_full_panel = which(cells %in% unique(retina$variable[h])),
           retina_value_range = range(exp[h]), observed_anonymous_points = nrow(point),
           raw_and_worksheet_profile_rows = nrow(profiles), profile_max_numeric_difference = profile_difference,
           profile_bin_bp_range = range(profiles$bin), profile_x_kbp_range = range(profiles$x),
           normalization_max_difference = max(abs(lines$norm.n - lines$count / lines$norm.factor)),
           simulation_records = nrow(sim), simulation_purity_range = range(sim$purity),
           simulation_purity_values = length(unique(sim$purity)), simulation_method_levels = methods,
           simulation_max_quantile_difference = difference, simulation_qualifiers = 36,
           simulation_purity_at_least_half_max_quantile_difference = quantile_difference(sim[sim$purity >= 0.5, ]))
jsonlite::write_json(qc, "prepared.json", digits = NA, pretty = TRUE, auto_unbox = TRUE)
