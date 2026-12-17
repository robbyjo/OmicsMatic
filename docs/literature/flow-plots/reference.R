# Run only from verify.py in a temporary directory.
options(digits=17)
packages <- c("circlize", "ggalluvial", "ggplot2")
versions <- vapply(packages, function(p) as.character(packageVersion(p)), character(1))
writeLines(c(R.version.string, paste(packages, versions)), "runtime.txt")
write_result <- function(x, name) write.table(x, paste0(name,".ref"), row.names=FALSE, quote=FALSE, sep="\t")
read_table <- function(name) read.delim(paste0(name,".tsv"), check.names=FALSE, na.strings=NULL,
                                        colClasses="character", fileEncoding="UTF-8")
suppressPackageStartupMessages(library(circlize))
pdf(NULL)
sector_table <- function(tag) {
    cell <- function(k) {
        meta <- function(v) get.cell.meta.data(v, k, 1)
        data.frame(sector=k, start=meta("xlim")[1], end=meta("xlim")[2],
                   angle_start=meta("cell.start.degree"), angle_end=meta("cell.end.degree"))
    }
    write_result(do.call(rbind, lapply(get.all.sector.index(), cell)), paste0(tag, "_sectors"))
}
for (name in c("chords", "weighted")) {
    d <- read_table(name)
    d$weight <- as.numeric(d$weight)
    for (mode in c("default", "asis", "weight")) {
        tag <- paste(name, mode, sep="_")
        key <- if (mode == "weight") TRUE else mode
        x <- chordDiagramFromDataFrame(d[,2:4], link.sort=key, annotationTrack="grid", reduce=0)
        write_result(data.frame(id=d$id, x[, c("rn","cn","value1","o1","o2","x1","x2")]), tag)
        sector_table(tag)
        circos.clear()
    }
}
for (name in c("pairs","circos")) {
    cir <- name == "circos"
    sectors <- read_table(if (cir) "karyotype" else "bounds")
    limits <- cbind(as.numeric(sectors$start), as.numeric(sectors$end))
    circos.par(start.degree=if (cir) 90 else 0, gap.degree=1,
               cell.padding=c(0,0,0,0), track.margin=c(0,0))
    circos.initialize(factor(sectors$sector, levels=sectors$sector), xlim=limits)
    circos.trackPlotRegion(ylim=c(0,1), track.height=0.1)
    sector_table(name)
    angle <- function(s, x) {
        vapply(seq_along(x), function(i) {
            circlize::circlize(as.numeric(x[i]), 0, sector.index=s[i], track.index=1)[1,1]
        }, numeric(1))
    }
    d <- read_table(name)
    for (k in c("start1","start2","end1","end2")) d[[k]] <- as.numeric(d[[k]])
    circos.genomicLink(d[, c("source","start1","end1")], d[, c("target","start2","end2")],
                       rou1=0.9, rou2=0.9)
    write_result(data.frame(d, angle_start1=angle(d$source, d$start1), angle_end1=angle(d$source, d$end1),
                            angle_start2=angle(d$target, d$start2), angle_end2=angle(d$target, d$end2)), name)
    if (cir) {
        b <- read_table("values")
        write_result(data.frame(b, max=max(as.numeric(b$value)), angle_start=angle(b$sector,b$start),
                                angle_end=angle(b$sector,b$end)), "values")
    }
    circos.clear()
}
# ggalluvial 0.12.6, wide-form input. The numeric TSV weight maps to the y
# aesthetic. Mapping it to ggplot's weight instead would leave unit thicknesses.
suppressPackageStartupMessages(library(ggalluvial))

alluvial_reference <- function(name) {
    previous <- Sys.getlocale("LC_COLLATE")
    on.exit(Sys.setlocale("LC_COLLATE", previous), add = TRUE)
    stopifnot(nzchar(Sys.setlocale("LC_COLLATE", "C")))
    tab <- read_table(name)
    stages <- setdiff(names(tab), c("id", "weight"))
    stopifnot(length(stages) == 2L, !anyDuplicated(tab$id), nrow(tab) > 0L)
    # Tableau 10, recycled for these tables with more than ten source levels.
    tableau <- c("#4E79A7", "#F28E2B", "#E15759", "#76B7B2", "#59A14F",
                 "#EDC948", "#B07AA1", "#FF9DA7", "#9C755F", "#BAB0AC")
    for (mode in c("alphabetical", "input")) {
        level_order <- function(x) {
            x <- as.character(x)
            factor(x, levels = if (mode == "input") unique(x) else sort(unique(x)))
        }
        d <- data.frame(source = level_order(tab[[stages[1L]]]),
                        target = level_order(tab[[stages[2L]]]),
                        mass = as.numeric(tab$weight))
        stopifnot(all(is.finite(d$mass)), all(d$mass > 0), !anyNA(d))
        g <- ggplot2::ggplot(d, ggplot2::aes(axis1 = source, axis2 = target, y = mass)) +
            ggalluvial::geom_alluvium(ggplot2::aes(fill = source)) +
            ggalluvial::geom_stratum() +
            ggplot2::scale_fill_manual(values = rep(tableau, length.out = nlevels(d$source)))
        layers <- ggplot2::ggplot_build(g)$data
        positions <- function(z) {
            data.frame(x = as.integer(z$x), stage = stages[as.integer(z$x)],
                       stratum = as.character(z$stratum), deposit = z$deposit,
                       weight = z$count, ymin = z$ymin, y = z$y, ymax = z$ymax,
                       prop = z$prop, stringsAsFactors = FALSE)
        }
        # Restore row identity after ggalluvial's fill-based drawing order.
        z <- layers[[1L]]
        i <- as.integer(z$alluvium)
        lodes <- data.frame(id = tab$id[i], alluvium = i, positions(z), fill = z$fill)
        strata <- positions(layers[[2L]])
        tag <- paste(name, mode, sep = "_")
        write_result(strata[order(strata$x, strata$deposit), ], paste0(tag, "_strata"))
        write_result(lodes[order(lodes$x, lodes$alluvium), ], paste0(tag, "_lodes"))
    }
}
alluvial_reference("P086")
alluvial_reference("P165")

dev.off()
