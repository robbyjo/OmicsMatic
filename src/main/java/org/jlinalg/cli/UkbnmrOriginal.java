/* SPDX-License-Identifier: GPL-3.0-or-later */
package org.jlinalg.cli;

import java.io.IOException;
import java.io.InputStream;
import java.nio.charset.StandardCharsets;
import java.nio.file.Files;
import java.nio.file.Path;
import java.util.ArrayList;
import java.util.LinkedHashMap;
import java.util.List;
import java.util.Locale;
import java.util.Map;
import java.util.Set;
import java.util.zip.GZIPInputStream;
import org.apache.commons.csv.CSVFormat;

final class UkbnmrOriginal {
    private UkbnmrOriginal() {}

    static final String HELP = """
            ukbnmr correct-original --input RAW_FIELDS.tsv[.gz] --out NEW
              [--algorithm 1|2] [--remove-outlier-plates true|false] [--skip-biomarker-qc-flags true|false]
              [--rscript RSCRIPT] [--r-library DIR] [--timeout SECONDS]
            Runs installed ukbnmr 2.2 on UK Biobank field IDs, preserving the actual algorithm returned by the package.
            Use prepare-rap first for RAP Table Exporter field names. Default algorithm 2, remove outlier plates,
            and include QC flags. Requires the sample preparation and measurement fields for the chosen algorithm.
            """;
    static final Set<String> OPTIONS = Set.of("input","out","algorithm","remove-outlier-plates",
            "skip-biomarker-qc-flags","rscript","r-library","timeout");

    static void run(Map<String,String> opts, Path out, Map<String,Object> manifest,
                    List<String> warnings) throws Exception {
        Path input = Path.of(FollowupSupport.required(opts, "input")).toAbsolutePath().normalize();
        var inputPin = Impute5Original.Pin.read(input);
        int algorithm = FollowupSupport.integer(opts, "algorithm", 2, 1, 2);
        boolean remove = FollowupSupport.bool(opts, "remove-outlier-plates", true);
        boolean skipQc = FollowupSupport.bool(opts, "skip-biomarker-qc-flags", false);
        int timeout = FollowupSupport.integer(opts,"timeout",7200,1,604800);
        String rscript = FollowupSupport.executable(opts.getOrDefault("rscript", "Rscript"));
        String library = opts.containsKey("r-library")
                ? Path.of(opts.get("r-library")).toAbsolutePath().normalize().toString() : "";
        if (!library.isEmpty() && !Files.isDirectory(Path.of(library)))
            throw new VariantScoreAnalysis.Unavailable("Restore the directory supplied to --r-library, containing ukbnmr 2.2.");
        Path work = Files.createTempDirectory(out, "original-work-");
        Path log = out.resolve("original.log");
        try {
            Path source = input;
            if (input.toString().toLowerCase(Locale.ROOT).endsWith(".gz")) {
                source = work.resolve("input.tsv");
                try (InputStream stream = new GZIPInputStream(Files.newInputStream(input))) {
                    Files.copy(stream, source);
                }
            }
            Path script = Files.writeString(work.resolve("correct.R"), WORKER, StandardCharsets.UTF_8);
            int code = Impute5Original.process(List.of(rscript, "--vanilla", script.toAbsolutePath().toString(),
                    source.toString(), out.toAbsolutePath().toString(), Integer.toString(algorithm),
                    Boolean.toString(remove), Boolean.toString(skipQc), library), log, work, timeout);
            if (code == 3) throw new VariantScoreAnalysis.Unavailable(Impute5Original.diagnostic(log));
            if (code != 0) throw new IOException("ukbnmr correction failed. Check field IDs, sample processing data, "
                    + "available variation and the versioned R library. " + Impute5Original.diagnostic(log));
            Map<String,String> info = new LinkedHashMap<>();
            for (String line : Files.readAllLines(out.resolve("runtime.tsv"), StandardCharsets.UTF_8)) {
                String[] pair = line.split("\t", -1);
                if (pair.length != 2 || info.put(pair[0], pair[1]) != null)
                    throw new IOException("Invalid original runtime metadata.");
            }
            if (!"2.2".equals(info.get("ukbnmr")) || !Set.of("1","2").contains(info.getOrDefault("algorithm_used","")))
                throw new IOException("Original runtime did not return a recognized release and algorithm.");
            manifest.put("runtime", info);
            var expected = new ArrayList<>(List.of("biomarkers","sample_processing","log_offset","outlier_plate_detection"));
            if (!skipQc) expected.add("biomarker_qc_flags");
            validateTables(out, expected);
            Path messages = out.resolve("original-warnings.txt");
            if (Files.exists(messages)) warnings.addAll(Files.readAllLines(messages, StandardCharsets.UTF_8));
            if (algorithm != Integer.parseInt(info.get("algorithm_used")))
                warnings.add("The requested and returned QC algorithms differ. Use the reported algorithm_used when interpreting results.");
            inputPin.check();
            manifest.put("original_input_sha256", inputPin.sha256());
        } finally {
            FollowupSupport.removeTree(work);
        }
    }

    static void validateTables(Path out, List<String> expected) throws IOException {
        var seen = new java.util.HashSet<String>();
        try (var reader = Files.newBufferedReader(out.resolve("tables.tsv"));
             var index = CSVFormat.TDF.parse(reader)) {
            var rows = index.iterator();
            if (!rows.hasNext() || !rows.next().toList().equals(List.of("table","rows","columns")))
                throw new IOException("Invalid original table inventory.");
            while (rows.hasNext()) {
                var entry = rows.next();
                if (entry.size()!=3 || !expected.contains(entry.get(0)) || !seen.add(entry.get(0)))
                    throw new IOException("Unexpected or duplicate original table.");
                String name = entry.get(0);
                long n = Long.parseLong(entry.get(1));
                int columns = Integer.parseInt(entry.get(2));
                if (columns<1 || n<0 || (name.equals("biomarkers") && (n==0 || columns<3)))
                    throw new IOException("Empty or invalid upstream biomarker result.");
                try (var handle = Files.newBufferedReader(out.resolve(name + ".tsv"));
                     var table = CSVFormat.TDF.parse(handle)) {
                    var records = table.iterator();
                    if (!records.hasNext()) throw new IOException("Missing header in " + name);
                    var header = records.next();
                    if (header.size()!=columns || ((name.equals("biomarkers") || name.equals("biomarker_qc_flags"))
                            && !(header.get(0).equals("eid") && header.get(1).equals("visit_index"))))
                        throw new IOException("Upstream output header mismatch for " + name);
                    long count = 0;
                    while (records.hasNext()) {
                        if (records.next().size()!=columns) throw new IOException("Invalid row width in " + name);
                        count++;
                    }
                    if (n!=count) throw new IOException("Row count mismatch in " + name);
                }
            }
        }
        if (seen.size()!=expected.size()) throw new IOException("Missing original ukbnmr tables.");
    }

    private static final String WORKER = """
            a <- commandArgs(trailingOnly=TRUE)
            out <- a[[2]]
            if (nzchar(a[[6]])) .libPaths(c(a[[6]], .libPaths()))
            unavailable <- function(message) {
              cat(message, "\\n", file=stderr())
              quit(save="no", status=3L)
            }
            if (!requireNamespace("ukbnmr", quietly=TRUE))
              unavailable("Install ukbnmr 2.2 and its dependencies in the selected R library.")
            if (as.character(utils::packageVersion("ukbnmr")) != "2.2")
              unavailable("Select ukbnmr exactly 2.2 using --rscript and --r-library.")
            # A difftime result from newer data.table cannot enter release 2.2's log-duration regression.
            day <- data.table::as.IDate(c("2020-01-01", "2020-01-02"))
            if (inherits(day[2]-day[1], "difftime"))
              unavailable("This data.table returns difftime for date subtraction. Select the qualified R 4.3.2 and data.table 1.14.8 library for unchanged ukbnmr 2.2.")
            x <- withCallingHandlers(data.table::fread(file=a[[1]], sep="\\t", header=TRUE,
              na.strings=c("", "NA"), keepLeadingZeros=TRUE, check.names=FALSE, showProgress=FALSE),
              warning=function(w) stop("Reading the input TSV raised a warning; check encoding, field counts and quoting."))
            if (!nrow(x) || anyDuplicated(names(x))) stop("Provide a nonempty TSV with unique original column names.")
            requested <- as.integer(a[[3]])
            keep_flags <- a[[5]] != "true"
            observed <- character()
            result <- withCallingHandlers(ukbnmr::remove_technical_variation(x,
              version=requested, remove.outlier.plates=(a[[4]]=="true"), skip.biomarker.qc.flags=!keep_flags),
              warning=function(w) {
                observed <<- unique(c(observed, gsub("[\\r\\n]+"," ",conditionMessage(w))))
                invokeRestart("muffleWarning")
              })
            tables <- c("biomarkers", "sample_processing", "log_offset", "outlier_plate_detection",
                        if (keep_flags) "biomarker_qc_flags")
            if (!setequal(names(result),c(tables,"algorithm_version"))) stop("Unexpected ukbnmr 2.2 return shape.")
            if (!all(c("eid","visit_index") %in% names(result$biomarkers)) ||
                anyDuplicated(data.table::as.data.table(result$biomarkers)[, list(eid,visit_index)]))
              stop("Missing or ambiguous original participant/visit axes.")
            inventory <- lapply(tables, function(name) {
              d <- result[[name]]
              if (!is.data.frame(d)) stop("Invalid original table type.")
              data.table::fwrite(d, file.path(out, paste0(name,".tsv")), sep="\\t", na="NA", quote="auto")
              data.frame(table=name,rows=nrow(d),columns=ncol(d))
            })
            data.table::fwrite(do.call(rbind, inventory),file.path(out,"tables.tsv"),sep="\\t")
            info <- c(R=as.character(getRversion()), ukbnmr=as.character(utils::packageVersion("ukbnmr")),
                      data.table=as.character(utils::packageVersion("data.table")), MASS=as.character(utils::packageVersion("MASS")),
                      bit64=as.character(utils::packageVersion("bit64")), algorithm_requested=requested,
                      algorithm_used=result$algorithm_version, input_rows=nrow(x), input_columns=ncol(x))
            writeLines(paste(names(info),info,sep="\\t"), file.path(out,"runtime.tsv"), useBytes=TRUE)
            if (length(observed)) writeLines(enc2utf8(observed), file.path(out,"original-warnings.txt"),useBytes=TRUE)
            """;
}
