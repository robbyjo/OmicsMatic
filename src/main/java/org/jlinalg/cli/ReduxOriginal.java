/* SPDX-License-Identifier: GPL-3.0-or-later */
package org.jlinalg.cli;

import static org.jlinalg.cli.AnalysisFileSupport.*;

import java.io.IOException;
import java.nio.file.Files;
import java.nio.file.Path;
import java.util.ArrayList;
import java.util.HashSet;
import java.util.List;
import java.util.Map;
import java.util.Set;
import java.util.stream.Collectors;

/** Runs an installed, version-matched r2redux without installing or changing any libraries. */
final class ReduxOriginal {
    private ReduxOriginal() {}

    static final Set<String> OPTIONS = Set.of("input", "outcome", "first", "second", "function",
            "expected", "nv", "version", "rscript", "library", "timeout", "out");
    private static final Set<String> VERSIONS = Set.of("1.0.15", "1.0.17", "1.0.18");

    // Column names never enter R. The first data column is y and v1/v2 index the remaining columns.
    private static final String SCRIPT = """
            options(warn=1)
            a <- commandArgs(trailingOnly=TRUE)
            lib <- if (a[1] == "-") .libPaths() else a[1]
            pkg <- find.package("r2redux", lib.loc=lib, quiet=TRUE)
            if (!length(pkg)) {
                message("Missing r2redux in the selected R library")
                quit(save="no", status=3)
            }
            version <- as.character(packageVersion("r2redux", lib.loc=lib))
            if (version != a[2]) stop("Expected r2redux ", a[2], ", found ", version,
                                     ". Select the matching installation with --library")
            ns <- loadNamespace("r2redux", lib.loc=lib)
            loaded <- normalizePath(getNamespaceInfo(ns, "path"))
            if (loaded != normalizePath(pkg[1]) || as.character(getNamespaceVersion(ns)) != version)
                stop("Loaded r2redux differs from the selected installation")
            dat <- read.table("data.tsv", header=FALSE, sep="\\t", colClasses="numeric")
            indices <- function(x) as.integer(strsplit(x, ",", fixed=TRUE)[[1]])
            v1 <- indices(a[4])
            v2 <- if (a[5] == "-") integer(0) else indices(a[5])
            nv <- as.numeric(a[6])
            result <- switch(a[3],
                r2_var = r2redux::r2_var(dat, v1, nv),
                r2_diff = r2redux::r2_diff(dat, v1, v2, nv),
                r_diff = r2redux::r_diff(dat, v1, v2, nv),
                r2_beta_var = r2redux::r2_beta_var(dat, v1, v2, nv),
                r2_enrich_beta = r2redux::r2_enrich_beta(dat, v1, v2, nv, as.numeric(a[7])),
                stop("Unsupported function"))
            valid <- function(x) {
                if (!length(x)) return(FALSE)
                if (!is.list(x)) return(is.numeric(x) && all(is.finite(x)))
                !is.null(names(x)) && all(nzchar(names(x))) && all(vapply(x, valid, logical(1)))
            }
            if (!is.list(result) || !valid(result))
                stop("r2redux returned a NULL, empty, unnamed, nonnumeric or nonfinite result")
            values <- unlist(result, recursive=TRUE, use.names=TRUE)
            writeLines(c(as.character(getRversion()), version, enc2utf8(loaded)), "runtime.txt", useBytes=TRUE)
            writeLines(c("statistic\\tvalue", paste(names(values), sprintf("%.17g", values), sep="\\t")),
                       "original.tsv")
            """;

    static void run(Map<String,String> opts, Path dir, Map<String,Object> manifest,
                    List<String> warnings) throws Exception {
        for (String option : opts.keySet())
            if (!OPTIONS.contains(option)) throw new IllegalArgumentException("Unsupported original option --" + option);
        String version = FollowupSupport.required(opts, "version");
        if (!VERSIONS.contains(version)) throw new IllegalArgumentException("Use --version 1.0.15, 1.0.17 or 1.0.18");
        String function = FollowupSupport.required(opts, "function");
        String outcome = FollowupSupport.required(opts, "outcome");
        List<String> first = predictors(opts, "first");
        List<String> second = opts.containsKey("second") ? predictors(opts, "second") : List.of();
        String expected = validate(function, first, second, opts);
        if (function.equals("r2_diff") && !version.equals("1.0.15") && first.size()==2
                && (second.size()==2 || !first.containsAll(second)))
            throw new VariantScoreAnalysis.Unavailable("r2redux " + version
                    + " leaves p2 undefined for this r2_diff comparison. Use a nested two-versus-one model "
                    + "only if appropriate or supply version 1.0.15 for its older output schema");
        List<String> columns = new ArrayList<>(first);
        for (String name : second) if (!columns.contains(name)) columns.add(name);
        if (columns.contains(outcome)) throw new IllegalArgumentException("--outcome cannot also be a predictor");
        int timeout = FollowupSupport.integer(opts, "timeout", 300, 1, Integer.MAX_VALUE);
        String rscript = opts.containsKey("rscript")
                ? FollowupSupport.executable(FollowupSupport.required(opts, "rscript")) : "Rscript";
        String library = opts.containsKey("library")
                ? Path.of(FollowupSupport.required(opts, "library")).toAbsolutePath().normalize().toString() : "-";
        Pin source = input(opts, "input");
        manifest.put("input_table_sha256", source.sha256());
        manifest.put("r2redux_function", function);
        manifest.put("r2redux_requested_version", version);
        manifest.put("outcome", outcome);
        manifest.put("first", first);
        manifest.put("second", second);
        if (!expected.equals("-")) manifest.put("expected", Double.parseDouble(expected));
        Path work = Files.createTempDirectory(dir, "r2redux-");
        try {
            int rows = prepare(source, outcome, columns, work.resolve("data.tsv"));
            int nv = FollowupSupport.integer(opts, "nv", rows, 1, Integer.MAX_VALUE);
            manifest.put("input_rows", rows);
            manifest.put("nv", nv);
            if (nv != rows) warnings.add("Using --nv " + nv + " for " + rows + " observations. Verify this sample size.");
            if (!library.equals("-") && !Files.isDirectory(Path.of(library)))
                throw new VariantScoreAnalysis.Unavailable("Supply --library DIRECTORY containing r2redux " + version);
            Path script = Files.writeString(work.resolve("run.R"), SCRIPT);
            manifest.put("rscript", rscript);
            manifest.put("adapter_script_sha256", FollowupSupport.hash(script));
            Path log = work.resolve("R.log");
            int status = process(List.of(rscript, "--vanilla", "run.R", library, version, function,
                    indices(columns, first), indices(columns, second), Integer.toString(nv), expected), log, work, timeout);
            source.check();
            String message = diagnostic(log);
            if (status == 3) throw new VariantScoreAnalysis.Unavailable(
                    "Provide r2redux " + version + " with --library DIRECTORY for this Rscript. " + message);
            if (status != 0) throw new IOException("r2redux " + version + " " + function + " exited " + status + ". " + message);
            if (!message.isEmpty()) warnings.add("Review R diagnostics for " + function + ". " + message);
            Path runtime = work.resolve("runtime.txt");
            if (!Files.isRegularFile(runtime)) throw new IOException("Rscript returned no runtime provenance");
            var info = Files.readAllLines(runtime);
            if (info.size() != 3 || info.get(0).isBlank() || !version.equals(info.get(1)) || info.get(2).isBlank())
                throw new IOException("Invalid R runtime provenance or incorrect r2redux version");
            manifest.put("r_version", info.get(0));
            manifest.put("r2redux_version", info.get(1));
            manifest.put("r2redux_package", info.get(2));
            Path results = work.resolve("original.tsv");
            manifest.put("statistics", validateResults(results));
            Files.move(results, dir.resolve("original.tsv"));
        } finally {
            FollowupSupport.removeTree(work);
        }
    }

    private static List<String> predictors(Map<String,String> opts, String key) {
        var names = List.of(FollowupSupport.required(opts, key).split(",", -1));
        if (names.stream().anyMatch(String::isBlank) || new HashSet<>(names).size() != names.size())
            throw new IllegalArgumentException("Use unique, nonempty column names in --" + key);
        return names;
    }

    private static String validate(String function, List<String> first, List<String> second,
                                   Map<String,String> opts) {
        if (!function.equals("r2_enrich_beta") && opts.containsKey("expected"))
            throw new IllegalArgumentException("--expected applies only to r2_enrich_beta");
        switch (function) {
            case "r2_var" -> {
                if (!second.isEmpty()) throw new IllegalArgumentException("Omit --second for r2_var");
            }
            case "r2_diff", "r_diff" -> {
                if (second.isEmpty() || first.size() > 2 || second.size() > first.size()
                        || (first.size() == second.size() && first.containsAll(second)))
                    throw new IllegalArgumentException("Supply distinct --first and --second models with 1 vs 1, 2 vs 1 or 2 vs 2 predictors");
            }
            case "r2_beta_var", "r2_enrich_beta" -> {
                if (first.size() != 1 || second.size() != 1 || first.equals(second))
                    throw new IllegalArgumentException("Supply one distinct predictor each for --first and --second");
                if (function.equals("r2_enrich_beta")) {
                    FollowupSupport.required(opts, "expected");
                    double expected = FollowupSupport.number(opts, "expected", Double.NaN);
                    if (expected < 0 || expected > 1) throw new IllegalArgumentException("--expected must be in [0,1]");
                    return Double.toString(expected);
                }
            }
            default -> throw new IllegalArgumentException("Unsupported r2redux --function " + function);
        }
        return "-";
    }

    private static String indices(List<String> columns, List<String> model) {
        if (model.isEmpty()) return "-";
        return model.stream().map(name -> Integer.toString(columns.indexOf(name) + 1)).collect(Collectors.joining(","));
    }

    private static int prepare(Pin source, String outcome, List<String> predictors, Path matrix) throws IOException {
        var names = new ArrayList<String>();
        names.add(outcome);
        names.addAll(predictors);
        int n = 0;
        double[] initial = new double[names.size()];
        boolean[] varies = new boolean[names.size()];
        try (var input = open(source.path(), names.toArray(String[]::new));
             var output = Files.newBufferedWriter(matrix)) {
            for (var row : input) {
                for (int i = 0; i < names.size(); i++) {
                    String name = names.get(i);
                    double value = number(field(row, name), name + " at row " + row.getRecordNumber());
                    if (n == 0) initial[i] = value;
                    else if (value != initial[i]) varies[i] = true;
                    if (i > 0) output.write('\t');
                    output.write(Double.toString(value));
                }
                output.write('\n');
                n++;
            }
        }
        source.check();
        if (n < 3) throw new IOException("Supply at least three complete observations");
        for (int i = 0; i < names.size(); i++)
            if (!varies[i]) throw new IOException("Constant column " + names.get(i));
        return n;
    }

    static int validateResults(Path results) throws IOException {
        if (!Files.isRegularFile(results)) throw new IOException("Rscript returned no original.tsv");
        var names = new HashSet<String>();
        try (var table = open(results, "statistic", "value")) {
            if (!table.getHeaderNames().equals(List.of("statistic", "value")))
                throw new IOException("Unexpected original.tsv header");
            for (var row : table) {
                String statistic = field(row, "statistic");
                if (!names.add(statistic)) throw new IOException("Duplicate r2redux statistic " + statistic);
                number(field(row, "value"), statistic);
            }
        }
        if (names.isEmpty()) throw new IOException("Empty r2redux result");
        return names.size();
    }
}
