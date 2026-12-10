/* Copyright (C) 2026 JLinAlg contributors. SPDX-License-Identifier: GPL-3.0-or-later */
package org.jlinalg.cli;

import java.io.IOException;
import java.io.PrintStream;
import java.nio.file.Files;
import java.nio.file.Path;
import java.util.ArrayList;
import java.util.HashSet;
import java.util.List;
import java.util.Map;
import java.util.Set;
import org.apache.commons.csv.CSVFormat;
import org.apache.commons.csv.CSVParser;
import org.apache.commons.csv.CSVRecord;
import org.jlinalg.regression.RBinomialLine;

final class DupRadarNative {
    private DupRadarNative() {}

    static final String HELP = """
        dupradar rates --counts FILE --mapped-multi N --mapped-unique N --out NEW
          Count TSV columns: ID, geneLength, allCountsMulti, filteredCountsMulti, allCounts, filteredCounts.
          Use unfiltered featureCounts mapped totals (sum of all statuses except Unassigned_Unmapped).
          Writes rates.tsv with all 14 analyzeDuprates fields including PKMMulti.
        dupradar fit --rates FILE --out NEW
          Use ID, RPK, dupRate from rates.tsv or an exported dupRadar table.
          Writes fit.tsv and fitted.tsv for the unit-weight model dupRate ~ log10(RPK).
          Package intercept and slope are exp(log coefficients). See WARNINGS.md for undefined results.
        """;
    private static final List<String> COUNTS = List.of("ID", "geneLength", "allCountsMulti",
            "filteredCountsMulti", "allCounts", "filteredCounts");
    private static final String[] RATE_HEADER = {"ID","geneLength","allCountsMulti","filteredCountsMulti",
            "dupRateMulti","dupsPerIdMulti","RPKMulti","PKMMulti","allCounts","filteredCounts",
            "dupRate","dupsPerId","RPK","RPKM"};
    private static final CSVFormat TSV = CSVFormat.TDF.builder().setHeader().setSkipHeaderRecord(true)
            .setAllowMissingColumnNames(true).get();

    static int run(String op, String[] args, PrintStream out, PrintStream err) {
        if (args.length == 0 || (args.length == 1 && Set.of("--help", "-h", "help").contains(args[0]))) {
            out.print(HELP);
            return 0;
        }
        try {
            boolean fit = op.equals("fit");
            if (!fit && !op.equals("rates")) throw new IllegalArgumentException("Choose rates or fit");
            var allowed = fit ? Set.of("out","rates") : Set.of("out","counts","mapped-multi","mapped-unique");
            var opts = FollowupSupport.options(args, allowed);
            return VariantScoreAnalysis.execute("dupradar", op, opts, out, err, (work, meta, warnings) -> {
                String key = fit ? "rates" : "counts";
                Path input = Path.of(FollowupSupport.required(opts, key));
                if (!Files.isRegularFile(input)) throw new VariantScoreAnalysis.Unavailable("Restore the --" + key + " TSV at " + input);
                String hash = FollowupSupport.hash(input);
                try (var reader = FollowupSupport.textReader(input); var table = TSV.parse(reader)) {
                    var header = table.getHeaderNames();
                    var required = fit ? List.of("ID","dupRate","RPK") : COUNTS;
                    if (!header.containsAll(required) || new HashSet<>(header).size() != header.size())
                        throw new IOException("Expected unique TSV headers including " + String.join(", ", required));
                    if (fit) fit(table, work, meta, warnings);
                    else rates(table, opts, work, meta, warnings);
                }
                if (!hash.equals(FollowupSupport.hash(input))) throw new IOException("Input changed during analysis: " + input);
                meta.put("input_sha256", hash);
            });
        } catch (IllegalArgumentException ex) {
            err.println("FAIL2. " + ex.getMessage() + ". See dupradar --help.");
            return 2;
        }
    }

    private static String id(CSVRecord row) throws IOException {
        if (!row.isConsistent()) throw new IOException("Wrong number of columns on data row " + row.getRecordNumber());
        String id = row.get("ID");
        if (id.isBlank()) throw new IOException("Empty ID on data row " + row.getRecordNumber());
        return id;
    }

    private static double number(CSVRecord row, String column) throws IOException {
        String value = row.get(column).strip();
        try {
            return switch (value) {
                case "NA", "NaN", "" -> Double.NaN;
                case "Inf", "+Inf" -> Double.POSITIVE_INFINITY;
                case "-Inf" -> Double.NEGATIVE_INFINITY;
                default -> Double.parseDouble(value);
            };
        } catch (NumberFormatException ex) {
            throw new IOException("Invalid " + column + " on data row " + row.getRecordNumber() + ": " + value);
        }
    }

    private static String formatted(double x) {
        if (x == Double.POSITIVE_INFINITY) return "Inf";
        if (x == Double.NEGATIVE_INFINITY) return "-Inf";
        return Double.toString(x);
    }

    private static long mapped(Map<String,String> opts, String key) throws IOException {
        String value = FollowupSupport.required(opts, key);
        try {
            long total = Long.parseLong(value);
            if (total >= 0 && total <= (1L << 53)) return total;
        } catch (NumberFormatException ignored) { }
        throw new IOException("--" + key + " must be a nonnegative mapped status total (integer up to 2^53).");
    }

    private record Counts(double all, double filtered, double duplicates, double rate, double rpk, double rpkm) {}

    private static Counts counts(CSVRecord row, String suffix, double length, long mapped) throws IOException {
        double all = number(row, "allCounts" + suffix);
        double filtered = number(row, "filteredCounts" + suffix);
        if (!Double.isFinite(all) || !Double.isFinite(filtered) || filtered < 0 || filtered > all)
            throw new IOException("Expected finite 0 <= filteredCounts" + suffix + " <= allCounts" + suffix
                    + " on data row " + row.getRecordNumber());
        if (mapped == 0 && all > 0) throw new IOException("Positive assigned count with zero mapped total on row "
                + row.getRecordNumber() + ". Check the total for " + (suffix.isEmpty() ? "unique" : "multi") + " mappings.");
        double duplicates = all - filtered;
        double rpk = all * (1000.0 / length);
        return new Counts(all, filtered, duplicates, duplicates / all, rpk, rpk * (1000000.0 / mapped));
    }

    private static void rates(CSVParser table, Map<String,String> options, Path work,
                              Map<String,Object> meta, List<String> warnings) throws IOException {
        long multiMapped = mapped(options, "mapped-multi");
        long uniqueMapped = mapped(options, "mapped-unique");
        Set<String> ids = new HashSet<>();
        int noMulti = 0;
        int noUnique = 0;
        try (var output = VariantScoreAnalysis.output(work, "rates.tsv", RATE_HEADER)) {
            for (CSVRecord row : table) {
                String id = id(row);
                if (!ids.add(id)) throw new IOException("Repeated gene ID on data row " + row.getRecordNumber());
                double length = number(row, "geneLength");
                if (!Double.isFinite(length) || length <= 0 || length != Math.rint(length) || length > (1L << 53))
                    throw new IOException("geneLength must be a positive integer in bases on data row " + row.getRecordNumber());
                Counts multi = counts(row, "Multi", length, multiMapped);
                Counts unique = counts(row, "", length, uniqueMapped);
                if (multi.all == 0) noMulti++;
                if (unique.all == 0) noUnique++;
                output.printRecord(id, (long)length, multi.all, multi.filtered, formatted(multi.rate),
                        multi.duplicates, multi.rpk, formatted(multi.rpkm), unique.all, unique.filtered,
                        formatted(unique.rate), unique.duplicates, unique.rpk, formatted(unique.rpkm));
            }
        }
        if (ids.isEmpty()) warnings.add("The count table has no genes. Check the annotation and the four featureCounts runs.");
        if (noMulti + noUnique > 0) warnings.add("Zero all-count denominators give NaN duplication rates: "
                + noMulti + " genes with multimappers included, " + noUnique + " with multimappers excluded.");
        if (multiMapped == 0 || uniqueMapped == 0) warnings.add("A zero mapped library total makes the corresponding RPKM undefined. Check the featureCounts status table.");
        meta.put("genes", ids.size());
        meta.put("mapped_multi", multiMapped);
        meta.put("mapped_unique", uniqueMapped);
    }

    private record Gene(long row, String id, double x, double y) {}

    private static void fit(CSVParser table, Path work, Map<String,Object> meta, List<String> warnings) throws IOException {
        List<Gene> genes = new ArrayList<>();
        int total = 0;
        boolean allZero = true;
        boolean allOne = true;
        for (CSVRecord row : table) {
            total++;
            String id = id(row);
            double x = Math.log10(number(row, "RPK"));
            double y = number(row, "dupRate");
            if (Double.isNaN(x) || Double.isNaN(y)) continue;
            if (!Double.isFinite(x) || !Double.isFinite(y) || y < 0 || y > 1)
                throw new IOException("Invalid complete row " + row.getRecordNumber() + " (" + id
                        + "). Require finite log10(RPK) and dupRate between 0 and 1.");
            genes.add(new Gene(row.getRecordNumber(), id, x, y));
            allZero &= y == 0;
            allOne &= y == 1;
        }
        if (genes.isEmpty()) throw new IOException("No estimable genes after omitting missing dupRate or log10(RPK). Check the unique-mapping counts, strandedness and gene annotation.");
        int omitted = total - genes.size();
        if (omitted > 0) warnings.add("Omitted " + omitted + " rows with missing dupRate or undefined log10(RPK), as in the R model frame.");
        double[] x = new double[genes.size()];
        double[] y = new double[genes.size()];
        for (int i = 0; i < genes.size(); i++) {
            x[i] = genes.get(i).x;
            y[i] = genes.get(i).y;
        }
        var line = RBinomialLine.fit(x, y, true);
        if (line.rank() < 2) warnings.add("The slope is aliased (NA). Check variation in RPK among complete genes.");
        if (!line.converged()) warnings.add("The binomial model did not converge in 25 iterations. Coefficients reproduce the last iterate; do not interpret them as converged estimates.");
        if (line.probabilityBoundary()) warnings.add("One or more fitted probabilities are numerically 0 or 1. Check for separation before interpreting estimates.");
        if (allZero || allOne) warnings.add("Every complete duplication rate is " + (allZero ? "zero" : "one")
                + ". The finite iteration values do not identify a finite maximum-likelihood intercept.");
        double intercept = Math.exp(line.intercept());
        double slope = Math.exp(line.slope());
        if (Double.isInfinite(intercept) || Double.isInfinite(slope)) warnings.add("An exponentiated coefficient overflowed. Inspect the log coefficients and model diagnostics.");
        try (var model = VariantScoreAnalysis.output(work, "fit.tsv", "genes_total","genes_used","rank","iterations",
                "converged","log_intercept","log_slope","intercept","slope","deviance")) {
            model.printRecord(total, genes.size(), line.rank(), line.iterations(), line.converged(),
                    formatted(line.intercept()), line.rank() < 2 ? "NA" : formatted(line.slope()),
                    formatted(intercept), line.rank() < 2 ? "NA" : formatted(slope), line.deviance());
        }
        try (var fitted = VariantScoreAnalysis.output(work, "fitted.tsv", "input_row","ID","log10_RPK","dupRate","fitted")) {
            for (int i = 0; i < genes.size(); i++) {
                Gene g = genes.get(i);
                fitted.printRecord(g.row, g.id, g.x, g.y, line.fitted()[i]);
            }
        }
        meta.put("formula", "dupRate ~ log10(RPK)");
        meta.put("gene_weights", "unit");
        meta.put("omitted_genes", omitted);
        meta.put("converged", line.converged());
    }
}
