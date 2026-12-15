/* SPDX-License-Identifier: GPL-3.0-or-later */
package org.jlinalg.cli;

import java.io.IOException;
import java.nio.file.Path;
import java.util.ArrayList;
import java.util.Arrays;
import java.util.List;
import java.util.Map;
import java.util.Set;
import org.apache.commons.csv.CSVRecord;

/** Empirical P values from observed and resampled test statistics, using qvalue's rank conventions. */
final class QvalueEmpirical {
    static final Set<String> OPTIONS = Set.of("input", "stat-column", "id-column", "null", "pool", "out");
    static final String HELP = """
            qvalue empirical --input OBSERVED.tsv[.gz] --stat-column stat --null NULL.tsv[.gz] --out NEW
              Supply larger-is-more-extreme statistics and named numeric null columns. --pool defaults to true.
              With --pool false, provide one null row per observed test, or one column per test.
              When the column count equals the test count, the original algorithm uses columns (also for square matrices).
              Optional --id-column preserves the observed identifiers in empirical.tsv.
            """;

    private QvalueEmpirical() {}

    private record Observation(String id, double statistic) {}

    /** StoreyLab qvalue_truncp uses the largest observed, nonmissing P as the divisor. */
    static double[] rescaleTruncated(double[] p) throws IOException {
        double maximum = Double.NaN;
        for (double x : p) {
            if (Double.isNaN(x)) continue;
            if (x < 0 || x > 1) throw new IOException("Expected P values in [0,1]");
            if (Double.isNaN(maximum) || x > maximum) maximum = x;
        }
        // With a zero maximum the upstream normalization yields NaN at each observed zero.
        double[] normalized = p.clone();
        for (int i = 0; i < normalized.length; i++) normalized[i] /= maximum;
        return normalized;
    }

    private static double number(String text) throws IOException {
        String value = text.strip();
        return switch (value) {
            case "", "NA", "NaN" -> Double.NaN;
            case "Inf", "+Inf" -> Double.POSITIVE_INFINITY;
            case "-Inf" -> Double.NEGATIVE_INFINITY;
            default -> {
                try {
                    yield Double.parseDouble(value);
                } catch (NumberFormatException e) {
                    throw new IOException("Expected a numeric statistic, found " + value);
                }
            }
        };
    }

    private static void requireWidth(CSVRecord record) throws IOException {
        if (!record.isConsistent()) throw new IOException("Unexpected field count at row " + record.getRecordNumber());
    }

    private static List<Observation> observations(Path input, String stat, String id) throws IOException {
        String[] required = id == null ? new String[]{stat} : new String[]{stat, id};
        var observations = new ArrayList<Observation>();
        try (var table = PhmTables.open(input, required)) {
            for (var row : table) {
                requireWidth(row);
                observations.add(new Observation(id == null ? "" : row.get(id), number(row.get(stat))));
            }
        }
        if (observations.isEmpty()) throw new IOException("Supply at least one observed test statistic");
        return observations;
    }

    /** First observed value greater than or equal to a nonmissing null statistic. */
    private static int lowerBound(double[] sorted, double value) {
        int left = 0, right = sorted.length;
        while (left < right) {
            int middle = left + (right - left) / 2;
            if (sorted[middle] < value) left = middle + 1;
            else right = middle;
        }
        return left;
    }

    private static double[] pooled(List<Observation> observed, Path nullFile, Map<String,Object> manifest) throws IOException {
        double[] sorted = observed.stream().mapToDouble(Observation::statistic).filter(x -> !Double.isNaN(x)).sorted().toArray();
        long[] frequencies = new long[sorted.length + 1];
        long total = 0, nonmissing = 0;
        try (var table = PhmTables.open(nullFile)) {
            for (var row : table) {
                requireWidth(row);
                for (String field : row) {
                    double value = number(field);
                    total++;
                    if (!Double.isNaN(value)) {
                        nonmissing++;
                        frequencies[lowerBound(sorted, value)]++;
                    }
                }
            }
        }
        if (total == 0) throw new IOException("Supply a nonempty null distribution");
        // The upstream stable descending sort puts observed statistics before tied nulls.
        // Missing observations follow every nonmissing null but precede missing nulls.
        long tail = 0;
        for (int i = frequencies.length - 1; i >= 0; i--) {
            long count = frequencies[i];
            frequencies[i] = tail;
            tail += count;
        }
        double[] result = new double[observed.size()];
        for (int i = 0; i < result.length; i++) {
            double stat = observed.get(i).statistic();
            long count = Double.isNaN(stat) ? nonmissing : frequencies[lowerBound(sorted, stat)];
            result[i] = (double) Math.max(1L, count) / total;
        }
        manifest.put("null_values", total);
        manifest.put("missing_null_values", total - nonmissing);
        return result;
    }

    private static double[] testSpecific(List<Observation> observed, Path nullFile, Map<String,Object> manifest) throws IOException {
        int tests = observed.size();
        long[] exceedances = new long[tests];
        boolean[] undefined = new boolean[tests];
        long rows = 0;
        int columns;
        boolean testsInColumns;
        try (var table = PhmTables.open(nullFile)) {
            columns = table.getHeaderNames().size();
            testsInColumns = columns == tests;
            for (var row : table) {
                requireWidth(row);
                if (!testsInColumns && rows >= tests) throw new IOException("Null matrix dimensions do not match observed tests");
                for (int j = 0; j < columns; j++) {
                    int i = testsInColumns ? j : (int) rows;
                    double difference = number(row.get(j)) - observed.get(i).statistic();
                    if (Double.isNaN(difference)) undefined[i] = true;
                    else if (difference >= 0) exceedances[i]++;
                }
                rows++;
            }
        }
        if (rows == 0 || columns == 0) throw new IOException("Supply a nonempty null matrix");
        if (!testsInColumns && rows != tests) throw new IOException("Null matrix dimensions do not match observed tests");
        long replicates = testsInColumns ? rows : columns;
        double[] result = new double[tests];
        for (int i = 0; i < tests; i++) result[i] = undefined[i] ? Double.NaN : (double) Math.max(1L, exceedances[i]) / replicates;
        manifest.put("null_rows", rows);
        manifest.put("null_columns", columns);
        manifest.put("tests_in_columns", testsInColumns);
        return result;
    }

    private static String format(double value) {
        if (Double.isNaN(value)) return "NA";
        if (Double.isInfinite(value)) return value > 0 ? "Inf" : "-Inf";
        return Double.toString(value);
    }

    static void run(Map<String,String> options, Path out, Map<String,Object> manifest, List<String> warnings) throws IOException {
        var input = PhmTables.input(options, "input");
        var nullFile = PhmTables.input(options, "null");
        String id = options.get("id-column");
        List<Observation> observed = observations(input.path(), options.getOrDefault("stat-column", "stat"), id);
        boolean pool = PhmTables.flag(options, "pool", true);
        double[] p = pool ? pooled(observed, nullFile.path(), manifest) : testSpecific(observed, nullFile.path(), manifest);
        int missing = 0;
        try (var output = VariantScoreAnalysis.output(out, "empirical.tsv", "row", "id", "stat", "p")) {
            for (int i = 0; i < p.length; i++) {
                Observation value = observed.get(i);
                if (Double.isNaN(value.statistic())) missing++;
                output.printRecord(i + 1, value.id(), format(value.statistic()), format(p[i]));
            }
        }
        if (missing > 0 && pool) warnings.add(missing + " missing observed statistics. Pooled empPvals ranks these after all nonmissing statistics.");
        long na = Arrays.stream(p).filter(Double::isNaN).count();
        if (na > 0) warnings.add(na + " empirical P values are undefined. Check missing or infinite observed and null statistics.");
        input.check();
        nullFile.check();
        manifest.put("input_sha256", input.sha256());
        manifest.put("null_sha256", nullFile.sha256());
        manifest.put("pooled", pool);
        manifest.put("observations", observed.size());
    }
}
