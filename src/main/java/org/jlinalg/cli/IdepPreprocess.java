/* SPDX-License-Identifier: GPL-3.0-or-later */
package org.jlinalg.cli;

import java.io.*;
import java.nio.file.Path;
import java.util.*;
import org.jlinalg.sequence.Deseq2SizeFactors;

/** Quantitative raw-count branch of idepGolem 2.4.4 pre_process, transformation 1. */
final class IdepPreprocess {
    private IdepPreprocess() {}
    static final String HELP = """
            idep preprocess --counts FILE[.gz] --out NEW [--min-cpm X --min-samples N]
                [--pseudocount X --missing geneMedian|treatAsZero]
            Supply one distinct feature per row and at least two distinct samples across the TSV header.
            Counts are rounded to even before per-library CPM filtering (defaults 0.5 CPM in at least one sample).
            The 2.4.4 count transform uses log2(count/DESeq2 ratio size factor + c), with c=4 by default.
            Writes the retained integer matrix (raw-counts.tsv), transformed.tsv, samples.tsv and features.tsv.
            See docs/literature/idep/NATIVE.md for input scope, sorting, missing values and warnings.
            """;

    private static final class Feature {
        final String id;
        final double[] counts;
        final double rawSd;
        int imputed;
        int qualifying;
        int[] filtered;
        double[] transformed;
        double transformedSd;
        Feature(String id, double[] counts) {
            this.id = id;
            this.counts = counts;
            rawSd = sd(counts);
        }
    }
    private record Matrix(List<String> samples, List<Feature> rows) {}

    static int run(String[] args, PrintStream out, PrintStream err) {
        if (args.length < 2 || Arrays.asList(args).contains("--help") || Arrays.asList(args).contains("-h")) {
            out.print(HELP);
            return 0;
        }
        try {
            var opt = FollowupSupport.options(Arrays.copyOfRange(args, 1, args.length),
                    Set.of("counts", "out", "min-cpm", "min-samples", "pseudocount", "missing"));
            return VariantScoreAnalysis.execute("iDEP", "preprocess", opt, out, err,
                    (work, manifest, warnings) -> process(opt, work, manifest, warnings));
        } catch (IllegalArgumentException ex) {
            err.println("FAIL2. " + ex.getMessage() + ". See idep preprocess --help.");
            return 2;
        }
    }

    private static double number(String token, String location) throws IOException {
        String text = token.strip();
        if (text.isEmpty() || text.equals("NA") || text.equals("NaN")) return Double.NaN;
        try {
            double value = Double.parseDouble(text);
            if (Double.isFinite(value) && value >= 0) return value;
        } catch (NumberFormatException ex) {
            throw new IOException("Invalid count at " + location + ": " + text, ex);
        }
        throw new IOException("Expected a finite nonnegative count or NA at " + location);
    }

    private static Matrix read(Path file) throws IOException {
        try (var in = FollowupSupport.textReader(file)) {
            String line = in.readLine();
            if (line == null) throw new IOException("Empty count matrix");
            String[] header = line.split("\\t", -1);
            if (header.length < 3) throw new IOException("Count preprocessing requires at least two samples");
            List<String> samples = List.copyOf(Arrays.asList(header).subList(1, header.length));
            if (samples.stream().anyMatch(String::isBlank) || new HashSet<>(samples).size() != samples.size())
                throw new IOException("Sample IDs must be distinct and nonblank");
            var ids = new HashSet<String>();
            var rows = new ArrayList<Feature>();
            while ((line = in.readLine()) != null) {
                String[] fields = line.split("\\t", -1);
                if (fields.length != header.length || fields[0].isBlank() || !ids.add(fields[0]))
                    throw new IOException("Invalid width, blank or duplicate feature ID at line " + (rows.size() + 2));
                double[] counts = new double[samples.size()];
                for (int j = 0; j < counts.length; j++)
                    counts[j] = number(fields[j + 1], fields[0] + "/" + samples.get(j));
                rows.add(new Feature(fields[0], counts));
            }
            return new Matrix(samples, rows);
        }
    }

    private static double sd(double[] values) {
        double sum = 0;
        int n = 0;
        for (double x : values) if (!Double.isNaN(x)) { sum += x; n++; }
        if (n < 2 || !Double.isFinite(sum)) return Double.NaN;
        double mean = sum / n;
        double correction = 0;
        for (double x : values) if (!Double.isNaN(x)) correction += x - mean;
        mean += correction / n;
        double ss = 0;
        for (double x : values) if (!Double.isNaN(x)) {
            double d = x - mean;
            ss += d * d;
        }
        return Math.sqrt(ss / (n - 1));
    }

    // R's order(-sd) is stable, with undefined standard deviations last.
    private static double sortKey(double sd) {
        return Double.isNaN(sd) ? Double.POSITIVE_INFINITY : -sd;
    }

    private static double medianObserved(Feature row) throws IOException {
        double[] observed = Arrays.stream(row.counts).filter(Double::isFinite).sorted().toArray();
        if (observed.length == 0) throw new IOException("Gene median is undefined for all-missing feature " + row.id);
        int mid = observed.length / 2;
        return observed.length % 2 == 0 ? observed[mid - 1] / 2 + observed[mid] / 2 : observed[mid];
    }

    private static void process(Map<String,String> opt, Path dir, Map<String,Object> manifest,
                                List<String> warnings) throws Exception {
        Matrix matrix = read(Path.of(FollowupSupport.required(opt, "counts")));
        int n = matrix.samples.size();
        double cpm = FollowupSupport.number(opt, "min-cpm", 0.5);
        double offset = FollowupSupport.number(opt, "pseudocount", 4);
        if (cpm < 0 || offset < 0 || !Double.isFinite(cpm) || !Double.isFinite(offset))
            throw new IOException("CPM and pseudocount must be finite and nonnegative");
        int minSamples = FollowupSupport.integer(opt, "min-samples", 1, 1, n);
        String missing = opt.getOrDefault("missing", "geneMedian");
        if (!Set.of("geneMedian", "treatAsZero").contains(missing))
            throw new IOException("Choose --missing geneMedian or treatAsZero");

        matrix.rows.sort(Comparator.comparingDouble(x -> sortKey(x.rawSd)));
        double[] libraries = new double[n];
        for (Feature row : matrix.rows) {
            double fill = 0;
            if (missing.equals("geneMedian") && Arrays.stream(row.counts).anyMatch(Double::isNaN))
                fill = medianObserved(row);
            for (int j = 0; j < n; j++) {
                if (Double.isNaN(row.counts[j])) { row.counts[j] = fill; row.imputed++; }
                row.counts[j] = Math.rint(row.counts[j]);
                libraries[j] += row.counts[j];
            }
        }
        for (int j = 0; j < n; j++) if (!(libraries[j] > 0) || !Double.isFinite(libraries[j]))
            throw new IOException("Zero or nonfinite full rounded library for " + matrix.samples.get(j));

        var retained = new ArrayList<Feature>();
        double max = 0;
        for (Feature row : matrix.rows) {
            for (int j = 0; j < n; j++)
                if (row.counts[j] * 1e6 / libraries[j] >= cpm) row.qualifying++;
            if (row.qualifying >= minSamples) {
                retained.add(row);
                for (double x : row.counts) max = Math.max(max, x);
            }
        }
        if (retained.size() <= 5)
            throw new IOException("iDEP 2.4.4 requires more than five features after count filtering; retained " + retained.size());
        double divisor = max > 2e9 ? 10 * Math.ceil(max / 4294967295d / 10 + 1) : 1;
        if (divisor != 1) warnings.add("The retained counts exceeded 2e9. iDEP divided them by " + divisor + " and rounded again before DESeq2.");
        int[][] raw = new int[retained.size()][n];
        long[] totals = new long[n];
        for (int i = 0; i < raw.length; i++) {
            Feature row = retained.get(i);
            row.filtered = raw[i];
            for (int j = 0; j < n; j++) {
                double value = Math.rint(row.counts[j] / divisor);
                if (value > Integer.MAX_VALUE) throw new IOException("Count exceeds DESeq2 integer range after iDEP rescaling");
                raw[i][j] = (int) value;
                totals[j] += raw[i][j];
            }
        }
        var estimate = Deseq2SizeFactors.estimate(raw, Deseq2SizeFactors.Type.RATIO);
        if (!estimate.usableForFit()) throw new IOException("Nonpositive or undefined DESeq2 size factors");
        double[] factors = estimate.factors();
        long infinite = 0;
        for (Feature row : retained) {
            row.transformed = new double[n];
            for (int j = 0; j < n; j++) {
                row.transformed[j] = Math.log(row.filtered[j] / factors[j] + offset) / Math.log(2d);
                if (!Double.isFinite(row.transformed[j])) infinite++;
            }
            row.transformedSd = sd(row.transformed);
        }
        if (infinite > 0) warnings.add("Zero counts with zero pseudocount produced " + infinite + " negative infinities. Rows with undefined transformed SD sort last.");
        write(dir, matrix, retained, libraries, totals, factors, estimate.selectedPerSample());
        manifest.put("source", "idepGolem 2.4.4 pre_process, count data, transform 1");
        manifest.put("input_features", matrix.rows.size());
        manifest.put("retained_features", retained.size());
        manifest.put("samples", n);
        manifest.put("min_cpm", cpm);
        manifest.put("min_samples", minSamples);
        manifest.put("pseudocount", offset);
        manifest.put("missing", missing);
        manifest.put("large_count_divisor", divisor);
        manifest.put("imputed_cells", matrix.rows.stream().mapToLong(x -> x.imputed).sum());
    }

    private static void write(Path dir, Matrix matrix, List<Feature> retained, double[] libraries,
                              long[] totals, double[] factors, int[] eligible) throws IOException {
        var header = new ArrayList<>(List.of("feature"));
        header.addAll(matrix.samples);
        try (var out = VariantScoreAnalysis.output(dir, "samples.tsv", "sample", "rounded_library",
                "retained_library", "size_factor", "size_factor_features")) {
            for (int j = 0; j < factors.length; j++)
                out.printRecord(matrix.samples.get(j), libraries[j], totals[j], factors[j], eligible[j]);
        }
        try (var out = VariantScoreAnalysis.output(dir, "features.tsv", "feature", "n_passing_cpm",
                "retained", "imputed_cells", "raw_sd", "transformed_sd")) {
            for (Feature row : matrix.rows)
                out.printRecord(row.id, row.qualifying, row.filtered != null, row.imputed, row.rawSd,
                        row.filtered != null ? Double.toString(row.transformedSd) : "NA");
        }
        try (var out = VariantScoreAnalysis.output(dir, "raw-counts.tsv", header.toArray(String[]::new))) {
            for (Feature row : retained) {
                var fields = new ArrayList<Object>(header.size());
                fields.add(row.id);
                for (int count : row.filtered) fields.add(count);
                out.printRecord(fields.toArray());
            }
        }
        retained.sort(Comparator.comparingDouble(x -> sortKey(x.transformedSd)));
        try (var out = VariantScoreAnalysis.output(dir, "transformed.tsv", header.toArray(String[]::new))) {
            for (Feature row : retained) {
                var fields = new ArrayList<Object>(header.size());
                fields.add(row.id);
                for (double x : row.transformed) fields.add(x == Double.NEGATIVE_INFINITY ? "-Inf" : Double.toString(x));
                out.printRecord(fields.toArray());
            }
        }
    }
}
