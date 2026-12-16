/* SPDX-License-Identifier: GPL-3.0-or-later */
package org.jlinalg.cli;

import java.io.IOException;
import java.io.PrintStream;
import java.math.BigDecimal;
import java.math.MathContext;
import java.nio.file.Files;
import java.nio.file.Path;
import java.util.ArrayList;
import java.util.Arrays;
import java.util.HashSet;
import java.util.List;
import java.util.Map;
import java.util.Set;
import jdistlib.Normal;
import org.apache.commons.math3.stat.ranking.NaNStrategy;
import org.apache.commons.math3.stat.ranking.NaturalRanking;
import org.apache.commons.math3.stat.ranking.TiesStrategy;

/** Numeric-vector rntransform from GenABEL 1.8-0, including its maximum-average-rank denominator. */
final class GenabelRankNormal {
    private GenabelRankNormal() {}

    static final String HELP = """
            genabel rntransform --phenotypes TABLE --trait COL[,COL...] --out NEW [--id-column id]
              Numeric vectors or already computed residuals in a tab-delimited file (plain or gzip).
              Writes rank-normal.tsv in the original sample order. NA, NaN and empty measurements are missing.
              A monomorphic or binary vector fails as in the original function. Fit any covariate model separately.
            """;

    static int run(String[] args, PrintStream out, PrintStream err) {
        if (args.length < 2 || Arrays.asList(args).contains("--help") || Arrays.asList(args).contains("-h")) {
            out.print(HELP);
            return 0;
        }
        try {
            var options = FollowupSupport.options(Arrays.copyOfRange(args, 1, args.length),
                    Set.of("phenotypes", "trait", "id-column", "out"));
            return VariantScoreAnalysis.execute("GenABEL", "rntransform", options, out, err,
                    (directory, manifest, warnings) -> analyze(options, directory, manifest, warnings));
        } catch (Exception e) {
            err.println("FAIL2. " + e.getMessage() + ". See genabel rntransform --help.");
            return 2;
        }
    }

    private static int column(List<String> header, String name) throws IOException {
        int index = header.indexOf(name);
        if (index < 0 || name.isBlank() || header.lastIndexOf(name) != index)
            throw new IOException("Expected a unique column named " + name);
        return index;
    }

    private static double number(String text) throws IOException {
        return switch (text.strip()) {
            case "", "NA", "NaN" -> Double.NaN;
            case "Inf", "+Inf" -> Double.POSITIVE_INFINITY;
            case "-Inf" -> Double.NEGATIVE_INFINITY;
            default -> {
                try { yield Double.parseDouble(text.strip()); }
                catch (NumberFormatException e) { throw new IOException("Non-numeric phenotype: " + text); }
            }
        };
    }

    static double[] transform(double[] values, String trait) throws IOException {
        var distinct = new HashSet<Double>();
        int n = 0;
        boolean infinite = false;
        double maxAbs = 0;
        for (double v : values) {
            if (Double.isNaN(v)) continue;
            n++;
            if (distinct.size() < 3) distinct.add(v == 0 ? 0.0 : v);
            infinite |= Double.isInfinite(v);
            maxAbs = Math.max(maxAbs, Math.abs(v));
        }
        if (distinct.size() == 1 || distinct.size() == 2)
            throw new IOException(trait + (distinct.size() == 1 ? ": trait is monomorphic" : ": trait is binary"));
        double[] result = new double[values.length];
        Arrays.fill(result, Double.NaN);
        if (n == 0 || infinite) return result;
        double mean = Arrays.stream(values).filter(Double::isFinite).average().orElseThrow();
        if (!Double.isFinite(mean)) {
            BigDecimal sum = BigDecimal.ZERO;
            for (double v : values) if (Double.isFinite(v)) sum = sum.add(new BigDecimal(v));
            mean = sum.divide(BigDecimal.valueOf(n), MathContext.DECIMAL128).doubleValue();
        }
        // R takes the square root after converting the sample variance to a double.
        final double center = mean;
        final double scale = maxAbs;
        double ss = Arrays.stream(values).filter(Double::isFinite).map(v -> {
            double difference = v - center;
            double d = Double.isFinite(difference) ? difference / scale : v / scale - center / scale;
            return d * d;
        }).sum();
        double sd = Math.sqrt((ss / (n - 1) * scale) * scale);
        for (int i = 0; i < values.length; i++) {
            double z = (values[i] - mean) / sd;
            result[i] = z == 0 ? 0.0 : z;
        }
        if (Arrays.stream(result).allMatch(Double::isNaN)) return result;
        double[] ranks = new NaturalRanking(NaNStrategy.FIXED, TiesStrategy.AVERAGE).rank(result);
        double maxRank = Arrays.stream(ranks).filter(Double::isFinite).max().orElseThrow();
        for (int i = 0; i < ranks.length; i++) {
            if (!Double.isNaN(ranks[i]))
                result[i] = Normal.quantile((ranks[i] - 0.5) / maxRank, 0, 1, true, false);
        }
        return result;
    }

    private static void analyze(Map<String,String> options, Path directory, Map<String,Object> manifest,
                                List<String> warnings) throws IOException {
        Path source = Path.of(FollowupSupport.required(options, "phenotypes"));
        if (!Files.isRegularFile(source))
            throw new VariantScoreAnalysis.Unavailable("Supply a readable phenotype table with --phenotypes");
        String idColumn = options.getOrDefault("id-column", "id");
        List<String> traits = Arrays.asList(FollowupSupport.required(options, "trait").split(",", -1));
        if (new HashSet<>(traits).size() != traits.size() || traits.contains(idColumn))
            throw new IOException("Choose distinct phenotype columns separate from the ID column");
        var ids = new ArrayList<String>();
        var uniqueIds = new HashSet<String>();
        var raw = new ArrayList<double[]>();
        try (var reader = FollowupSupport.textReader(source)) {
            String first = reader.readLine();
            if (first == null) throw new IOException("Empty phenotype table");
            List<String> header = Arrays.asList(first.split("\\t", -1));
            int id = column(header, idColumn);
            int[] selected = new int[traits.size()];
            for (int j = 0; j < selected.length; j++) selected[j] = column(header, traits.get(j));
            String line;
            while ((line = reader.readLine()) != null) {
                String[] row = line.split("\\t", -1);
                if (row.length != header.size()) throw new IOException("Wrong number of columns on row " + (ids.size() + 2));
                if (row[id].isBlank() || !uniqueIds.add(row[id])) throw new IOException("Empty or duplicate sample ID: " + row[id]);
                ids.add(row[id]);
                double[] parsed = new double[selected.length];
                for (int j = 0; j < selected.length; j++) parsed[j] = number(row[selected[j]]);
                raw.add(parsed);
            }
        }
        if (ids.isEmpty()) throw new IOException("Phenotype table has no samples");
        double[][] transformed = new double[traits.size()][];
        for (int j = 0; j < traits.size(); j++) {
            double[] columnValues = new double[ids.size()];
            for (int i = 0; i < ids.size(); i++) columnValues[i] = raw.get(i)[j];
            transformed[j] = transform(columnValues, traits.get(j));
            if (Arrays.stream(transformed[j]).allMatch(Double::isNaN))
                warnings.add(traits.get(j) + ": standardization produced only missing values. Check missing or infinite measurements.");
        }
        var header = new ArrayList<String>();
        header.add(idColumn);
        header.addAll(traits);
        try (var writer = VariantScoreAnalysis.output(directory, "rank-normal.tsv", header.toArray(String[]::new))) {
            for (int i = 0; i < ids.size(); i++) {
                Object[] row = new Object[header.size()];
                row[0] = ids.get(i);
                for (int j = 0; j < traits.size(); j++) {
                    double v = transformed[j][i];
                    row[j+1] = Double.isNaN(v) ? "NA" : Double.toString(v);
                }
                writer.printRecord(row);
            }
        }
        manifest.put("phenotypes_sha256", FollowupSupport.hash(source));
        manifest.put("samples", ids.size());
        manifest.put("traits", traits);
        manifest.put("source_profile", "GenABEL 1.8-0 numeric-vector rntransform");
    }
}
