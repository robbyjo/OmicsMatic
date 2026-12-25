/* SPDX-License-Identifier: GPL-3.0-or-later */
package org.jlinalg.cli;

import java.io.IOException;
import java.nio.file.Path;
import java.util.*;
import org.apache.commons.math3.linear.Array2DRowRealMatrix;
import org.apache.commons.math3.linear.QRDecomposition;
import static org.jlinalg.cli.AnalysisFileSupport.*;
import static org.jlinalg.cli.VariantScoreAnalysis.output;

/** Single-mediator, unstandardized raw-data profile of psych 2.4.6.26 mediate.r. */
final class PsychMediate {
    private PsychMediate() {}

    private record Effects(double a, double b, double total, double direct) {
        double product() { return a * b; }
    }

    private static List<String> columns(Map<String,String> opts) throws IOException {
        var names = new ArrayList<String>();
        if (opts.containsKey("adjust")) {
            for (String z : opts.get("adjust").split(",", -1)) names.add(z.strip());
        }
        for (String key : List.of("exposure", "mediator", "outcome"))
            names.add(FollowupSupport.required(opts, key));
        if (names.stream().anyMatch(String::isBlank) || names.contains("Intercept")
                || names.size() != new HashSet<>(names).size())
            throw new IOException("Choose distinct column names for exposure, mediator, outcome and adjustments. "
                    + "The name Intercept is reserved");
        return names;
    }

    private static double[][] read(Path path, List<String> names) throws IOException {
        var rows = new ArrayList<double[]>();
        try (var table = open(path, names.toArray(String[]::new))) {
            for (var row : table) {
                double[] values = new double[names.size() + 1];
                values[0] = 1;
                for (int j = 0; j < names.size(); j++) {
                    String name = names.get(j);
                    values[j + 1] = number(field(row, name), name + " at row " + row.getRecordNumber()
                            + ". Supply complete numeric observations");
                }
                rows.add(values);
            }
        }
        if (rows.size() <= names.size())
            throw new VariantScoreAnalysis.Unavailable("Supply more complete observations than selected columns");
        return rows.toArray(double[][]::new);
    }

    /**
     * With complete data all three regressions share the intercept and Z design.
     * Order the remaining columns X, M, Y. Projecting off preceding columns in
     * one QR is equivalent to partialling out Z in the covariance regressions.
     */
    private static Effects fit(double[][] rows) throws IOException {
        var design = new Array2DRowRealMatrix(rows, false);
        var r = new QRDecomposition(design).getR();
        int y = rows[0].length - 1, m = y - 1, x = m - 1;
        for (int j = 1; j < y; j++) {
            double scale = design.getColumnVector(j).getNorm();
            if (!(Math.abs(r.getEntry(j, j)) > 1e-10 * scale))
                throw new IOException("Singular mediation regression. Check sparse groups and collinear predictors");
        }
        double a = r.getEntry(x, m) / r.getEntry(x, x);
        double b = r.getEntry(m, y) / r.getEntry(m, m);
        double total = r.getEntry(x, y) / r.getEntry(x, x);
        double direct = (r.getEntry(x, y) - r.getEntry(x, m) * b) / r.getEntry(x, x);
        if (!Double.isFinite(a) || !Double.isFinite(b) || !Double.isFinite(total)
                || !Double.isFinite(direct) || !Double.isFinite(a * b) || !Double.isFinite(total - direct))
            throw new IOException("Nonfinite mediation estimate. Check scales and predictor variation");
        return new Effects(a, b, total, direct);
    }

    private static double quantile(double[] sorted, double probability) {
        double index = 1 + (sorted.length - 1) * probability;
        int low = (int) index;
        double fraction = index - low;
        return fraction == 0 ? sorted[low - 1] : (1 - fraction) * sorted[low - 1] + fraction * sorted[low];
    }

    static void run(Path input, Path dir, Map<String,String> opts, Map<String,Object> meta,
                    List<String> warnings) throws IOException {
        var names = columns(opts);
        int seed = FollowupSupport.integer(opts, "seed", 125, Integer.MIN_VALUE + 1, Integer.MAX_VALUE);
        int iterations = FollowupSupport.integer(opts, "iterations", 500, 2, 1_000_000);
        double[][] data = read(input, names);
        Effects observed = fit(data);

        // short.boot makes one entire sample.int(n, replace=TRUE) draw at
        // a time in serial R. The boot package's index matrix has a different order.
        var rng = new StudyMediation.BootstrapRng(seed);
        double[][] sample = new double[data.length][];
        double[] draws = new double[iterations];
        double[] products = new double[iterations];
        for (int i = 0; i < iterations; i++) {
            for (int j = 0; j < data.length; j++) sample[j] = data[rng.index(data.length)];
            try {
                Effects e = fit(sample);
                draws[i] = e.total - e.direct;
                products[i] = e.product();
            } catch (IOException ex) {
                throw new IOException("Bootstrap draw " + (i + 1) + " failed. " + ex.getMessage(), ex);
            }
        }

        // psych's $c is total, $cprime[X,] is direct and $ab is the product.
        // Its $direct and $indirect fields have different historical meanings.
        try (var table = output(dir, "coefficients.tsv", "term", "estimate")) {
            table.printRecord("a", observed.a);
            table.printRecord("b", observed.b);
            table.printRecord("total", observed.total);
            table.printRecord("direct", observed.direct);
            table.printRecord("indirect", observed.product());
        }
        try (var table = output(dir, "bootstrap.tsv", "iteration", "indirect", "product")) {
            for (int i = 0; i < iterations; i++) table.printRecord(i + 1, draws[i], products[i]);
        }
        double mean = Arrays.stream(draws).average().orElseThrow();
        double sum = Arrays.stream(draws).map(x -> (x - mean) * (x - mean)).sum();
        double sd = Math.sqrt(sum / (iterations - 1));
        if (!Double.isFinite(mean) || !Double.isFinite(sd))
            throw new IOException("Nonfinite bootstrap summary. Check variable scales");
        Arrays.sort(draws);
        try (var table = output(dir, "summary.tsv", "n", "iterations", "seed", "mean", "sd", "lower", "upper")) {
            table.printRecord(data.length, iterations, seed, mean, sd, quantile(draws, .025), quantile(draws, .975));
        }
        meta.put("rows", data.length);
        meta.put("adjust", names.subList(0, names.size() - 3));
        for (String key : List.of("exposure", "mediator", "outcome")) meta.put(key, opts.get(key));
        meta.put("seed", seed);
        meta.put("iterations", iterations);
        meta.put("bootstrap", "Serial R 4.x sample.int with replacement, 95% type 7 percentiles of total minus direct");
        warnings.add("WARNING. Complete observations only. The model assumes linear effects without interactions. "
                + "Check the adjustment set and causal assumptions before interpreting the indirect estimate.");
    }
}
