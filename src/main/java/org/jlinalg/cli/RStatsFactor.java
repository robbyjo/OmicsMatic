/* SPDX-License-Identifier: GPL-3.0-or-later */
package org.jlinalg.cli;

import java.io.IOException;
import java.nio.file.Files;
import java.nio.file.Path;
import java.util.*;
import org.apache.commons.csv.CSVFormat;
import org.apache.commons.csv.DuplicateHeaderMode;
import org.apache.commons.math3.linear.*;
import static org.jlinalg.cli.FollowupSupport.*;
import static org.jlinalg.cli.VariantScoreAnalysis.*;

/** Maximum-likelihood exploratory factors and sampling adequacy on a named trait matrix. */
final class RStatsFactor {
    private RStatsFactor() {}
    static final Set<String> OPTIONS = Set.of("input", "factors", "rotation", "observations", "lower", "out");
    static final String HELP = """
            r-stats factor --input MATRIX.tsv --factors 1,2,3 --rotation none|varimax|promax --out NEW
              [--observations N] [--lower 0.005]
              Native maximum-likelihood EFA on a symmetric positive-definite covariance or correlation
              table. Start the header with trait or id (LDSC S.tsv or S_Stand.tsv), then at least
              three unique, unpadded trait names. Rows must match them exactly in order.
              Supply N only for a justified common sample size. Otherwise fit statistics are NA.
              Review WARNINGS.md, models.tsv, kmo.tsv and each factor-k directory. A bound may
              indicate a poorly identified fit. Exit 3 skips missing input. Correct data or options
              on exit 2 and retry with a new output directory.
            """;

    record NamedMatrix(List<String> traits, double[][] values) {}

    static NamedMatrix read(Path path) throws IOException {
        List<String> traits;
        double[][] matrix;
        // The default TDF reader silently strips whitespace from unquoted axis labels.
        var format = CSVFormat.TDF.builder().setHeader().setSkipHeaderRecord(true)
                .setDuplicateHeaderMode(DuplicateHeaderMode.DISALLOW)
                .setIgnoreSurroundingSpaces(false).setIgnoreEmptyLines(false).get();
        try (var reader = textReader(path); var table = format.parse(reader)) {
            var header = table.getHeaderNames();
            if (header.size() < 4 || !Set.of("trait", "id").contains(header.get(0)))
                throw new IOException("Begin header with trait or id and supply at least three variables");
            String axis = header.get(0);
            traits = header.subList(1, header.size());
            if (traits.contains("overall") || traits.stream().anyMatch(t -> t.isBlank() || !t.equals(t.strip())
                    || t.chars().anyMatch(Character::isISOControl)))
                throw new IOException("Use unpadded trait names without control characters. Reserve overall for KMO");
            int p = traits.size(), i = 0;
            matrix = new double[p][];
            for (var row : table) {
                if (i >= p || !PhmTables.field(row, axis).equals(traits.get(i)))
                    throw new IOException("Matrix row names must match the header in order");
                matrix[i] = new double[p];
                for (int j = 0; j < p; j++) matrix[i][j] = PhmTables.number(row, traits.get(j));
                if (matrix[i][i] <= 0) throw new IOException("Expected positive variance for " + traits.get(i));
                i++;
            }
            if (i != p) throw new IOException("Expected one row for each named trait");
        }
        return new NamedMatrix(traits, matrix);
    }

    static void run(Map<String,String> opts, Path dir, Map<String,Object> manifest, List<String> warnings)
            throws IOException {
        String rotation = required(opts, "rotation");
        if (!Set.of("none", "varimax", "promax").contains(rotation))
            throw new IOException("Choose --rotation none, varimax or promax");
        double lower = PhmTables.number(opts.getOrDefault("lower", "0.005"), "--lower");
        if (!(lower > 0 && lower < 1)) throw new IOException("Use 0 < --lower < 1");
        var pin = PhmTables.input(opts, "input");
        var data = read(pin.path());
        var traits = data.traits();
        var matrix = data.values();
        pin.check();
        int p = traits.size();
        int n = opts.containsKey("observations") ? PhmTables.positive(opts.get("observations"), "--observations") : 0;
        if (n != 0 && n <= p) throw new IOException("Use --observations larger than the number of traits");
        Set<Integer> counts = new LinkedHashSet<>();
        for (String field : required(opts, "factors").split(",", -1)) {
            int k = PhmTables.positive(field, "--factors");
            if (k >= p || df(p, k) < 0 || !counts.add(k))
                throw new IOException("Use distinct identifiable factor counts. Check --factors " + field);
        }
        RealMatrix r = correlation(matrix);
        RealMatrix precision;
        try {
            precision = new CholeskyDecomposition(r, 1e-12, 1e-12).getSolver().getInverse();
        } catch (NonPositiveDefiniteMatrixException ex) {
            throw new IOException("Expected a positive-definite matrix. Check trait redundancy and rounding", ex);
        }
        manifest.put("traits", p);
        manifest.put("lower", lower);
        manifest.put("observations", n == 0 ? "unspecified" : n);
        if (n == 0) warnings.add("No common sample size supplied. Statistic and P are NA. "
                + "Do not infer an effective sample size from the number of traits or SNPs.");
        if (rotation.equals("promax")) warnings.add("Promax permits correlated factors. Pattern sums of "
                + "squares need not partition total variance. Use phi.tsv with the displayed loadings.");
        adequacy(dir, traits, r, precision, warnings);
        try (var models = output(dir, "models.tsv", "factors", "df", "objective", "statistic", "p",
                "iterations", "projected_score", "at_lower", "at_upper")) {
            for (int k : counts) {
                var fit = FactorLikelihood.fit(r, precision, k, lower);
                var rotated = FactorRotation.rotate(fit.pattern(), rotation);
                Path folder = Files.createDirectory(dir.resolve("factor-" + k));
                writeFit(folder, traits, r, fit, rotated);
                int low = 0, high = 0;
                for (double psi : fit.psi()) {
                    if (psi == lower) low++;
                    if (psi == 1) high++;
                }
                if (low + high > 0) warnings.add("For " + k + " factors, " + low + " uniquenesses reached "
                        + "the lower bound and " + high + " reached one. Check loadings.tsv and model identification.");
                long df = df(p, k);
                boolean test = n > 0 && df > 0;
                double stat = (n - 1.0 - (2.0 * p + 5) / 6 - (2.0 * k) / 3) * fit.objective();
                if (df == 0) warnings.add("Zero residual degrees of freedom for " + k + " factors. No fit test.");
                models.printRecord(k, df, fit.objective(), test ? stat : "NA",
                        test ? jdistlib.ChiSquare.cumulative(stat, df, false, false) : "NA",
                        fit.iterations(), fit.score(), low, high);
            }
        }
    }

    static long df(int p, int k) {
        return ((long) (p - k) * (p - k) - p - k) / 2;
    }

    static RealMatrix correlation(double[][] c) throws IOException {
        for (int i = 0; i < c.length; i++) for (int j = 0; j < i; j++) {
            double a = c[i][j], b = c[j][i];
            if (a != b) throw new IOException("Matrix is asymmetric. Check rows " + (j + 1) + " and " + (i + 1));
            double value = a / Math.sqrt(c[i][i]) / Math.sqrt(c[j][j]);
            if (!Double.isFinite(value) || Math.abs(value) >= 1)
                throw new IOException("Use positive-definite covariance with no perfectly correlated traits");
            c[i][j] = c[j][i] = value;
        }
        for (int i = 0; i < c.length; i++) c[i][i] = 1;
        return new Array2DRowRealMatrix(c, false);
    }


    static void adequacy(Path dir, List<String> traits, RealMatrix r, RealMatrix inv,
                                 List<String> warnings) throws IOException {
        int p = traits.size();
        double[] raw = new double[p + 1], partial = new double[p + 1];
        for (int i = 0; i < p; i++) {
            for (int j = 0; j < p; j++) if (i != j) {
                double a = r.getEntry(i, j);
                double b = inv.getEntry(i, j) / Math.sqrt(inv.getEntry(i, i) * inv.getEntry(j, j));
                raw[i + 1] += a * a;
                partial[i + 1] += b * b;
            }
            raw[0] += raw[i + 1];
            partial[0] += partial[i + 1];
        }
        try (var out = output(dir, "kmo.tsv", "trait", "msa")) {
            for (int i = 0; i <= p; i++) {
                String key = i == 0 ? "overall" : traits.get(i - 1);
                double total = raw[i] + partial[i];
                if (total == 0) warnings.add("KMO undefined for " + key + ". Check for uncorrelated traits.");
                out.printRecord(key, total > 0 ? raw[i] / total : "NA");
            }
        }
    }

    private static String[] header(List<String> names, String... prefix) {
        var result = new ArrayList<>(List.of(prefix));
        result.addAll(names);
        return result.toArray(String[]::new);
    }

    private static void writeFit(Path dir, List<String> traits, RealMatrix r,
                                 FactorLikelihood.Fit fit, FactorRotation rotated) throws IOException {
        RealMatrix l = rotated.pattern();
        int p = traits.size(), k = l.getColumnDimension();
        var labels = new ArrayList<String>();
        for (int j = 1; j <= k; j++) labels.add("Factor" + j);
        RealMatrix common = l.multiply(rotated.phi()).multiply(l.transpose());
        if (!(common.subtract(fit.pattern().multiply(fit.pattern().transpose())).getNorm() < 1e-7 * p))
            throw new IOException("Unstable factor rotation. Check conditioning and factor count");
        try (var loads = output(dir, "loadings.tsv", header(labels, "trait", "uniqueness", "communality"));
             var phi = output(dir, "phi.tsv", header(labels, "factor"));
             var variance = output(dir, "variance.tsv", "factor", "ss", "proportion", "cumulative");
             var residuals = output(dir, "residuals.tsv", "trait1", "trait2", "observed", "fitted", "residual")) {
            for (int i = 0; i < p; i++) {
                Object[] row = new Object[k + 3];
                row[0] = traits.get(i);
                row[1] = fit.psi()[i];
                row[2] = 1 - fit.psi()[i];
                for (int j = 0; j < k; j++) row[j + 3] = l.getEntry(i, j);
                loads.printRecord(row);
                for (int j = 0; j <= i; j++) {
                    double observed = r.getEntry(i, j);
                    double fitted = common.getEntry(i, j) + (i == j ? fit.psi()[i] : 0);
                    residuals.printRecord(traits.get(i), traits.get(j), observed, fitted, observed - fitted);
                }
            }
            double total = 0;
            for (int j = 0; j < k; j++) {
                Object[] row = new Object[k + 1];
                row[0] = labels.get(j);
                for (int i = 0; i < k; i++) row[i + 1] = rotated.phi().getEntry(j, i);
                phi.printRecord(row);
                var column = l.getColumnVector(j);
                double ss = column.dotProduct(column);
                total += ss;
                variance.printRecord(labels.get(j), ss, ss / p, total / p);
            }
        }
    }
}
