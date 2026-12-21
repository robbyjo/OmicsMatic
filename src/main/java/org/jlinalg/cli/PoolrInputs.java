/* SPDX-License-Identifier: GPL-3.0-or-later */
package org.jlinalg.cli;

import java.io.IOException;
import java.util.ArrayList;
import java.util.HashSet;
import java.util.List;
import java.util.Map;
import java.util.Set;
import org.apache.commons.csv.CSVParser;

import static org.jlinalg.cli.AnalysisFileSupport.*;

/** Aligned correlation matrices, raw traits and precomputed spectra for poolr. */
final class PoolrInputs {
    private PoolrInputs() {}

    record Data(List<String> names, double[][] matrix, double[] eigenvalues, int[][] observations) {}

    static Data read(Map<String,String> opts, Map<String,Object> manifest, List<String> warnings)
            throws IOException {
        var choices = List.of("matrix", "traits", "eigen").stream().filter(opts::containsKey).toList();
        if (choices.size() != 1) throw new IOException("Supply exactly one of --matrix, --traits or --eigen");
        String kind = choices.get(0);
        String policy = opts.getOrDefault("missing", "fail");
        if (!kind.equals("traits") && opts.containsKey("missing"))
            throw new IOException("Use --missing only with --traits");
        if (!Set.of("fail", "complete", "pairwise").contains(policy))
            throw new IOException("Choose --missing fail, complete or pairwise");
        Pin source = input(opts, kind);
        manifest.put("input_kind", kind);
        manifest.put("input_sha256", source.sha256());
        Data data;
        try (var table = open(source.path())) {
            if (kind.equals("eigen")) {
                data = spectrum(table);
            } else {
                List<String> header = table.getHeaderNames();
                if (header.size() < 3 || header.stream().anyMatch(String::isBlank))
                    throw new IOException("Supply an ID column followed by at least two named traits");
                List<String> names = List.copyOf(header.subList(1, header.size()));
                int n = names.size();
                if ((long)n*n > Integer.MAX_VALUE - 8)
                    throw new IOException("Too many traits for a dense Java matrix. Supply a precomputed spectrum if appropriate");
                manifest.put("traits_in_column_order", names);
                data = kind.equals("matrix") ? matrix(table, header.get(0), names)
                        : traits(table, header.get(0), names, policy, manifest, warnings);
            }
        }
        source.check();
        return data;
    }

    private static Data spectrum(CSVParser table) throws IOException {
        if (!table.getHeaderNames().equals(List.of("eigenvalue")))
            throw new IOException("Supply only one column named eigenvalue for --eigen");
        var values = new ArrayList<Double>();
        for (var row : table) values.add(number(field(row, "eigenvalue"), "eigenvalue"));
        if (values.size() < 2) throw new IOException("Supply at least two eigenvalues");
        return new Data(List.of(), null, values.stream().mapToDouble(Double::doubleValue).toArray(), null);
    }

    private static Data matrix(CSVParser table, String id, List<String> names) throws IOException {
        int n = names.size(), i = 0;
        double[][] r = new double[n][];
        for (var row : table) {
            if (i == n || !field(row, id).equals(names.get(i)))
                throw new IOException("Matrix row IDs must match the trait columns in order. Check data row " + (i+1));
            r[i] = new double[n];
            for (int j = 0; j < n; j++) {
                double v = number(field(row, names.get(j)), names.get(j));
                if (Math.abs(v) > 1 || (i == j && v != 1))
                    throw new IOException("Require correlations in [-1,1] and unit diagonal at "
                            + names.get(i) + ", " + names.get(j));
                if (j < i && v != r[j][i])
                    throw new IOException("Asymmetric correlation for " + names.get(i) + " and " + names.get(j));
                r[i][j] = v;
            }
            i++;
        }
        if (i != n) throw new IOException("Missing correlation row for " + names.get(i));
        return new Data(names, r, null, null);
    }

    private static Data traits(CSVParser table, String id, List<String> names, String policy,
                               Map<String,Object> manifest, List<String> warnings) throws IOException {
        int n = names.size();
        long missing = 0;
        var rows = new ArrayList<double[]>();
        var seen = new HashSet<String>();
        for (var row : table) {
            if (row.getRecordNumber() > Integer.MAX_VALUE - 8)
                throw new IOException("Too many samples for integer observation counts");
            String sample = field(row, id);
            if (sample.equals("NA") || !seen.add(sample))
                throw new IOException("Missing or duplicate sample ID at data row " + row.getRecordNumber());
            double[] values = new double[n];
            boolean incomplete = false;
            for (int j = 0; j < n; j++) {
                String value = field(row, names.get(j));
                if (value.equals("NA")) {
                    if (policy.equals("fail"))
                        throw new IOException("NA at data row " + row.getRecordNumber() + ", trait " + names.get(j)
                                + ". Supply complete traits or select --missing complete or pairwise");
                    missing++;
                    incomplete = true;
                    values[j] = Double.NaN;
                } else {
                    values[j] = number(value, names.get(j));
                }
            }
            if (!(incomplete && policy.equals("complete"))) rows.add(values);
        }
        int omitted = seen.size() - rows.size();
        manifest.put("missing_policy", policy);
        manifest.put("sample_rows", seen.size());
        manifest.put("missing_cells", missing);
        manifest.put("omitted_rows", omitted);
        if (omitted > 0) warnings.add("Complete-case correlations omitted " + omitted + " sample rows with "
                + missing + " NA values. Check the retained sample size.");
        if (missing > 0 && policy.equals("pairwise"))
            warnings.add("Pairwise correlations excluded " + missing + " NA values. Inspect the sample counts "
                    + "for each pair. Different samples can yield an indefinite matrix.");
        if (rows.size() < 2) throw new IOException("Require at least two usable samples to estimate correlations");
        double[][] matrix = new double[n][n];
        int[][] counts = new int[n][n];
        int rounded = 0;
        for (int i = 0; i < n; i++) {
            for (int j = 0; j <= i; j++) {
                double r = pearson(rows, i, j, names, counts);
                if (Math.abs(r) > 1) {
                    if (Math.abs(r) > 1 + 8*Math.ulp(1.0))
                        throw new IOException("Unstable correlation for " + names.get(i) + " and " + names.get(j));
                    rounded++;
                    r = Math.copySign(1, r);
                }
                matrix[i][j] = matrix[j][i] = r;
            }
        }
        if (rounded > 0) warnings.add("Rounded " + rounded + " computed correlations to ±1 after floating-point "
                + "roundoff. Check for collinear traits.");
        return new Data(names, matrix, null, counts);
    }

    private static final class Sum {
        private double value, error;
        void add(double term) {
            double y = term - error;
            double next = value + y;
            error = (next - value) - y;
            value = next;
        }
    }

    // Scale each overlapping pair by powers of two before centering. This keeps
    // sums of products finite even for extreme units, without changing Pearson r.
    private static double pearson(List<double[]> rows, int i, int j, List<String> names, int[][] counts)
            throws IOException {
        int n = 0;
        double maxX = 0, maxY = 0;
        double[] anchor = null;
        for (double[] row : rows) {
            if (Double.isNaN(row[i]) || Double.isNaN(row[j])) continue;
            if (anchor == null) anchor = row;
            n++;
            maxX = Math.max(maxX, Math.abs(row[i]));
            maxY = Math.max(maxY, Math.abs(row[j]));
        }
        if (n < 2) throw new IOException("Require at least two shared observations for "
                + names.get(i) + " and " + names.get(j));
        counts[i][j] = counts[j][i] = n;
        double sx = Math.scalb(1.0, -Math.getExponent(maxX));
        double sy = Math.scalb(1.0, -Math.getExponent(maxY));
        double x0 = anchor[i]*sx, y0 = anchor[j]*sy;
        Sum x = new Sum(), y = new Sum();
        for (double[] row : rows) {
            if (Double.isNaN(row[i]) || Double.isNaN(row[j])) continue;
            x.add(row[i]*sx - x0);
            y.add(row[j]*sy - y0);
        }
        double mx = x.value/n, my = y.value/n;
        Sum xx = new Sum(), yy = new Sum(), xy = new Sum();
        for (double[] row : rows) {
            if (Double.isNaN(row[i]) || Double.isNaN(row[j])) continue;
            double dx = row[i]*sx - x0 - mx;
            double dy = row[j]*sy - y0 - my;
            xx.add(dx*dx);
            yy.add(dy*dy);
            xy.add(dx*dy);
        }
        if (xx.value == 0 || yy.value == 0)
            throw new IOException("Constant trait among shared observations for "
                    + names.get(i) + " and " + names.get(j));
        if (i == j) return 1;
        double r = xy.value / Math.sqrt(xx.value*yy.value);
        if (!Double.isFinite(r)) throw new IOException("Nonfinite correlation for " + names.get(i) + " and " + names.get(j));
        return r;
    }
}
