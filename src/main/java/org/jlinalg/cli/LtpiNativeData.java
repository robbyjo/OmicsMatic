/* SPDX-License-Identifier: GPL-3.0-or-later */
package org.jlinalg.cli;

import java.io.IOException;
import java.nio.file.Path;
import java.util.*;
import org.apache.commons.math3.linear.*;

/** Publication-era LTPI covariance rows use the order of their column labels. */
final class LtpiNativeData {
    record Table(List<String> header, List<String[]> rows) {
        int column(String name) throws IOException {
            int i = header.indexOf(name);
            if (i < 0) throw new IOException("Missing column " + name);
            return i;
        }
    }
    record Cov(List<String> names, double[][] matrix) {
        Cov subset(List<String> selected) throws IOException {
            int[] indices = new int[selected.size()];
            for (int i = 0; i < indices.length; i++) {
                indices[i] = names.indexOf(selected.get(i));
                if (indices[i] < 0) throw new IOException("Covariance missing trait " + selected.get(i));
            }
            double[][] result = new double[indices.length][indices.length];
            for (int i = 0; i < indices.length; i++)
                for (int j = 0; j < indices.length; j++) result[i][j] = matrix[indices[i]][indices[j]];
            return new Cov(List.copyOf(selected), result);
        }
    }

    private LtpiNativeData() {}

    static Table read(Path path, boolean whitespace) throws IOException {
        try (var reader = FollowupSupport.textReader(path)) {
            String first = reader.readLine();
            if (first == null) throw new IOException("Empty input " + path);
            var header = fields(first.replaceFirst("^\\uFEFF", ""), path, 1, whitespace);
            if (header.stream().anyMatch(String::isBlank) || new HashSet<>(header).size() != header.size())
                throw new IOException("Blank or duplicate column names in " + path);
            List<String[]> rows = new ArrayList<>();
            String line;
            int number = 1;
            while ((line = reader.readLine()) != null) {
                number++;
                if (line.isBlank()) continue;
                var values = fields(line, path, number, whitespace);
                if (values.size() != header.size()) throw new IOException("Wrong field count in " + path + " line " + number);
                rows.add(values.toArray(String[]::new));
            }
            return new Table(List.copyOf(header), rows);
        }
    }

    private static List<String> fields(String line, Path path, int number, boolean whitespace) throws IOException {
        return whitespace ? Arrays.asList(line.strip().split("\\s+")) : DelimitedData.parse(line, '\t', number, path);
    }

    static double numeric(String text, boolean missing, String label) throws IOException {
        if (missing && (text.isBlank() || text.equals("NA") || text.equals("NaN") || text.equals("nan") ||
                        text.equals("N/A") || text.equals("<NA>") || text.equals("null"))) return Double.NaN;
        try {
            double value = Double.parseDouble(text);
            if (Double.isFinite(value)) return value;
        } catch (NumberFormatException ignored) { }
        throw new IOException("Expected a finite number" + (missing ? " or NA" : "") + " in " + label + ": " + text);
    }

    static Cov covariance(Path path) throws IOException {
        Table t = read(path, false);
        int n = t.header.size();
        if (n != t.rows.size()) throw new IOException("Expected a square covariance table with header only, no row IDs: " + path);
        double[][] a = new double[n][n];
        for (int i = 0; i < n; i++)
            for (int j = 0; j < n; j++) a[i][j] = numeric(t.rows.get(i)[j], false, path.toString());
        for (int i = 0; i < n; i++) {
            for (int j = 0; j < i; j++) {
                if (a[i][j] != a[j][i]) throw new IOException("Expected symmetric covariance for " + t.header.get(i)
                        + " and " + t.header.get(j) + ". Check covariance row order against its header.");
            }
        }
        return new Cov(t.header,a);
    }

    static double[][] prepare(double[][] matrix, String kind, List<String> warnings) {
        var eig = new EigenDecomposition(new Array2DRowRealMatrix(matrix));
        double[] w = eig.getRealEigenvalues();
        boolean changed = false;
        for (int i = 0; i < w.length; i++) {
            if (w[i] < 0) {
                w[i] = 1e-9;
                changed = true;
            }
        }
        if (!changed) return matrix;
        warnings.add("Applied the source's 1e-9 replacement for negative eigenvalues in the " + kind + " covariance.");
        RealMatrix v = eig.getV();
        return v.multiply(MatrixUtils.createRealDiagonalMatrix(w)).multiply(v.transpose()).getData();
    }

    static String id(String id, String label) throws IOException {
        if (id.isBlank() || id.equals("NA")) throw new IOException("Missing " + label);
        return id;
    }

    static String formatted(double x) { return Double.isNaN(x) ? "NA" : Double.toString(x); }
}
