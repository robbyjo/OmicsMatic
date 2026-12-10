/* SPDX-License-Identifier: GPL-3.0-or-later */
package org.jlinalg.cli;

import java.io.IOException;
import java.nio.file.Path;
import java.util.*;
import org.apache.commons.math3.linear.Array2DRowRealMatrix;
import org.apache.commons.math3.linear.RealMatrix;

/** Dense cells-by-features matrices, with keyed graph coordinates and named output genes. */
final class MagicNativeInput {
    private MagicNativeInput() {}

    record Matrix(List<String> cells, List<String> features, double[][] values) {}

    static Matrix read(Path path) throws IOException {
        try (var reader = FollowupSupport.textReader(path)) {
            String header = reader.readLine();
            if (header == null) throw new IOException("Empty matrix " + path);
            var columns = DelimitedData.parse(header.replaceFirst("^\\uFEFF", ""), '\t', 1, path);
            if (columns.size() < 2 || !columns.get(0).equals("cell"))
                throw new IOException("Expected cell followed by named numeric columns in " + path);
            if (columns.stream().anyMatch(String::isBlank) || new HashSet<>(columns).size() != columns.size())
                throw new IOException("Blank or duplicate matrix column in " + path);
            var features = List.copyOf(columns.subList(1, columns.size()));
            var cells = new ArrayList<String>();
            var seen = new HashSet<String>();
            var rows = new ArrayList<double[]>();
            String line;
            while ((line = reader.readLine()) != null) {
                int lineNumber = cells.size() + 2;
                var fields = DelimitedData.parse(line, '\t', lineNumber, path);
                if (fields.size() != columns.size() || fields.get(0).isBlank() || !seen.add(fields.get(0)))
                    throw new IOException("Expected unique cell and " + features.size() + " numeric values in " + path + " line " + lineNumber);
                var values = new double[features.size()];
                for (int i = 0; i < values.length; i++) {
                    try {
                        values[i] = Double.parseDouble(fields.get(i+1));
                        if (!Double.isFinite(values[i])) throw new NumberFormatException();
                    } catch (NumberFormatException ex) {
                        throw new IOException("Expected a finite number at " + path + " line " + lineNumber
                                + ", column " + columns.get(i+1));
                    }
                }
                cells.add(fields.get(0));
                rows.add(values);
            }
            if (rows.isEmpty()) throw new IOException("No cells in " + path);
            return new Matrix(List.copyOf(cells), features, rows.toArray(double[][]::new));
        }
    }

    static double[][] align(Matrix coordinates, List<String> cells) throws IOException {
        var positions = new HashMap<String,Integer>();
        for (int i = 0; i < coordinates.cells.size(); i++) positions.put(coordinates.cells.get(i), i);
        if (positions.size() != cells.size()) throw new IOException("Coordinate and expression cell IDs must match");
        double[][] aligned = new double[cells.size()][];
        for (int i = 0; i < cells.size(); i++) {
            Integer pos = positions.get(cells.get(i));
            if (pos == null) throw new IOException("Missing coordinates for cell " + cells.get(i));
            aligned[i] = coordinates.values[pos];
        }
        return aligned;
    }

    static int[] columns(List<String> features, Path selected, List<String> warnings) throws IOException {
        var names = new LinkedHashSet<String>();
        if (selected == null) {
            names.addAll(features);
        } else {
            try (var reader = FollowupSupport.textReader(selected)) {
                String name;
                while ((name = reader.readLine()) != null) {
                    if (name.isBlank() || name.indexOf('\t') >= 0)
                        throw new IOException("Expected one gene name per line in " + selected);
                    names.add(name);
                }
            }
        }
        var indices = new int[Math.min(names.size(), features.size())];
        int count = 0;
        for (int i = 0; i < features.size(); i++) {
            if (names.remove(features.get(i))) indices[count++] = i;
        }
        if (!names.isEmpty()) warnings.add("Ignored " + names.size() + " requested genes absent from the matrix. First missing gene: " + names.iterator().next());
        if (count == 0) throw new IOException("No requested genes match expression columns");
        return Arrays.copyOf(indices, count);
    }

    static double[][] selected(double[][] values, int[] columns) {
        if (columns.length == values[0].length) return values;
        double[][] result = new double[values.length][columns.length];
        for (int row = 0; row < values.length; row++)
            for (int j = 0; j < columns.length; j++) result[row][j] = values[row][columns[j]];
        return result;
    }

    record Projection(double[][] points, RealMatrix basis, double[] center) {
        double[][] invert(double[][] scores, int[] features) {
            double[][] result = new double[scores.length][features.length];
            for (int j = 0; j < features.length; j++) {
                double[] axis = basis.getRow(features[j]);
                for (int i = 0; i < scores.length; i++) {
                    double value = center[features[j]];
                    for (int pc = 0; pc < axis.length; pc++) value += scores[i][pc] * axis[pc];
                    result[i][j] = value;
                }
            }
            return result;
        }
    }

    static Projection project(double[][] x, int nPca, long seed) {
        double[] mean = new double[x[0].length];
        for (double[] row : x)
            for (int j = 0; j < mean.length; j++) mean[j] += row[j] / x.length;
        double[][] centered = new double[x.length][mean.length];
        for (int i = 0; i < x.length; i++)
            for (int j = 0; j < mean.length; j++) centered[i][j] = x[i][j] - mean[j];
        var matrix = new Array2DRowRealMatrix(centered, false);
        var basis = SpageRandomizedPca.fit(matrix, nPca, new SpageRandomState(seed)).loadings();
        // graphtools calls PCA.fit then PCA.transform. Its graph uses X_centered V, including for approximate SVDs.
        return new Projection(matrix.multiply(basis).getData(), basis, mean);
    }
}
