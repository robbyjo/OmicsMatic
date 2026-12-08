/* SPDX-License-Identifier: GPL-3.0-or-later */
package org.jlinalg.cli;

import java.io.*;
import java.nio.file.Path;
import java.util.*;
import org.apache.commons.csv.*;

/** Labeled cells by genes. Selected columns are loaded in the requested order. */
record SpageMatrix(List<String> cells, List<String> genes, double[][] values) {
    private static final CSVFormat TSV = CSVFormat.DEFAULT.builder().setDelimiter('\t')
            .setHeader().setSkipHeaderRecord(true).setIgnoreEmptyLines(true).get();

    static List<String> header(Path file) throws IOException {
        try (var in = FollowupSupport.textReader(file); var parser = TSV.parse(in)) {
            List<String> fields = parser.getHeaderNames();
            if (fields.size() < 2 || !fields.get(0).equals("cell_id"))
                throw new IOException("Expected cell_id followed by gene names in " + file.getFileName());
            if (fields.stream().anyMatch(String::isBlank) || new HashSet<>(fields).size() != fields.size())
                throw new IOException("Blank or duplicate column in " + file.getFileName());
            return List.copyOf(fields.subList(1, fields.size()));
        }
    }

    static SpageMatrix read(Path file, List<String> genes) throws IOException {
        var cells = new ArrayList<String>();
        var unique = new HashSet<String>();
        var rows = new ArrayList<double[]>();
        try (var in = FollowupSupport.textReader(file); var parser = TSV.parse(in)) {
            var columns = parser.getHeaderMap();
            int[] indices = genes.stream().mapToInt(columns::get).toArray();
            for (var record : parser) {
                if (!record.isConsistent()) throw new IOException("Unequal field count at row " + record.getRecordNumber());
                String cell = record.get(0);
                if (cell.isBlank() || !unique.add(cell))
                    throw new IOException("Blank or duplicate cell_id at row " + record.getRecordNumber());
                double[] row = new double[indices.length];
                for (int j = 0; j < row.length; j++) {
                    String value = record.get(indices[j]);
                    try {row[j] = NumbatTable.missing(value) ? Double.NaN : Double.parseDouble(value);}
                    catch (NumberFormatException ex) {throw new IOException("Invalid expression for " + cell + ", " + genes.get(j));}
                    if (Double.isInfinite(row[j])) throw new IOException("Infinite expression for " + cell + ", " + genes.get(j));
                }
                cells.add(cell);
                rows.add(row);
            }
        }
        if (rows.isEmpty()) throw new IOException("No cells in " + file.getFileName());
        return new SpageMatrix(List.copyOf(cells), List.copyOf(genes), rows.toArray(double[][]::new));
    }

    double[][] standardized(int[] columns) throws IOException {
        int n = values.length;
        double[][] result = new double[n][columns.length];
        for (int j = 0; j < columns.length; j++) {
            int column = columns[j];
            double sum = 0;
            for (double[] row : values) sum += row[column];
            double mean = sum / n, squares = 0;
            for (double[] row : values) {
                double deviation = row[column] - mean;
                squares += deviation * deviation;
            }
            double sd = Math.sqrt(squares / n);
            if (!(sd > 0) || !Double.isFinite(sd) || allEqual(column))
                throw new IOException("Shared gene " + genes.get(column) + " is constant or nonfinite. Check both normalized panels and explicitly exclude unusable shared genes before retrying");
            for (int i = 0; i < n; i++) result[i][j] = (values[i][column] - mean) / sd;
        }
        return result;
    }

    private boolean allEqual(int column) {
        double first = values[0][column];
        for (double[] row : values) if (row[column] != first) return false;
        return true;
    }
}
