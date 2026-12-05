/* SPDX-License-Identifier: GPL-3.0-or-later */
package org.jlinalg.cli;

import java.io.BufferedReader;
import java.io.IOException;
import java.io.InputStreamReader;
import java.math.BigDecimal;
import java.nio.charset.StandardCharsets;
import java.nio.file.Files;
import java.nio.file.Path;
import java.util.ArrayList;
import java.util.Arrays;
import java.util.HashSet;
import java.util.List;
import java.util.zip.GZIPInputStream;
import org.jlinalg.omics.CellexStatistics;

/** Read the original CELLEX 1.2.2 observed and shuffled sufficient statistics on their labelled axes. */
final class CellexSummaryTables {
    private CellexSummaryTables() {}

    private record Table(List<String> ids, List<String> columns, double[][] data) {}

    record Results(List<String> genes,List<String> types,java.util.Map<String,double[][]> tables) {}

    static Results compute(Path summaryDirectory, boolean float32) throws IOException {
        Table base = read(summaryDirectory, "mean", "gene_id", null, null, false);
        if (base.ids.isEmpty() || base.columns.size() < 2) {
            throw new IOException("The CELLEX summaries require retained genes and at least two cell types");
        }
        var observed = grouped(summaryDirectory, base, "");
        var shuffled = grouped(summaryDirectory, base, "_null");
        Table overall = read(summaryDirectory, "overall_mean", "gene_id", base.ids, List.of("mean"), false);
        Table detected = read(summaryDirectory, "overall_nonzero", "gene_id", base.ids, List.of("nonzero"), true);
        double[] geneMeans = Arrays.stream(overall.data).mapToDouble(row -> row[0]).toArray();
        int[] detectedCells = integerColumn(detected);
        var results = CellexStatistics.compute(observed, shuffled, geneMeans, detectedCells, float32);
        return new Results(base.ids, base.columns, results);
    }

    private static CellexStatistics.Summary grouped(Path dir, Table base, String suffix) throws IOException {
        Table mean = suffix.isEmpty() ? base : read(dir, "mean_null", "gene_id", base.ids, base.columns, false);
        Table variance = read(dir, "variance" + suffix, "gene_id", base.ids, base.columns, false);
        Table detected = read(dir, "n_nonzero" + suffix, "gene_id", base.ids, base.columns, true);
        Table size = read(dir, "n_cells_per_anno" + suffix, "cell_type", base.columns, List.of("count"), true);
        int[][] nonzero = new int[detected.data.length][];
        for (int g = 0; g < nonzero.length; g++) {
            nonzero[g] = Arrays.stream(detected.data[g]).mapToInt(v -> (int) v).toArray();
        }
        return new CellexStatistics.Summary(mean.data, variance.data, nonzero, integerColumn(size));
    }

    private static int[] integerColumn(Table table) {
        return Arrays.stream(table.data).mapToInt(row -> (int) row[0]).toArray();
    }

    private static Table read(Path dir, String name, String axis, List<String> expectedIds,
                              List<String> expectedColumns, boolean integers) throws IOException {
        Path file = dir.resolve(name + ".tsv.gz");
        try (var raw = Files.newInputStream(file);
             var zipped = new GZIPInputStream(raw);
             var reader = new BufferedReader(new InputStreamReader(zipped, StandardCharsets.UTF_8.newDecoder()))) {
            String line = reader.readLine();
            if (line == null) throw new IOException("Empty summary table");
            String[] headings = line.split("\t", -1);
            if (headings.length < 2 || !headings[0].equals(axis)) throw new IOException("Expected " + axis + " in the first column");
            var columns = new ArrayList<String>();
            for (int c = 1; c < headings.length; c++) columns.add(identifier(headings[c]));
            if (new HashSet<>(columns).size() != columns.size()) throw new IOException("Duplicate summary columns");
            if (expectedColumns != null && !columns.equals(expectedColumns)) throw new IOException("Unexpected summary column names or order");

            var ids = new ArrayList<String>();
            var rows = new ArrayList<double[]>();
            var uniqueIds = new HashSet<String>();
            while ((line = reader.readLine()) != null) {
                int index = rows.size();
                String[] fields = line.split("\t", -1);
                if (fields.length != headings.length) throw new IOException("Wrong number of columns on line " + (index + 2));
                String id = identifier(fields[0]);
                if (!uniqueIds.add(id)) throw new IOException("Repeated " + axis + " on line " + (index + 2));
                if (expectedIds != null && (index >= expectedIds.size() || !expectedIds.get(index).equals(id))) {
                    throw new IOException("Different " + axis + " or order on line " + (index + 2));
                }
                ids.add(id);
                double[] row = new double[columns.size()];
                for (int c = 0; c < row.length; c++) {
                    try {
                        row[c] = integers ? count(fields[c+1]) : value(fields[c+1]);
                    } catch (NumberFormatException | ArithmeticException error) {
                        throw new IOException("Invalid " + (integers ? "nonnegative integer" : "numeric value")
                                + " on line " + (index + 2) + " in column " + headings[c+1], error);
                    }
                }
                rows.add(row);
            }
            if (expectedIds != null && ids.size() != expectedIds.size()) throw new IOException("Unexpected number of " + axis + " rows");
            return new Table(List.copyOf(ids), List.copyOf(columns), rows.toArray(double[][]::new));
        } catch (IOException error) {
            throw new IOException("Invalid or unreadable CELLEX summary " + file.getFileName() + ": " + error.getMessage(), error);
        }
    }

    /** Original input IDs allow quotes, and the pandas TSV writer doubles them inside quotes. */
    private static String identifier(String field) throws IOException {
        String id = field;
        if (field.indexOf('"') >= 0) {
            if (field.length() < 2 || !field.startsWith("\"") || !field.endsWith("\"")) {
                throw new IOException("Malformed quoted identifier");
            }
            var text = new StringBuilder();
            for (int i = 1; i < field.length() - 1; i++) {
                char ch = field.charAt(i);
                if (ch == '"' && (++i >= field.length() - 1 || field.charAt(i) != '"')) {
                    throw new IOException("Unescaped quote in identifier");
                }
                text.append(ch);
            }
            id = text.toString();
        }
        if (id.isBlank() || id.chars().anyMatch(Character::isISOControl)) throw new IOException("Blank or invalid identifier");
        return id;
    }

    private static int count(String field) {
        int value;
        try {
            value = Integer.parseInt(field);
        } catch (NumberFormatException decimal) {
            value = new BigDecimal(field).intValueExact();
        }
        if (value < 0) throw new NumberFormatException("Negative count");
        return value;
    }

    private static double value(String field) {
        return switch (field) {
            case "NaN", "nan" -> Double.NaN;
            case "Inf", "inf", "+Inf" -> Double.POSITIVE_INFINITY;
            case "-Inf", "-inf" -> Double.NEGATIVE_INFINITY;
            default -> Double.parseDouble(field);
        };
    }
}
