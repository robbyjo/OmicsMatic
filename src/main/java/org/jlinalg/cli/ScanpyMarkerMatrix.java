/* SPDX-License-Identifier: GPL-3.0-or-later */
package org.jlinalg.cli;

import java.io.IOException;
import java.nio.file.Path;
import java.util.Arrays;
import java.util.HashSet;
import java.util.LinkedHashSet;
import java.util.List;
import java.util.Map;
import java.util.regex.Pattern;
import org.apache.commons.csv.CSVFormat;

/** Gene-by-cell expression. A missing coordinate denotes zero, never a missing observation. */
final class ScanpyMarkerMatrix {
    private ScanpyMarkerMatrix() {}

    interface Sink {
        void accept(String gene, double[] values, int[] groups);
    }

    private static final CSVFormat TSV = CSVFormat.TDF.builder()
            .setIgnoreSurroundingSpaces(false).setIgnoreEmptyLines(false).get();
    private static final Pattern SPACE = Pattern.compile("\\s+");

    static void read(Path matrix, Path genes, Map<String,Integer> cellGroups, Sink sink) throws Exception {
        read(matrix, genes, cellGroups, false, sink);
    }

    static void read(Path matrix, Path genes, Map<String,Integer> cellGroups, boolean allowNaN, Sink sink) throws Exception {
        if (cellGroups.isEmpty()) throw new IOException("Supply cell metadata with at least one cell");
        for (String id : cellGroups.keySet()) checkId(id, "cell");
        if (genes == null) {
            dense(matrix, cellGroups, allowNaN, sink);
        } else {
            var ids = new LinkedHashSet<String>();
            try (var rows = AnalysisFileSupport.open(genes, TSV, "gene")) {
                for (var row : rows) {
                    String gene = AnalysisFileSupport.field(row, "gene");
                    checkId(gene, "gene");
                    if (!ids.add(gene)) throw new IOException("Duplicate gene in --genes: " + gene);
                }
            }
            if (ids.isEmpty()) throw new IOException("Supply at least one gene in --genes");
            sparse(matrix, List.copyOf(ids), cellGroups.values().stream().mapToInt(Integer::intValue).toArray(), allowNaN, sink);
        }
    }

    private static void checkId(String id, String kind) throws IOException {
        if (id.isBlank() || !id.equals(id.strip()) || id.chars().anyMatch(Character::isISOControl))
            throw new IOException("Check " + kind + " IDs for blanks, surrounding whitespace or control characters");
    }

    private static void dense(Path matrix, Map<String,Integer> cellGroups, boolean allowNaN, Sink sink) throws IOException {
        try (var rows = AnalysisFileSupport.open(matrix, TSV, "gene")) {
            var header = rows.getHeaderNames();
            int n = cellGroups.size();
            if (!header.get(0).equals("gene") || header.size() != n + 1)
                throw new IOException("Expected gene followed by one column per cell in --cells");
            int[] labels = new int[n];
            for (int i = 0; i < n; i++) {
                String cell = header.get(i + 1);
                Integer group = cellGroups.get(cell);
                if (group == null) throw new IOException("Matrix cell absent from --cells: " + cell);
                labels[i] = group;
            }
            var genes = new HashSet<String>();
            double[] values = new double[n];
            int[] groups = new int[n];
            for (var row : rows) {
                String gene = AnalysisFileSupport.field(row, "gene");
                checkId(gene, "gene");
                if (!genes.add(gene)) throw new IOException("Duplicate matrix gene: " + gene);
                int used = 0;
                for (int i = 0; i < n; i++) {
                    double value = expression(row.get(i + 1), allowNaN);
                    if (value == 0) continue;
                    values[used] = value;
                    groups[used++] = labels[i];
                }
                sink.accept(gene, Arrays.copyOf(values, used), Arrays.copyOf(groups, used));
            }
            if (genes.isEmpty()) throw new IOException("Supply at least one matrix gene");
        }
    }

    private static void sparse(Path matrix, List<String> genes, int[] labels, boolean allowNaN, Sink sink) throws IOException {
        // Count observed entries before trusting the file's declared size. Inputs can be unsorted.
        int[] offsets = new int[genes.size() + 1];
        visit(matrix, genes.size(), labels.length, allowNaN, (g, c, v) -> {
            if (++offsets[g + 1] > labels.length)
                throw new IOException("Too many coordinates for gene " + genes.get(g));
        });
        for (int i = 1; i < offsets.length; i++) offsets[i] += offsets[i - 1];
        int[] next = offsets.clone();
        int[] cells = new int[offsets[genes.size()]];
        double[] values = new double[cells.length];
        visit(matrix, genes.size(), labels.length, allowNaN, (g, c, v) -> {
            if (next[g] >= offsets[g + 1]) throw new IOException("Matrix changed between passes");
            int pos = next[g]++;
            cells[pos] = c;
            values[pos] = v;
        });

        // Keep explicit zeros through duplicate detection. Compact each row in its own slice.
        int[] seen = new int[labels.length];
        for (int g = 0; g < genes.size(); g++) {
            if (next[g] != offsets[g + 1]) throw new IOException("Matrix changed between passes");
            int end = offsets[g];
            for (int i = offsets[g]; i < offsets[g + 1]; i++) {
                int cell = cells[i];
                if (seen[cell] == g + 1)
                    throw new IOException("Duplicate coordinate at gene " + genes.get(g) + ", column " + (cell + 1));
                seen[cell] = g + 1;
                if (values[i] == 0) continue;
                values[end] = values[i];
                cells[end++] = labels[cell];
            }
            sink.accept(genes.get(g), Arrays.copyOfRange(values, offsets[g], end),
                    Arrays.copyOfRange(cells, offsets[g], end));
        }
    }

    private static double expression(String field, boolean allowNaN) throws IOException {
        if (allowNaN && field.equals("NaN")) return Double.NaN;
        return AnalysisFileSupport.number(field, "expression value");
    }

    private interface Coordinate {
        void accept(int gene, int cell, double value) throws IOException;
    }

    private static void visit(Path matrix, int nGenes, int nCells, boolean allowNaN, Coordinate coordinate) throws IOException {
        try (var reader = FollowupSupport.textReader(matrix)) {
            String line = reader.readLine();
            String header = line == null ? "" : SPACE.matcher(line.strip()).replaceAll(" ");
            boolean integer = header.equalsIgnoreCase("%%MatrixMarket matrix coordinate integer general");
            if (!integer && !header.equalsIgnoreCase("%%MatrixMarket matrix coordinate real general"))
                throw new IOException("Expected a Matrix Market coordinate general matrix, real or integer");
            int expected = -1;
            int count = 0;
            while ((line = reader.readLine()) != null) {
                line = line.strip();
                if (line.isEmpty() || line.startsWith("%")) continue;
                String[] fields = SPACE.split(line, 4);
                if (fields.length != 3) throw new IOException("Expected three fields in each Matrix Market record");
                int row = AnalysisFileSupport.positive(fields[0], "Matrix Market row");
                int col = AnalysisFileSupport.positive(fields[1], "Matrix Market column");
                if (expected < 0) {
                    if (row != nGenes || col != nCells)
                        throw new IOException("Matrix dimensions must match --genes rows by --cells rows");
                    expected = Integer.parseInt(fields[2]);
                    if (expected < 0 || expected > Integer.MAX_VALUE - 8 || expected > (long) nGenes * nCells)
                        throw new IOException("Invalid Matrix Market coordinate count");
                    continue;
                }
                if (row > nGenes || col > nCells || ++count > expected)
                    throw new IOException("Matrix coordinate or entry count exceeds header at entry " + count);
                double value = integer ? Long.parseLong(fields[2])
                        : expression(fields[2], allowNaN);
                coordinate.accept(row - 1, col - 1, value);
            }
            if (count != expected) throw new IOException("Missing dimensions or incorrect Matrix Market entry count");
        } catch (NumberFormatException e) {
            throw new IOException("Expected integer Matrix Market counts and valid integer entries", e);
        }
    }
}
